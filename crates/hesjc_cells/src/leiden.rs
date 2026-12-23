//! Leiden community detection (Traag, Waltman & van Eck 2019) on a weighted graph with the RB configuration
//! (modularity with a resolution) quality, the setting scanpy uses:
//!     H = sum_ij (A_ij - gamma k_i k_j / 2m) [c_i = c_j]
//! Each round: fast local moving, refinement inside every community (only well-connected merges, randomised choice),
//! aggregation of the refined partition with the unrefined one as the start; rounds repeat until nothing moves.

use crate::rng::Rng;
use crate::types::Graph;
use std::collections::VecDeque;

/// Graph in working form: adjacency (no self-loops), self-loop weight and strength per node.
struct Net {
    n: usize,
    adj: Vec<Vec<(u32, f64)>>,
    selfw: Vec<f64>,
    k: Vec<f64>,
}

impl Net {
    fn from_graph(g: &Graph) -> Net {
        let adj: Vec<Vec<(u32, f64)>> = (0..g.n).map(|i| g.edges(i).map(|(j, w)| (j as u32, w)).collect()).collect();
        let k = adj.iter().map(|r| r.iter().map(|x| x.1).sum()).collect();
        Net { n: g.n, adj, selfw: vec![0.0; g.n], k }
    }

    /// Collapse nodes by `part` (values 0..nc): edge weights summed, internal weight kept as a self-loop.
    fn aggregate(&self, part: &[usize], nc: usize) -> Net {
        let mut adj: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nc];
        let mut selfw = vec![0.0; nc];
        let mut k = vec![0.0; nc];
        let mut acc = vec![0.0; nc];
        let mut touched: Vec<usize> = Vec::new();
        let mut members: Vec<Vec<usize>> = vec![Vec::new(); nc];
        for v in 0..self.n {
            members[part[v]].push(v);
        }
        for (c, ms) in members.iter().enumerate() {
            for &v in ms {
                selfw[c] += self.selfw[v];
                k[c] += self.k[v];
                for &(u, w) in &self.adj[v] {
                    let cu = part[u as usize];
                    if cu == c {
                        selfw[c] += w;
                    } else {
                        if acc[cu] == 0.0 {
                            touched.push(cu);
                        }
                        acc[cu] += w;
                    }
                }
            }
            touched.sort_unstable();
            for &cu in &touched {
                adj[c].push((cu as u32, acc[cu]));
                acc[cu] = 0.0;
            }
            touched.clear();
        }
        Net { n: nc, adj, selfw, k }
    }
}

/// Renumber community labels to 0..nc in order of first appearance; returns nc.
fn renumber(part: &mut [usize]) -> usize {
    let mut map = vec![usize::MAX; part.len().max(1) + part.iter().copied().max().unwrap_or(0) + 1];
    let mut nc = 0;
    for p in part.iter_mut() {
        if map[*p] == usize::MAX {
            map[*p] = nc;
            nc += 1;
        }
        *p = map[*p];
    }
    nc
}

/// Fast local moving: queue-based; returns true if any node changed community.
fn move_nodes(net: &Net, part: &mut [usize], gamma: f64, m2: f64, rng: &mut Rng) -> bool {
    let n = net.n;
    // community strength and the pool of empty labels
    let mut kc = vec![0.0; n];
    let mut size = vec![0usize; n];
    for v in 0..n {
        kc[part[v]] += net.k[v];
        size[part[v]] += 1;
    }
    let mut empty: Vec<usize> = (0..n).filter(|&c| size[c] == 0).collect();
    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);
    let mut queue: VecDeque<usize> = order.into_iter().collect();
    let mut inq = vec![true; n];
    let mut wc = vec![0.0; n];
    let mut touched: Vec<usize> = Vec::new();
    let mut changed = false;
    while let Some(v) = queue.pop_front() {
        inq[v] = false;
        let cv = part[v];
        for &(u, w) in &net.adj[v] {
            let c = part[u as usize];
            if wc[c] == 0.0 {
                touched.push(c);
            }
            wc[c] += w;
        }
        let kv = net.k[v];
        // gain of joining c (v taken out of its own community first)
        let gain = |c: usize, wvc: f64| wvc - gamma * kv * (kc[c] - if c == cv { kv } else { 0.0 }) / m2;
        let mut best = cv;
        let mut best_gain = gain(cv, wc[cv]);
        for &c in &touched {
            if c != cv {
                let g = gain(c, wc[c]);
                if g > best_gain {
                    best_gain = g;
                    best = c;
                }
            }
        }
        // an empty community (gain 0), unless v is alone already
        if best_gain < 0.0 && size[cv] > 1 {
            if let Some(&e) = empty.last() {
                best = e;
            }
        }
        for &c in &touched {
            wc[c] = 0.0;
        }
        touched.clear();
        if best != cv {
            if best_gain < 0.0 {
                empty.pop();
            }
            kc[cv] -= kv;
            size[cv] -= 1;
            if size[cv] == 0 {
                empty.push(cv);
            }
            kc[best] += kv;
            size[best] += 1;
            part[v] = best;
            changed = true;
            for &(u, _) in &net.adj[v] {
                let u = u as usize;
                if !inq[u] && part[u] != best {
                    inq[u] = true;
                    queue.push_back(u);
                }
            }
        }
    }
    changed
}

/// Refinement: inside each community of `part`, start from singletons and merge well-connected singletons into
/// well-connected sub-communities, choosing among non-negative gains at random (weight exp(gain / theta)).
fn refine(net: &Net, part: &[usize], nc: usize, gamma: f64, m2: f64, theta: f64, rng: &mut Rng) -> Vec<usize> {
    let n = net.n;
    let mut refp: Vec<usize> = (0..n).collect();
    let mut kc = net.k.clone();
    let mut single = vec![true; n];
    // per node: weight to the rest of its community; per refined community: weight to the rest of the community
    let mut ext = vec![0.0; n];
    let mut kcomm = vec![0.0; nc];
    for v in 0..n {
        kcomm[part[v]] += net.k[v];
        ext[v] = net.adj[v].iter().filter(|x| part[x.0 as usize] == part[v]).map(|x| x.1).sum();
    }
    let ext_node = ext.clone();
    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);
    let mut wc = vec![0.0; n];
    let mut touched: Vec<usize> = Vec::new();
    let mut cand: Vec<(usize, f64)> = Vec::new();
    for v in order {
        if !single[v] {
            continue;
        }
        let s = part[v];
        let kv = net.k[v];
        if ext_node[v] < gamma * kv * (kcomm[s] - kv) / m2 {
            continue;
        }
        for &(u, w) in &net.adj[v] {
            let u = u as usize;
            if part[u] == s {
                let c = refp[u];
                if wc[c] == 0.0 {
                    touched.push(c);
                }
                wc[c] += w;
            }
        }
        let cv = refp[v];
        cand.clear();
        // staying alone has gain 0
        cand.push((cv, 0.0));
        for &c in &touched {
            if c == cv {
                continue;
            }
            // the target sub-community must be well connected to the rest of its community
            if ext[c] < gamma * kc[c] * (kcomm[s] - kc[c]) / m2 {
                continue;
            }
            let g = wc[c] - gamma * kv * kc[c] / m2;
            if g >= 0.0 {
                cand.push((c, g));
            }
        }
        let gmax = cand.iter().fold(f64::NEG_INFINITY, |m, x| m.max(x.1));
        let tot: f64 = cand.iter().map(|x| ((x.1 - gmax) / theta).exp()).sum();
        let mut r = rng.uniform() * tot;
        let mut best = cand[cand.len() - 1].0;
        for &(c, g) in &cand {
            r -= ((g - gmax) / theta).exp();
            if r <= 0.0 {
                best = c;
                break;
            }
        }
        if best != cv {
            let wvc = wc[best];
            refp[v] = best;
            ext[best] = ext[best] + ext_node[v] - 2.0 * wvc;
            kc[best] += kv;
            kc[cv] = 0.0;
            single[v] = false;
            single[best] = false;
            for (u, _) in net.adj[v].iter().map(|x| (x.0 as usize, x.1)) {
                if refp[u] == best {
                    single[u] = false;
                }
            }
        }
        for &c in &touched {
            wc[c] = 0.0;
        }
        touched.clear();
    }
    refp
}

/// Quality of a partition of the original graph.
pub fn quality(g: &Graph, part: &[usize], gamma: f64) -> f64 {
    let k: Vec<f64> = (0..g.n).map(|i| g.edges(i).map(|x| x.1).sum()).collect();
    let m2: f64 = k.iter().sum();
    let nc = part.iter().copied().max().map_or(0, |m| m + 1);
    let mut kc = vec![0.0; nc];
    let mut inw = 0.0;
    for i in 0..g.n {
        kc[part[i]] += k[i];
        for (j, w) in g.edges(i) {
            if part[j] == part[i] {
                inw += w;
            }
        }
    }
    (inw - gamma * kc.iter().map(|x| x * x).sum::<f64>() / m2) / m2
}

/// Leiden on `g`; returns community per node, numbered by decreasing size.
pub fn leiden(g: &Graph, gamma: f64, seed: u64, max_rounds: usize) -> Vec<usize> {
    let mut rng = Rng::new(seed);
    let base = Net::from_graph(g);
    let m2: f64 = base.k.iter().sum();
    if m2 <= 0.0 {
        return vec![0; g.n];
    }
    let mut membership: Vec<usize> = (0..g.n).collect();
    let mut best_q = f64::NEG_INFINITY;
    for _round in 0..max_rounds {
        // one Leiden run, starting from the current membership
        let mut net = Net::from_graph(g);
        let mut part = membership.clone();
        renumber(&mut part);
        // node of the current net for each original node
        let mut map: Vec<usize> = (0..g.n).collect();
        loop {
            move_nodes(&net, &mut part, gamma, m2, &mut rng);
            let nc = renumber(&mut part);
            if nc == net.n {
                break;
            }
            let mut refp = refine(&net, &part, nc, gamma, m2, 0.01, &mut rng);
            let mut nr = renumber(&mut refp);
            if nr == net.n {
                // refinement merged nothing: aggregate by the communities themselves
                refp = part.clone();
                nr = nc;
            }
            // start partition on the aggregate: the community of each refined block
            let mut next = vec![0usize; nr];
            for v in 0..net.n {
                next[refp[v]] = part[v];
            }
            for m in map.iter_mut() {
                *m = refp[*m];
            }
            net = net.aggregate(&refp, nr);
            part = next;
        }
        let new: Vec<usize> = map.iter().map(|&v| part[v]).collect();
        let q = quality(g, &new, gamma);
        if q <= best_q + 1e-12 {
            break;
        }
        best_q = q;
        membership = new;
    }
    // number by decreasing size
    let nc = renumber(&mut membership);
    let mut size = vec![0usize; nc];
    for &c in &membership {
        size[c] += 1;
    }
    let mut ord: Vec<usize> = (0..nc).collect();
    ord.sort_by(|&a, &b| size[b].cmp(&size[a]).then(a.cmp(&b)));
    let mut rank = vec![0; nc];
    for (r, &c) in ord.iter().enumerate() {
        rank[c] = r;
    }
    membership.iter().map(|&c| rank[c]).collect()
}

#[cfg(test)]
mod tests {
    use crate::types::Graph;

    #[test]
    fn three_cliques_joined_by_single_edges() {
        let mut pairs = Vec::new();
        for c in 0..3u32 {
            for i in 0..6 {
                for j in i + 1..6 {
                    pairs.push((c * 6 + i, c * 6 + j, 1.0));
                }
            }
        }
        pairs.push((0, 6, 1.0));
        pairs.push((7, 12, 1.0));
        let g = Graph::from_pairs(18, &pairs);
        let m = super::leiden(&g, 1.0, 1, 10);
        for c in 0..3 {
            assert!((0..6).all(|i| m[c * 6 + i] == m[c * 6]));
        }
        assert!(m[0] != m[6] && m[6] != m[12] && m[0] != m[12]);
    }
}
