//! Other 2-D layouts of the cell graph, sharing a Barnes-Hut quadtree for the all-pairs repulsion:
//! * t-SNE (van der Maaten 2014) with the affinities taken from the kNN fuzzy graph (as FIt-SNE / openTSNE do with
//!   kNN affinities), early exaggeration, momentum and gains;
//! * ForceAtlas2 (Jacomy et al. 2014, the Gephi implementation): linear attraction along edges, degree-weighted
//!   repulsion, gravity, adaptive global and per-node speed.
//!
//! Forces are computed for all nodes in parallel from the positions of the previous iteration, so the result does
//! not depend on the number of threads.

use crate::types::Graph;
use he_par::{chunks_mut, par_mut, Par};

const NONE: u32 = u32::MAX;

struct Node {
    cx: f64,
    cy: f64,
    half: f64,
    /// mass and mass-weighted position sums (centre of mass after `finish`)
    m: f64,
    sx: f64,
    sy: f64,
    child: [u32; 4],
    point: u32,
    depth: u16,
}

/// Quadtree over weighted points.
pub struct Tree {
    nodes: Vec<Node>,
}

impl Tree {
    pub fn build(y: &[f64], mass: &[f64]) -> Tree {
        let n = mass.len();
        let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..n {
            x0 = x0.min(y[i * 2]);
            x1 = x1.max(y[i * 2]);
            y0 = y0.min(y[i * 2 + 1]);
            y1 = y1.max(y[i * 2 + 1]);
        }
        let half = ((x1 - x0).max(y1 - y0) / 2.0).max(1e-9) * 1.0001;
        let mut t = Tree { nodes: Vec::with_capacity(2 * n + 1) };
        t.nodes.push(Node { cx: (x0 + x1) / 2.0, cy: (y0 + y1) / 2.0, half, m: 0.0, sx: 0.0, sy: 0.0, child: [NONE; 4], point: NONE, depth: 0 });
        for i in 0..n {
            t.insert(i, y[i * 2], y[i * 2 + 1], mass[i], y, mass);
        }
        for nd in &mut t.nodes {
            if nd.m > 0.0 {
                nd.sx /= nd.m;
                nd.sy /= nd.m;
            }
        }
        t
    }

    fn quad(nd: &Node, x: f64, y: f64) -> usize {
        (if x >= nd.cx { 1 } else { 0 }) + (if y >= nd.cy { 2 } else { 0 })
    }

    fn child_of(&mut self, k: usize, q: usize) -> usize {
        if self.nodes[k].child[q] == NONE {
            let p = &self.nodes[k];
            let h = p.half / 2.0;
            let nd = Node {
                cx: p.cx + if q & 1 == 1 { h } else { -h },
                cy: p.cy + if q & 2 == 2 { h } else { -h },
                half: h,
                m: 0.0,
                sx: 0.0,
                sy: 0.0,
                child: [NONE; 4],
                point: NONE,
                depth: p.depth + 1,
            };
            self.nodes.push(nd);
            let id = (self.nodes.len() - 1) as u32;
            self.nodes[k].child[q] = id;
        }
        self.nodes[k].child[q] as usize
    }

    fn insert(&mut self, i: usize, x: f64, y: f64, m: f64, ys: &[f64], mass: &[f64]) {
        let mut k = 0;
        loop {
            let leaf = self.nodes[k].child == [NONE; 4];
            let empty = self.nodes[k].m == 0.0;
            {
                let nd = &mut self.nodes[k];
                nd.m += m;
                nd.sx += m * x;
                nd.sy += m * y;
            }
            if leaf {
                if empty {
                    self.nodes[k].point = i as u32;
                    return;
                }
                if self.nodes[k].depth >= 48 {
                    // (near-)identical points: keep the mass here
                    return;
                }
                // split: move the resident point down one level
                let p = self.nodes[k].point as usize;
                self.nodes[k].point = NONE;
                let q = Self::quad(&self.nodes[k], ys[p * 2], ys[p * 2 + 1]);
                let c = self.child_of(k, q);
                let nd = &mut self.nodes[c];
                nd.m = mass[p];
                nd.sx = mass[p] * ys[p * 2];
                nd.sy = mass[p] * ys[p * 2 + 1];
                nd.point = p as u32;
            }
            let q = Self::quad(&self.nodes[k], x, y);
            k = self.child_of(k, q);
        }
    }

    /// Visit the cells (or groups of cells) that act on point i: f(dx, dy, d2, mass) with (dx, dy) = y_i - centre.
    pub fn visit(&self, i: usize, x: f64, y: f64, mi: f64, theta: f64, mut f: impl FnMut(f64, f64, f64, f64)) {
        thread_local!(static STACK: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) });
        STACK.with(|s| {
            let mut stack = s.borrow_mut();
            stack.clear();
            stack.push(0);
            self.walk(&mut stack, i, x, y, mi, theta, &mut f);
        });
    }

    #[allow(clippy::too_many_arguments)]
    fn walk(&self, stack: &mut Vec<u32>, i: usize, x: f64, y: f64, mi: f64, theta: f64, f: &mut impl FnMut(f64, f64, f64, f64)) {
        while let Some(k) = stack.pop() {
            let nd = &self.nodes[k as usize];
            if nd.m <= 0.0 {
                continue;
            }
            let (dx, dy) = (x - nd.sx, y - nd.sy);
            let d2 = dx * dx + dy * dy;
            let leaf = nd.child == [NONE; 4];
            if leaf {
                // leave out the point itself
                let m = if nd.point == i as u32 { nd.m - mi } else { nd.m };
                if m > 1e-12 && d2 > 1e-18 {
                    f(dx, dy, d2, m);
                }
                continue;
            }
            if (2.0 * nd.half) * (2.0 * nd.half) < theta * theta * d2 {
                f(dx, dy, d2, nd.m);
            } else {
                for &c in &nd.child {
                    if c != NONE {
                        stack.push(c);
                    }
                }
            }
        }
    }
}

fn recenter(y: &mut [f64]) {
    let n = (y.len() / 2).max(1) as f64;
    let (mx, my) = y.chunks(2).fold((0.0, 0.0), |m, p| (m.0 + p[0], m.1 + p[1]));
    let (mx, my) = (mx / n, my / n);
    chunks_mut(&mut *y, 2).for_each(|p| {
        p[0] -= mx;
        p[1] -= my;
    });
}

/// t-SNE from the graph affinities; `init`: n x 2 (e.g. PC1 / PC2).
pub fn tsne(g: &Graph, init: &[f64], iters: usize) -> Vec<f64> {
    let n = g.n;
    let wsum: f64 = g.w.iter().sum::<f64>().max(1e-300);
    let mut y = init.to_vec();
    // start small (openTSNE: PC1 scaled to standard deviation 1e-4)
    let sd = (y.chunks(2).map(|p| p[0] * p[0]).sum::<f64>() / n.max(1) as f64).sqrt().max(1e-12);
    y.iter_mut().for_each(|v| *v *= 1e-4 / sd);
    recenter(&mut y);
    let lr = (n as f64 / 12.0).max(200.0);
    let mut grad = vec![0.0f64; n * 2];
    let mut upd = vec![0.0f64; n * 2];
    let mut gain = vec![1.0f64; n * 2];
    let mass = vec![1.0f64; n];
    let early = iters.min(250);
    for it in 0..iters {
        let (ex, mom) = if it < early { (12.0, 0.5) } else { (1.0, 0.8) };
        let tree = Tree::build(&y, &mass);
        // repulsion and the normalisation Z
        let rep: Vec<(f64, f64, f64)> = he_par::map_range(n, |i| {
            let (mut rx, mut ry, mut z) = (0.0, 0.0, 0.0);
            tree.visit(i, y[i * 2], y[i * 2 + 1], 1.0, 0.5, |dx, dy, d2, m| {
                let q = 1.0 / (1.0 + d2);
                z += m * q;
                rx += m * q * q * dx;
                ry += m * q * q * dy;
            });
            (rx, ry, z)
        });
        let zsum: f64 = rep.iter().map(|r| r.2).sum::<f64>().max(1e-300);
        let yr = &y;
        chunks_mut(&mut grad, 2).enumerate().for_each(|(i, o)| {
            let (mut ax, mut ay) = (0.0, 0.0);
            for (j, w) in g.edges(i) {
                let (dx, dy) = (yr[i * 2] - yr[j * 2], yr[i * 2 + 1] - yr[j * 2 + 1]);
                let q = 1.0 / (1.0 + dx * dx + dy * dy);
                let p = w / wsum;
                ax += p * q * dx;
                ay += p * q * dy;
            }
            o[0] = 4.0 * (ex * ax - rep[i].0 / zsum);
            o[1] = 4.0 * (ex * ay - rep[i].1 / zsum);
        });
        par_mut(&mut upd).zip(par_mut(&mut gain)).zip(&grad).zip(par_mut(&mut y)).for_each(|(((u, gn), &gr), yv)| {
            *gn = if (gr > 0.0) != (*u > 0.0) { *gn + 0.2 } else { (*gn * 0.8).max(0.01) };
            *u = mom * *u - lr * *gn * gr;
            *yv += *u;
        });
        recenter(&mut y);
    }
    y
}

/// ForceAtlas2 (Gephi defaults: scaling 2, gravity 1, Barnes-Hut theta 1.2, jitter tolerance 1); `init`: n x 2.
pub fn fa2(g: &Graph, init: &[f64], iters: usize) -> Vec<f64> {
    let n = g.n;
    let mass: Vec<f64> = (0..n).map(|i| (g.indptr[i + 1] - g.indptr[i]) as f64 + 1.0).collect();
    let (kr, kg, theta, jitter) = (if n >= 100 { 2.0 } else { 10.0 }, 1.0, 1.2, 1.0);
    let mut y = init.to_vec();
    let sd = (y.iter().map(|v| v * v).sum::<f64>() / y.len().max(1) as f64).sqrt().max(1e-12);
    let scale = (n as f64).sqrt() * 2.0 / sd;
    y.iter_mut().for_each(|v| *v *= scale);
    let mut force = vec![0.0f64; n * 2];
    let mut old = vec![0.0f64; n * 2];
    let (mut speed, mut eff) = (1.0f64, 1.0f64);
    for _ in 0..iters {
        let tree = Tree::build(&y, &mass);
        let yr = &y;
        chunks_mut(&mut force, 2).enumerate().for_each(|(i, o)| {
            let (x0, y0, mi) = (yr[i * 2], yr[i * 2 + 1], mass[i]);
            let (mut fx, mut fy) = (0.0, 0.0);
            tree.visit(i, x0, y0, mi, theta, |dx, dy, d2, m| {
                let f = kr * mi * m / d2;
                fx += dx * f;
                fy += dy * f;
            });
            let d = (x0 * x0 + y0 * y0).sqrt();
            if d > 0.0 {
                fx -= kg * mi * x0 / d;
                fy -= kg * mi * y0 / d;
            }
            for (j, w) in g.edges(i) {
                fx -= w * (x0 - yr[j * 2]);
                fy -= w * (y0 - yr[j * 2 + 1]);
            }
            o[0] = fx;
            o[1] = fy;
        });
        // adaptive speed (Gephi ForceAtlas2.java)
        let (mut swing, mut traction) = (0.0, 0.0);
        let sw: Vec<f64> = (0..n)
            .map(|i| {
                let (fx, fy, ox, oy) = (force[i * 2], force[i * 2 + 1], old[i * 2], old[i * 2 + 1]);
                let s = mass[i] * ((fx - ox).powi(2) + (fy - oy).powi(2)).sqrt();
                swing += s;
                traction += mass[i] * 0.5 * ((fx + ox).powi(2) + (fy + oy).powi(2)).sqrt();
                s
            })
            .collect();
        let est = 0.05 * (n as f64).sqrt();
        let mut jt = jitter * est.sqrt().max((est * traction / (n as f64 * n as f64)).min(10.0));
        if traction > 0.0 && swing / traction > 2.0 {
            if eff > 0.05 {
                eff *= 0.5;
            }
            jt = jt.max(jitter);
        }
        let target = if swing > 0.0 { jt * eff * traction / swing } else { speed };
        if swing > jt * traction {
            if eff > 0.05 {
                eff *= 0.7;
            }
        } else if speed < 1000.0 {
            eff *= 1.3;
        }
        speed += (target - speed).min(0.5 * speed);
        chunks_mut(&mut *y, 2).enumerate().for_each(|(i, p)| {
            let f = speed / (1.0 + (speed * sw[i]).sqrt());
            p[0] += force[i * 2] * f;
            p[1] += force[i * 2 + 1] * f;
        });
        std::mem::swap(&mut old, &mut force);
    }
    y
}

#[cfg(test)]
mod tests {
    use super::Tree;

    #[test]
    fn tree_sums_all_other_masses_when_opened_fully() {
        let y = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.5, 0.5];
        let m = [1.0, 2.0, 3.0, 4.0, 5.0];
        let t = Tree::build(&y, &m);
        let mut tot = 0.0;
        t.visit(4, 0.5, 0.5, 5.0, 0.0, |_, _, _, mm| tot += mm);
        assert!((tot - 10.0).abs() < 1e-12, "{tot}");
    }
}
