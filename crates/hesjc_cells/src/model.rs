//! CellAssign-type mixture: cell n of type c has, for marker gene g,
//!     y_ng ~ NB(mu_ngc, phi),  log mu_ngc = log s_n + beta_g + w_g,batch(n) + rho_gc * delta_gc,
//! with delta_gc >= min_delta, w_g,0 = 0 and type proportions pi. The dispersion is phi_g in the baseline state and
//! phi_gc in a type that over-expresses g (one dispersion per gene would let a bimodal marker be explained by a wide
//! distribution instead of by over-expression; CellAssign ties dispersion to the mean for the same reason).
//! Fitted by EM: the E step gives the posterior gamma_nc; the M step updates pi in closed form and, gene by gene,
//! (beta, w, delta) by Fisher scoring of the gamma-weighted NB log-likelihood and each dispersion by a Newton step
//! on its log.

use crate::special::{digamma, ln_gamma, trigamma};
use crate::types::{AssignOpts, Fit};
use he_par::{chunks_mut, Par};

pub struct Data<'a> {
    /// counts, cells x genes, row-major
    pub y: &'a [f64],
    /// log size factor per cell
    pub logs: &'a [f64],
    pub batch: &'a [usize],
    pub n: usize,
    pub g: usize,
    pub c: usize,
    pub nb: usize,
    /// marker matrix, genes x types, row-major
    pub rho: &'a [bool],
}

/// NB log-pmf without the terms that do not depend on mu.
#[inline]
fn nb_mu(y: f64, mu: f64, phi: f64) -> f64 {
    let l = phi * (phi / (phi + mu)).ln();
    if y > 0.0 {
        l + y * (mu / (phi + mu)).ln()
    } else {
        l
    }
}

/// NB log-pmf without the ln y! term (the dispersion differs between states, so lnΓ(y+φ) - lnΓ(φ) is kept).
#[inline]
fn nb_full(y: f64, mu: f64, phi: f64) -> f64 {
    let l = nb_mu(y, mu, phi);
    if y > 0.0 {
        l + ln_gamma(y + phi) - ln_gamma(phi)
    } else {
        l
    }
}

/// E step: posteriors into gamma, returns the log-likelihood.
fn estep(d: &Data, p: &Fit, types_of: &[Vec<usize>], gamma: &mut [f64]) -> f64 {
    let (g, c, nb) = (d.g, d.c, d.nb);
    // one term per cell, summed in order: the same for any number of threads
    let ll: Vec<f64> = chunks_mut(gamma, c)
        .enumerate()
        .map(|(n, gn)| {
            let b = d.batch[n];
            let yr = &d.y[n * g..(n + 1) * g];
            let mut acc = p.log_pi.clone();
            let (mut base, mut cst) = (0.0, 0.0);
            for gi in 0..g {
                let y = yr[gi];
                let mu0 = (d.logs[n] + p.beta[gi] + p.w[gi * nb + b]).exp();
                let l0 = nb_full(y, mu0, p.phi[gi]);
                base += l0;
                if y > 0.0 {
                    cst -= ln_gamma(y + 1.0);
                }
                for &ci in &types_of[gi] {
                    acc[ci] += nb_full(y, mu0 * p.delta[gi * c + ci].exp(), p.phi_on[gi * c + ci]) - l0;
                }
            }
            let m = acc.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let s: f64 = acc.iter().map(|a| (a - m).exp()).sum();
            for (o, a) in gn.iter_mut().zip(&acc) {
                *o = (a - m).exp() / s;
            }
            m + s.ln() + base + cst
        })
        .collect();
    ll.iter().sum()
}

/// Solve the small dense system a x = b (Gaussian elimination, partial pivoting).
fn solve(mut a: Vec<f64>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let p = b.len();
    for k in 0..p {
        let piv = (k..p).max_by(|&i, &j| a[i * p + k].abs().total_cmp(&a[j * p + k].abs()))?;
        if a[piv * p + k].abs() < 1e-300 {
            return None;
        }
        if piv != k {
            for j in 0..p {
                a.swap(k * p + j, piv * p + j);
            }
            b.swap(k, piv);
        }
        for i in k + 1..p {
            let f = a[i * p + k] / a[k * p + k];
            if f != 0.0 {
                for j in k..p {
                    a[i * p + j] -= f * a[k * p + j];
                }
                b[i] -= f * b[k];
            }
        }
    }
    let mut x = vec![0.0; p];
    for k in (0..p).rev() {
        let s: f64 = (k + 1..p).map(|j| a[k * p + j] * x[j]).sum();
        x[k] = (b[k] - s) / a[k * p + k];
    }
    Some(x)
}

struct GeneFit {
    beta: f64,
    w: Vec<f64>,
    delta: Vec<f64>,
    phi: f64,
    phi_on: Vec<f64>,
}

/// strength of the pull of each over-expressed-state log dispersion towards the gene's baseline log dispersion
const DISP_PULL: f64 = 1.0;

/// Newton step on t = log phi for one dispersion from the weighted (y, mu) terms; `lam` pulls t towards `t0`.
fn phi_step(phi: f64, g1: f64, g2: f64, lam: f64, t0: f64) -> f64 {
    let t = phi.ln();
    let gt = phi * g1 - lam * (t - t0);
    let ht = phi * phi * g2 + phi * g1 - lam;
    let dt = if ht < -1e-12 { -gt / ht } else { 0.5 * gt.signum() };
    (t + dt.clamp(-2.0, 2.0)).exp().clamp(1e-4, 1e8)
}

/// M step for one gene: Fisher scoring on (beta, w_1.., delta_k..), then a Newton step on each log dispersion
/// (baseline state, and every type that over-expresses the gene).
#[allow(clippy::too_many_arguments)]
fn mstep_gene(d: &Data, gi: usize, types: &[usize], beta: f64, w: &[f64], delta: &[f64], phi: f64, phi_on: &[f64], gamma: &[f64], min_delta: f64) -> GeneFit {
    let (g, c, nb) = (d.g, d.c, d.nb);
    let k = types.len();
    let np = nb + k; // beta, w_1..w_{nb-1}, delta_0..delta_{k-1}
    let mut th = Vec::with_capacity(np);
    th.push(beta);
    th.extend_from_slice(&w[1..]);
    th.extend_from_slice(delta);
    // weighted (cell, type-group) terms: the types without this marker share the baseline mean
    let terms = |th: &[f64], f: &mut dyn FnMut(usize, f64, f64, Option<usize>)| {
        for n in 0..d.n {
            let b = d.batch[n];
            let eta0 = d.logs[n] + th[0] + if b > 0 { th[b] } else { 0.0 };
            let gr = &gamma[n * c..(n + 1) * c];
            let mut rest = 1.0;
            for (j, &ci) in types.iter().enumerate() {
                rest -= gr[ci];
                if gr[ci] > 1e-10 {
                    f(n, gr[ci], eta0 + th[nb + j], Some(j));
                }
            }
            if rest > 1e-10 {
                f(n, rest, eta0, None);
            }
        }
    };
    // expected complete-data log-likelihood of this gene (+ the dispersion pull); every update below must not lower it,
    // otherwise EM is no longer monotone and can cycle
    let obj = |th: &[f64], phi: f64, phi_on: &[f64]| -> f64 {
        let mut q = 0.0;
        terms(th, &mut |n, wt, eta, j| {
            q += wt * nb_full(d.y[n * g + gi], eta.exp(), j.map_or(phi, |j| phi_on[j]));
        });
        q - 0.5 * DISP_PULL * phi_on.iter().map(|p| (p.ln() - phi.ln()).powi(2)).sum::<f64>()
    };
    // with the dispersions fixed, lnΓ(y + φ) - lnΓ(φ) and the pull are constant: the (beta, w, delta) steps are
    // checked on the cheaper mean-dependent part only
    let obj_mu = |th: &[f64]| -> f64 {
        let mut q = 0.0;
        terms(th, &mut |n, wt, eta, j| {
            q += wt * nb_mu(d.y[n * g + gi], eta.exp(), j.map_or(phi, |j| phi_on[j]));
        });
        q
    };
    let mut q_cur = obj_mu(&th);
    for _ in 0..2 {
        let mut grad = vec![0.0; np];
        let mut info = vec![0.0; np * np];
        terms(&th, &mut |n, wt, eta, j| {
            let y = d.y[n * g + gi];
            let mu = eta.exp();
            let ph = j.map_or(phi, |j| phi_on[j]);
            let f = ph / (ph + mu);
            let s = wt * (y - mu) * f;
            let h = wt * mu * f;
            let b = d.batch[n];
            let mut idx = [0usize; 3];
            let mut m = 1;
            if b > 0 {
                idx[m] = b;
                m += 1;
            }
            if let Some(j) = j {
                idx[m] = nb + j;
                m += 1;
            }
            for &i in &idx[..m] {
                grad[i] += s;
                for &l in &idx[..m] {
                    info[i * np + l] += h;
                }
            }
        });
        for i in 0..np {
            info[i * np + i] += 1e-6 + if i >= nb { 1e-3 } else { 0.0 };
        }
        let Some(mut step) = solve(info, grad) else { break };
        let big = step.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        if big > 1.0 {
            step.iter_mut().for_each(|x| *x /= big);
        }
        // step halving: accept the first trial that does not lower the objective
        let mut moved = false;
        let mut a = 1.0;
        for _ in 0..10 {
            let mut tr: Vec<f64> = th.iter().zip(&step).map(|(t, s)| t + a * s).collect();
            for t in tr[nb..].iter_mut() {
                *t = t.max(min_delta);
            }
            let q = obj_mu(&tr);
            if q >= q_cur {
                th = tr;
                q_cur = q;
                moved = true;
                break;
            }
            a *= 0.5;
        }
        if !moved || big < 1e-8 {
            break;
        }
    }
    // dispersions: index 0 = baseline state, 1 + j = over-expressed in types[j]
    let mut g1 = vec![0.0; k + 1];
    let mut g2 = vec![0.0; k + 1];
    terms(&th, &mut |n, wt, eta, j| {
        let y = d.y[n * g + gi];
        let mu = eta.exp();
        let s = j.map_or(0, |j| j + 1);
        let ph = j.map_or(phi, |j| phi_on[j]);
        let pm = ph + mu;
        let (dg, tg) = if y > 0.0 { (digamma(y + ph) - digamma(ph), trigamma(y + ph) - trigamma(ph)) } else { (0.0, 0.0) };
        g1[s] += wt * (dg + (ph / pm).ln() + 1.0 - (y + ph) / pm);
        g2[s] += wt * (tg + 1.0 / ph - 2.0 / pm + (y + ph) / (pm * pm));
    });
    let phi_prop = phi_step(phi, g1[0], g2[0], 0.0, 0.0);
    // a weak pull towards the baseline dispersion keeps rare types stable
    let on_prop: Vec<f64> = (0..k).map(|j| phi_step(phi_on[j], g1[j + 1], g2[j + 1], DISP_PULL, phi_prop.ln())).collect();
    // joint step in log space, halved until the objective does not fall
    let (mut phi_new, mut phi_on_new) = (phi, phi_on.to_vec());
    let q_cur = obj(&th, phi, phi_on);
    let mut a = 1.0;
    for _ in 0..10 {
        let mix = |old: f64, new: f64| (old.ln() + a * (new.ln() - old.ln())).exp();
        let tp = mix(phi, phi_prop);
        let to: Vec<f64> = phi_on.iter().zip(&on_prop).map(|(&o, &n)| mix(o, n)).collect();
        if obj(&th, tp, &to) >= q_cur {
            phi_new = tp;
            phi_on_new = to;
            break;
        }
        a *= 0.5;
    }
    let mut wn = vec![0.0; nb];
    wn[1..].copy_from_slice(&th[1..nb]);
    GeneFit { beta: th[0], w: wn, delta: th[nb..].to_vec(), phi: phi_new, phi_on: phi_on_new }
}

/// M step: type proportions, then every gene's parameters (in parallel) for the given responsibilities.
fn mstep_all(d: &Data, p: &mut Fit, types_of: &[Vec<usize>], gamma: &[f64], o: &AssignOpts) {
    let (n, g, c, nb) = (d.n, d.g, d.c, d.nb);
    for ci in 0..c {
        let s: f64 = (0..n).map(|i| gamma[i * c + ci]).sum();
        p.log_pi[ci] = (s / n as f64).max(1e-12).ln();
    }
    let upd: Vec<GeneFit> = he_par::map_range(g, |gi| {
        let dl: Vec<f64> = types_of[gi].iter().map(|&ci| p.delta[gi * c + ci]).collect();
        let po: Vec<f64> = types_of[gi].iter().map(|&ci| p.phi_on[gi * c + ci]).collect();
        mstep_gene(d, gi, &types_of[gi], p.beta[gi], &p.w[gi * nb..(gi + 1) * nb], &dl, p.phi[gi], &po, gamma, o.min_delta)
    });
    for (gi, u) in upd.into_iter().enumerate() {
        p.beta[gi] = u.beta;
        p.w[gi * nb..(gi + 1) * nb].copy_from_slice(&u.w);
        for (j, &ci) in types_of[gi].iter().enumerate() {
            p.delta[gi * c + ci] = u.delta[j];
            p.phi_on[gi * c + ci] = u.phi_on[j];
        }
        p.phi[gi] = u.phi;
    }
}

/// Starting responsibilities: per cell, the mean z-score of ln(1 + y / s) over each type's markers (marker-less
/// types score 0), turned into probabilities by a softmax.
fn score_start(d: &Data, types_of: &[Vec<usize>]) -> Vec<f64> {
    let (n, g, c) = (d.n, d.g, d.c);
    let mut z = vec![0.0f64; n * g];
    for gi in 0..g {
        let v: Vec<f64> = (0..n).map(|i| (1.0 + d.y[i * g + gi] / d.logs[i].exp()).ln()).collect();
        let m = v.iter().sum::<f64>() / n as f64;
        let sd = (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / n as f64).sqrt();
        for i in 0..n {
            z[i * g + gi] = if sd > 1e-12 { (v[i] - m) / sd } else { 0.0 };
        }
    }
    let mut nmark = vec![0usize; c];
    for t in types_of {
        for &ci in t {
            nmark[ci] += 1;
        }
    }
    let mut gamma = vec![0.0; n * c];
    chunks_mut(&mut gamma, c).enumerate().for_each(|(i, gr)| {
        let mut s = vec![0.0; c];
        for gi in 0..g {
            for &ci in &types_of[gi] {
                s[ci] += z[i * g + gi];
            }
        }
        for ci in 0..c {
            s[ci] = if nmark[ci] > 0 { 3.0 * s[ci] / nmark[ci] as f64 } else { 0.0 };
        }
        let mx = s.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let tot: f64 = s.iter().map(|x| (x - mx).exp()).sum();
        for ci in 0..c {
            gr[ci] = (s[ci] - mx).exp() / tot;
        }
    });
    gamma
}

pub fn fit(d: &Data, o: &AssignOpts, log: &dyn Fn(&str)) -> Fit {
    let (n, g, c, nb) = (d.n, d.g, d.c, d.nb);
    let types_of: Vec<Vec<usize>> = (0..g).map(|gi| (0..c).filter(|&ci| d.rho[gi * c + ci]).collect()).collect();
    // baseline start: 75th percentile of y / s (low for specific markers, ambient level for the rest)
    let beta: Vec<f64> = (0..g)
        .map(|gi| {
            let mut v: Vec<f64> = (0..n).map(|i| d.y[i * g + gi] / d.logs[i].exp()).collect();
            let q = (0.75 * (n - 1) as f64) as usize;
            v.select_nth_unstable_by(q, |a, b| a.total_cmp(b));
            (v[q] + 0.05).ln()
        })
        .collect();
    let mut p = Fit {
        beta,
        w: vec![0.0; g * nb],
        delta: vec![o.min_delta + 1.0; g * c],
        phi: vec![1.0; g],
        phi_on: vec![1.0; g * c],
        log_pi: vec![-(c as f64).ln(); c],
        gamma: vec![1.0 / c as f64; n * c],
        loglik: f64::NEG_INFINITY,
        iters: 0,
    };
    // start from responsibilities given by marker scores, not from the parameters alone: when one type is the
    // majority (capillary endothelium, resident macrophages) its markers are high in most cells and a start from the
    // parameters lets EM take them as background and give those cells to another type
    p.gamma = score_start(d, &types_of);
    let g0 = p.gamma.clone();
    for _ in 0..3 {
        mstep_all(d, &mut p, &types_of, &g0, o);
    }
    let mut gamma = vec![0.0; n * c];
    let mut prev = f64::NEG_INFINITY;
    let mut quiet = 0;
    for it in 1..=o.max_iter {
        // EM objective: log-likelihood minus the dispersion pull (monotone up to the step-halving tolerance)
        let pen: f64 = (0..g).map(|gi| types_of[gi].iter().map(|&ci| (p.phi_on[gi * c + ci].ln() - p.phi[gi].ln()).powi(2)).sum::<f64>()).sum();
        let ll = estep(d, &p, &types_of, &mut gamma) - 0.5 * DISP_PULL * pen;
        mstep_all(d, &mut p, &types_of, &gamma, o);
        p.iters = it;
        let rel = (ll - prev).abs() / ll.abs().max(1.0);
        // largest change of any cell's posterior since the last iteration: the assignments are what we report
        let dg = he_par::par(&gamma).zip(&p.gamma).map(|(a, b)| (a - b).abs()).reduce(|| 0.0, f64::max);
        std::mem::swap(&mut p.gamma, &mut gamma);
        if it == 1 || it % 10 == 0 {
            log(&format!("  EM {it:>4}  log-lik {ll:.4}  rel change {rel:.2e}  max posterior change {dg:.2e}"));
        }
        // stop only after three quiet iterations in a row (EM can sit on a plateau before a better configuration)
        quiet = if rel < o.tol || dg < o.gamma_tol { quiet + 1 } else { 0 };
        if it > 5 && quiet >= 3 {
            log(&format!("  EM {it:>4}  log-lik {ll:.4}  converged"));
            break;
        }
        prev = ll;
    }
    p.loglik = estep(d, &p, &types_of, &mut gamma);
    p.gamma = gamma;
    p
}
