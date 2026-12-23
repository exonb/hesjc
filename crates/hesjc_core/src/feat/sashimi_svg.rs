//! One region of a sashimi plot as an SVG picture: a track per group (depth, arcs with the reads of the junctions), below them the
//! annotated transcripts. Introns are drawn shorter than they are, exons to one scale.
use std::fmt::Write as _;

pub struct Row<'a> {
    pub name: &'a str,
    pub note: &'a str,
    /// depth per bin, and the junctions (start, end, reads)
    pub cov: Vec<f64>,
    pub junc: Vec<(u32, u32, f64)>,
}

pub struct Tx {
    pub name: String,
    pub minus: bool,
    pub exons: Vec<(i64, i64)>,
}

const LEFT: f64 = 190.0;
const WIDE: f64 = 900.0;
/// height of the arcs, of the depth, and of a whole track
const ARC: f64 = 60.0;
const DEPTH: f64 = 56.0;
const TRACK: f64 = ARC + DEPTH + 16.0;
const TX: f64 = 15.0;

/// Position -> x: knots, between them linear.
pub struct Scale(Vec<(f64, f64)>);

impl Scale {
    /// The region [lo, hi) with the stretches without an exon shortened to three times the root of their length.
    pub fn new(lo: i64, hi: i64, mut exons: Vec<(i64, i64)>) -> Scale {
        exons.sort_unstable();
        let mut v = vec![(lo as f64, 0.0)];
        let mut go = |to: i64, exon: bool| {
            let (p, x) = v[v.len() - 1];
            let g = to as f64 - p;
            if g > 0.0 {
                v.push((to as f64, x + if exon { g } else { g.min(3.0 * g.sqrt()) }));
            }
        };
        for (s, e) in exons {
            go(s.clamp(lo, hi), false);
            go(e.clamp(lo, hi), true);
        }
        go(hi, false);
        let f = WIDE / v[v.len() - 1].1.max(1.0);
        v.iter_mut().for_each(|k| k.1 = LEFT + k.1 * f);
        Scale(v)
    }

    fn x(&self, p: f64) -> f64 {
        let k = self.0.partition_point(|k| k.0 <= p).clamp(1, self.0.len() - 1);
        let ((p0, x0), (p1, x1)) = (self.0[k - 1], self.0[k]);
        x0 + (x1 - x0) * ((p - p0) / (p1 - p0)).clamp(0.0, 1.0)
    }

    /// Bins for the depth: about one per point of the picture, the exon edges among their borders.
    pub fn edges(&self) -> Vec<u32> {
        let mut v: Vec<u32> = Vec::new();
        for w in self.0.windows(2) {
            let n = (w[1].1 - w[0].1).ceil().min(w[1].0 - w[0].0).max(1.0);
            v.extend((0..n as usize).map(|i| (w[0].0 + (w[1].0 - w[0].0) * i as f64 / n) as u32));
        }
        v.extend(self.0.last().map(|k| k.0 as u32));
        v.dedup();
        v
    }
}

/// An oklch colour as the sRGB hex that every SVG program reads.
fn hex(l: f64, c: f64, h: f64) -> String {
    let (a, b) = (c * h.to_radians().cos(), c * h.to_radians().sin());
    let q = [l + 0.3963377774 * a + 0.2158037573 * b, l - 0.1055613458 * a - 0.0638541728 * b, l - 0.0894841775 * a - 1.2914855480 * b].map(|x| x * x * x);
    let m = [[4.0767416621, -3.3077115913, 0.2309699292], [-1.2684380046, 2.6097574011, -0.3413193965], [-0.0041960863, -0.7034186147, 1.7076147010]];
    m.iter().fold("#".into(), |s, r| {
        let x: f64 = r.iter().zip(&q).map(|(a, b)| a * b).sum::<f64>().clamp(0.0, 1.0);
        let x = if x <= 0.0031308 { 12.92 * x } else { 1.055 * x.powf(1.0 / 2.4) - 0.055 };
        format!("{s}{:02x}", (x * 255.0).round() as u8)
    })
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn num(x: f64) -> String {
    if x >= 10.0 || x.fract() < 0.05 { format!("{x:.0}") } else { format!("{x:.1}") }
}

/// `edges`: the borders of the bins. A track has its own scale, its top is written beside it.
pub fn svg(title: &str, chrom: &str, scale: &Scale, edges: &[u32], rows: &[Row], tx: &[Tx]) -> String {
    let (lo, hi) = (edges[0] as f64, edges[edges.len() - 1] as f64);
    let x = |p: f64| scale.x(p);
    let tx_top = 34.0 + TRACK * rows.len() as f64 + 10.0;
    let (w, h) = (LEFT + WIDE + 20.0, tx_top + TX * tx.len() as f64 + 34.0);
    let (ink, soft) = (hex(0.25, 0.0, 0.0), hex(0.55, 0.0, 0.0));
    let mut s = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"12\" fill=\"{ink}\">\n<rect width=\"{w}\" height=\"{h}\" fill=\"#ffffff\"/>\n<text x=\"{LEFT}\" y=\"20\" font-size=\"15\" font-weight=\"bold\">{}</text>\n", esc(title));
    for (i, r) in rows.iter().enumerate() {
        let col = hex(0.58, 0.13, 250.0 + 137.5 * i as f64);
        let base = 34.0 + TRACK * (i + 1) as f64 - 8.0;
        let top = r.cov.iter().copied().fold(0.0, f64::max);
        let y = |d: f64| base - DEPTH * d / top.max(1e-9);
        let _ = writeln!(s, "<text x=\"12\" y=\"{}\" font-weight=\"bold\">{}</text>\n<text x=\"12\" y=\"{}\" font-size=\"11\" fill=\"{soft}\">{}</text>\n<text x=\"{}\" y=\"{}\" font-size=\"11\" text-anchor=\"end\" fill=\"{soft}\">{}</text>", base - 30.0, esc(r.name), base - 15.0, esc(r.note), LEFT - 6.0, base - DEPTH + 10.0, num(top));
        let mut d = format!("M{:.1} {base:.1}", x(lo));
        for (c, e) in r.cov.iter().zip(edges.windows(2)) {
            let _ = write!(d, "V{:.1}H{:.1}", y(*c), x(e[1] as f64));
        }
        let _ = writeln!(s, "<path d=\"{d}V{base:.1}Z\" fill=\"{col}\"/>\n<path d=\"M{LEFT} {base:.1}H{:.1}\" stroke=\"{soft}\" stroke-width=\"0.8\"/>", LEFT + WIDE);
        let most = r.junc.iter().map(|j| j.2).fold(0.0, f64::max);
        let at = |p: u32| {
            // the depth at the exon side of an intron end: the higher of the bins around it
            let k = edges.partition_point(|&e| e <= p).clamp(1, edges.len() - 1);
            r.cov[k.saturating_sub(2)..(k + 1).min(r.cov.len())].iter().copied().fold(0.0, f64::max)
        };
        let mut shown: Vec<(u32, u32, f64)> = r.junc.iter().copied().filter(|j| j.2 >= (0.02 * most).max(1.0) && j.0 as f64 >= lo && j.1 as f64 <= hi).collect();
        shown.sort_by(|a, b| b.2.total_cmp(&a.2));
        let (mut arcs, mut labels) = (String::new(), String::new());
        let mut put: Vec<(f64, f64, f64)> = Vec::new();
        for (a, b, n) in shown {
            let (xa, xb, ya, yb) = (x(a as f64), x(b as f64), y(at(a)), y(at(b)));
            let peak = ya.min(yb) - (10.0 + (ARC - 16.0) * ((xb - xa) / WIDE).sqrt()).min(ARC - 10.0);
            // the middle of the curve is at 1/8 of its ends and 3/4 of its two handles
            let c = (peak - (ya + yb) / 8.0) / 0.75;
            let _ = writeln!(arcs, "<path d=\"M{xa:.1} {ya:.1}C{xa:.1} {c:.1} {xb:.1} {c:.1} {xb:.1} {yb:.1}\" fill=\"none\" stroke=\"{col}\" stroke-width=\"{:.1}\"/>", 0.8 + 2.2 * n / most);
            // a number moves out of the way of the larger ones; without room it is left to the table
            let (text, cx) = (num(n), (xa + xb) / 2.0);
            let half = 3.0 * text.len() as f64;
            let free = |y: &f64| *y > base - TRACK + 4.0 && put.iter().all(|q| (q.0 - cx).abs() > q.2 + half || (q.1 - y).abs() > 9.5);
            let Some(ty) = [0.0, -10.0, 10.0, -20.0, 20.0].iter().map(|d| peak + 3.0 + d).find(free) else { continue };
            put.push((cx, ty, half));
            let _ = writeln!(labels, "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10\" text-anchor=\"middle\" stroke=\"#ffffff\" stroke-width=\"2.5\" paint-order=\"stroke\">{}</text>", cx, ty, text);
        }
        s += &(arcs + &labels);
    }
    for (i, t) in tx.iter().enumerate() {
        let y = tx_top + TX * i as f64 + 6.0;
        let (Some(a), Some(b)) = (t.exons.iter().map(|e| e.0).min(), t.exons.iter().map(|e| e.1).max()) else { continue };
        let _ = writeln!(s, "<text x=\"{}\" y=\"{}\" font-size=\"10\" text-anchor=\"end\" fill=\"{soft}\">{} {}</text>\n<path d=\"M{:.1} {y}H{:.1}\" stroke=\"{soft}\" stroke-width=\"0.8\"/>", LEFT - 6.0, y + 3.5, esc(&t.name), if t.minus { "\u{2190}" } else { "\u{2192}" }, x(a as f64), x(b as f64));
        for e in t.exons.iter().filter(|e| (e.1 as f64) > lo && (e.0 as f64) < hi) {
            let _ = writeln!(s, "<rect x=\"{:.1}\" y=\"{}\" width=\"{:.1}\" height=\"9\" fill=\"{ink}\"/>", x(e.0 as f64), y - 4.5, (x(e.1 as f64) - x(e.0 as f64)).max(1.0));
        }
    }
    for (p, anchor) in [(lo, "start"), (hi, "end")] {
        let _ = writeln!(s, "<text x=\"{:.1}\" y=\"{}\" font-size=\"11\" text-anchor=\"{anchor}\" fill=\"{soft}\">{}:{:.0}</text>", x(p), h - 12.0, esc(chrom), p);
    }
    s + "</svg>\n"
}
