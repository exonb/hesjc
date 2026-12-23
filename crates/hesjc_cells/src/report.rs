//! Interactive view of a clustering, in two forms that share one page (report.html):
//! * a self-contained html file with the data embedded (marker genes only, tables gzip-compressed inside);
//! * a result folder for the generic viewer: `<key>.view.json.gz` (cells, layouts, categories, dot-plot genes, table
//!   list), `<key>.expr.bin` (every gene, one gzip block per gene, read on demand) and `viewer.html`, which opens any
//!   such folder (several data sets in one folder are offered in a list).
//!
//! Page: layouts, colour by any category or gene, filters with the rest in gray, split panels, zoom, hover, lasso;
//! dot plot, composition with a beta-binomial test; settings kept in the browser and exportable as view-config.json.

use crate::types::Qc;
use anyhow::Result;
use he_par::Par;
use std::fmt::Write as _;
use std::io::Write as _;

const TEMPLATE: &str = include_str!("report.html");

pub struct Category {
    pub name: String,
    pub levels: Vec<String>,
    pub codes: Vec<u32>,
    /// optional fixed colours per level
    pub colors: Option<Vec<String>>,
    /// a two-level flag (level 1 = flagged), shown as a count in the page header
    pub flag: bool,
}

pub struct GeneValues {
    pub name: String,
    /// log expression per cell
    pub vals: Vec<f32>,
}

/// gene-set header over the dot plot columns: (name, first column, number of columns)
pub struct GeneSet {
    pub name: String,
    pub start: usize,
    pub len: usize,
}

/// a table embedded for download (gzip + base64 in the page)
pub struct EmbeddedFile {
    pub name: String,
    pub desc: String,
    pub content: Vec<u8>,
}

/// a table next to the view files, offered for download by the viewer (a .tsv is converted to CSV there)
pub struct TableRef {
    pub file: String,
    pub name: String,
    pub desc: String,
    pub size: u64,
}

/// Where each gene's block is in the expression file.
pub struct ExprIndex {
    pub file: String,
    pub genes: Vec<String>,
    pub off: Vec<u64>,
    pub len: Vec<u32>,
    pub max: Vec<f32>,
}

/// Distinct colour number i: golden-angle hue steps, lightness alternating, no grays (neighbours always differ).
pub fn distinct_color(i: usize) -> String {
    const FIRST: [&str; 9] = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22"];
    if i < FIRST.len() {
        return FIRST[i].into();
    }
    let k = i - FIRST.len();
    let h = (k as f64 * 137.508 + 20.0) % 360.0;
    let mut l = if k % 2 == 0 { 0.42 } else { 0.58 };
    if (40.0..80.0).contains(&h) {
        l -= 0.08; // yellows read pale
    }
    let s = 0.72;
    let c = (1.0 - (2.0 * l - 1.0f64).abs()) * s;
    let hp = h / 60.0;
    let x = c * (1.0 - (hp % 2.0 - 1.0).abs());
    let (r, g, b) = match hp as u32 {
        0 => (c, x, 0.0),
        1 => (x, c, 0.0),
        2 => (0.0, c, x),
        3 => (0.0, x, c),
        4 => (x, 0.0, c),
        _ => (c, 0.0, x),
    };
    let m = l - c / 2.0;
    let to = |v: f64| ((v + m) * 255.0).round().clamp(0.0, 255.0) as u8;
    format!("#{:02x}{:02x}{:02x}", to(r), to(g), to(b))
}

pub struct Report<'a> {
    pub title: &'a str,
    /// short name for downloaded files
    pub slug: &'a str,
    pub note: &'a str,
    pub ids: &'a [String],
    /// 2-D layouts: display name, n x 2 coordinates; the first is shown first
    pub layouts: &'a [(String, &'a [f64])],
    pub cats: &'a [Category],
    /// dot-plot genes (names) and their header sets
    pub dot_genes: &'a [String],
    pub sets: &'a [GeneSet],
    pub color_by: &'a str,
    pub dot_rows: &'a str,
    /// per-cell QC: detected genes, UMIs, mitochondrial % (filtered in the page)
    pub qc: Option<&'a Qc>,
}

fn js_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '<' => o.push_str("\\u003c"),
            '>' => o.push_str("\\u003e"),
            '&' => o.push_str("\\u0026"),
            c if (c as u32) < 0x20 => {
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn html_esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn base64(b: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(b.len().div_ceil(3) * 4);
    for ch in b.chunks(3) {
        let v = (ch[0] as u32) << 16 | (*ch.get(1).unwrap_or(&0) as u32) << 8 | *ch.get(2).unwrap_or(&0) as u32;
        o.push(T[(v >> 18) as usize & 63] as char);
        o.push(T[(v >> 12) as usize & 63] as char);
        o.push(if ch.len() > 1 { T[(v >> 6) as usize & 63] as char } else { '=' });
        o.push(if ch.len() > 2 { T[v as usize & 63] as char } else { '=' });
    }
    o
}

fn list<T>(v: &[T], f: impl Fn(&T) -> String) -> String {
    let mut o = String::from("[");
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            o.push(',');
        }
        o.push_str(&f(x));
    }
    o.push(']');
    o
}

/// The data object of the page, without the closing brace (callers add their own fields).
fn data_open(r: &Report) -> String {
    let n = r.ids.len();
    let mut d = String::new();
    let _ = write!(
        d,
        "{{\"version\":1,\"n\":{n},\"title\":{},\"note\":{},\"slug\":{},\"colorBy\":{},\"dotRows\":{}",
        js_str(r.title),
        js_str(r.note),
        js_str(r.slug),
        js_str(r.color_by),
        js_str(r.dot_rows)
    );
    let _ = write!(d, ",\"ids\":{}", list(r.ids, |s| js_str(s)));
    let _ = write!(
        d,
        ",\"layouts\":{}",
        list(r.layouts, |(name, xy)| {
            // 4 significant digits of the layout's range are plenty for a picture
            let span = xy.iter().fold(0f64, |m, v| m.max(v.abs())).max(1e-12);
            let dec = (3 - span.log10().floor() as i32).clamp(0, 8) as usize;
            format!(
                "{{\"name\":{},\"x\":{},\"y\":{}}}",
                js_str(name),
                list(&(0..n).map(|i| xy[i * 2]).collect::<Vec<_>>(), |v| format!("{v:.dec$}")),
                list(&(0..n).map(|i| xy[i * 2 + 1]).collect::<Vec<_>>(), |v| format!("{v:.dec$}"))
            )
        })
    );
    let _ = write!(
        d,
        ",\"cats\":{}",
        list(r.cats, |c| {
            let mut o = format!(
                "{{\"name\":{},\"flag\":{},\"levels\":{},\"codes\":{}",
                js_str(&c.name),
                c.flag,
                list(&c.levels, |s| js_str(s)),
                list(&c.codes, |v| v.to_string())
            );
            if let Some(cl) = &c.colors {
                let _ = write!(o, ",\"colors\":{}", list(cl, |s| js_str(s)));
            }
            o.push('}');
            o
        })
    );
    if let Some(q) = r.qc {
        let _ = write!(
            d,
            ",\"qc\":{{\"genes\":{},\"umi\":{},\"mt\":{}}}",
            list(&q.genes, |v| v.to_string()),
            list(&q.umi, |v| format!("{v:.0}")),
            list(&q.mt, |v| format!("{v:.2}"))
        );
    }
    let _ = write!(d, ",\"dotGenes\":{}", list(r.dot_genes, |s| js_str(s)));
    let _ = write!(d, ",\"sets\":{}", list(r.sets, |s| format!("{{\"name\":{},\"start\":{},\"len\":{}}}", js_str(&s.name), s.start, s.len)));
    d
}

fn quantize(v: &[f32]) -> (f32, Vec<u8>) {
    let mx = v.iter().copied().fold(0f32, f32::max);
    (mx, v.iter().map(|&x| if x <= 0.0 || mx <= 0.0 { 0 } else { ((x / mx * 255.0).round() as u8).max(1) }).collect())
}

/// Self-contained html: data, the dot-plot genes' values and the tables inside.
pub fn write_html(path: &str, r: &Report, genes: &[GeneValues], files: &[EmbeddedFile]) -> Result<()> {
    let mut d = data_open(r);
    let _ = write!(
        d,
        ",\"genes\":{}",
        list(genes, |g| {
            let (mx, q) = quantize(&g.vals);
            format!("{{\"name\":{},\"max\":{mx:.4},\"q\":\"{}\"}}", js_str(&g.name), base64(&q))
        })
    );
    let _ = write!(
        d,
        ",\"files\":{}}}",
        list(files, |f| format!("{{\"name\":{},\"desc\":{},\"size\":{},\"gz\":\"{}\"}}", js_str(&f.name), js_str(&f.desc), f.content.len(), base64(&he_zip::gzip(&f.content))))
    );
    let html = TEMPLATE.replace("__TITLE__", &html_esc(r.title)).replacen("/*DATA*/", &d, 1);
    std::fs::write(path, html)?;
    Ok(())
}

/// Every gene's expression for the viewer: per gene one gzip block holding varint(count), the varint gaps between
/// the cells that express it, then one byte per such cell (value / gene max * 255, at least 1).
pub fn write_expr(path: &str, file_name: &str, genes: &[String], cols: &[Vec<(u32, f32)>]) -> Result<ExprIndex> {
    let blocks: Vec<(f32, Vec<u8>)> = he_par::par(cols)
        .map(|col| {
            let mx = col.iter().fold(0f32, |m, x| m.max(x.1));
            let mut b = Vec::with_capacity(col.len() * 3 + 8);
            let varint = |b: &mut Vec<u8>, mut v: u64| loop {
                let byte = (v & 0x7f) as u8;
                v >>= 7;
                if v == 0 {
                    b.push(byte);
                    break;
                }
                b.push(byte | 0x80);
            };
            varint(&mut b, col.len() as u64);
            let mut prev = 0u64;
            for &(i, _) in col {
                varint(&mut b, i as u64 - prev);
                prev = i as u64;
            }
            for &(_, v) in col {
                b.push(if mx <= 0.0 { 0 } else { ((v / mx * 255.0).round() as u8).max(1) });
            }
            // most blocks are tiny: give back the room the compressor reserved
            let mut z = he_zip::gzip(&b);
            z.shrink_to_fit();
            (mx, z)
        })
        .collect();
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut idx = ExprIndex { file: file_name.into(), genes: genes.to_vec(), off: Vec::new(), len: Vec::new(), max: Vec::new() };
    let mut pos = 0u64;
    for (mx, b) in &blocks {
        w.write_all(b)?;
        idx.off.push(pos);
        idx.len.push(b.len() as u32);
        idx.max.push(*mx);
        pos += b.len() as u64;
    }
    w.flush()?;
    Ok(idx)
}

/// `<key>.view.json.gz` for the viewer.
pub fn write_view(path: &str, r: &Report, expr: &ExprIndex, tables: &[TableRef]) -> Result<()> {
    let mut d = data_open(r);
    let _ = write!(
        d,
        ",\"expr\":{{\"file\":{},\"genes\":{},\"off\":{},\"len\":{},\"max\":{}}}",
        js_str(&expr.file),
        list(&expr.genes, |s| js_str(s)),
        list(&expr.off, |v| v.to_string()),
        list(&expr.len, |v| v.to_string()),
        list(&expr.max, |v| format!("{v:.4}"))
    );
    let _ = write!(
        d,
        ",\"tables\":{}}}",
        list(tables, |t| format!("{{\"file\":{},\"name\":{},\"desc\":{},\"size\":{}}}", js_str(&t.file), js_str(&t.name), js_str(&t.desc), t.size))
    );
    std::fs::write(path, he_zip::gzip(d.as_bytes()))?;
    Ok(())
}

/// The generic viewer page (no data inside; it opens a folder).
pub fn viewer_html() -> String {
    TEMPLATE.replace("__TITLE__", "single-cell viewer").replacen("/*DATA*/", "null", 1)
}
