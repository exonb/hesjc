//! Reading count matrices: 10x `.h5`, `.h5ad`, or the three files matrix.mtx / features.tsv / barcodes.tsv.

use anyhow::{bail, Context, Result};
use he_h5::tenx::Matrix;
use std::collections::HashSet;
use std::io::{BufRead, Read};
use std::path::Path;

/// The matrix of sample `name` at `path`: a 10x `.h5` file, a `.h5ad` file, a folder with matrix.mtx, features.tsv (or
/// genes.tsv) and barcodes.tsv, or the prefix of such files (`dir/GSM1_` for `dir/GSM1_matrix.mtx.gz`); plain or .gz.
pub fn read(name: &str, path: &str) -> Result<Matrix> {
    let p = Path::new(path);
    let ext = |e: &str| p.is_file() && p.extension().is_some_and(|x| x.eq_ignore_ascii_case(e));
    let m = if ext("h5") {
        he_h5::tenx::read(p)
    } else if ext("h5ad") {
        he_h5::h5ad::read(p)
    } else if p.is_dir() {
        read_mtx(&format!("{}/", path.trim_end_matches(['/', '\\'])))
    } else {
        read_mtx(path)
    };
    m.with_context(|| format!("sample {name}"))
}

/// Every sample (name, path), read side by side.
pub fn read_all(samples: &[(String, String)]) -> Result<Vec<(String, Matrix)>> {
    he_par::map(samples, |(n, p)| read(n, p).map(|m| (n.clone(), m))).into_iter().collect()
}

/// A list of cells, one NAME:BARCODE per line.
pub fn read_cells(path: &Path) -> Result<HashSet<String>> {
    Ok(crate::table::lines(path)?.collect::<std::io::Result<_>>()?)
}

/// The first of PREFIX + name(.gz) that exists.
fn open(prefix: &str, names: &[&str]) -> Result<he_zip::Reader<'static>> {
    for n in names {
        for p in [format!("{prefix}{n}.gz"), format!("{prefix}{n}")] {
            if Path::new(&p).exists() {
                return he_zip::open(&p).with_context(|| format!("open {p}"));
            }
        }
    }
    bail!("none of {} found under prefix {prefix}", names.join(" / "))
}

fn parse_uint(b: &[u8]) -> Option<u64> {
    if b.is_empty() || b.len() > 18 {
        return None;
    }
    b.iter().try_fold(0u64, |v, c| c.is_ascii_digit().then(|| v * 10 + (c - b'0') as u64))
}

fn fields(line: &[u8]) -> impl Iterator<Item = &[u8]> {
    line.split(|c| c.is_ascii_whitespace()).filter(|s| !s.is_empty())
}

/// "row col value" lines of a chunk, 0-based; values may be integers or reals.
fn parse_chunk(chunk: &[u8]) -> Result<Vec<(u32, u32, f64)>> {
    let mut out = Vec::with_capacity(chunk.len() / 10);
    for line in chunk.split(|&c| c == b'\n') {
        let mut it = fields(line);
        let Some(a) = it.next().filter(|a| a[0] != b'%') else { continue };
        let (Some(b), Some(v)) = (it.next(), it.next()) else { bail!("bad matrix line: {}", String::from_utf8_lossy(line)) };
        let r = parse_uint(a).context("bad row index")?;
        let c = parse_uint(b).context("bad column index")?;
        let v = match parse_uint(v) {
            Some(x) => x as f64,
            None => std::str::from_utf8(v)?.parse()?,
        };
        if r == 0 || c == 0 {
            bail!("matrix indices are 1-based");
        }
        if v != 0.0 {
            out.push(((r - 1) as u32, (c - 1) as u32, v));
        }
    }
    Ok(out)
}

/// matrix.mtx is decompressed into memory and its entries parsed in parallel chunks.
fn read_mtx(prefix: &str) -> Result<Matrix> {
    let mut m = Matrix::default();
    for line in open(prefix, &["features.tsv", "genes.tsv"])?.lines() {
        let line = line?;
        let mut it = line.split('\t');
        let id = it.next().unwrap_or("");
        m.feature_name.push(it.next().unwrap_or(id).to_string());
        m.feature_type.push(it.next().unwrap_or("Gene Expression").to_string());
        m.feature_id.push(id.to_string());
    }
    m.barcodes = open(prefix, &["barcodes.tsv"])?.lines().collect::<std::io::Result<_>>()?;
    let (ng, nb) = (m.feature_id.len(), m.barcodes.len());
    let mut buf = Vec::new();
    open(prefix, &["matrix.mtx"])?.read_to_end(&mut buf)?;
    // header: comment lines, then "rows cols entries"
    let mut pos = 0;
    let mut dims = None;
    while dims.is_none() && pos < buf.len() {
        let end = buf[pos..].iter().position(|&c| c == b'\n').map_or(buf.len(), |e| pos + e);
        let mut f = fields(&buf[pos..end]);
        pos = end + 1;
        if let Some(a) = f.next().filter(|a| a[0] != b'%') {
            dims = Some((parse_uint(a).context("bad header")?, f.next().and_then(parse_uint).context("bad header")?));
        }
    }
    let (nr, nc) = dims.with_context(|| format!("{prefix}matrix.mtx: no header"))?;
    if nr as usize != ng || nc as usize != nb {
        bail!("{prefix}matrix.mtx is {nr} x {nc}, features {ng} and barcodes {nb}");
    }
    // the body cut at line ends into chunks of about 4 MB
    let body = &buf[pos.min(buf.len())..];
    let mut cuts = vec![0usize];
    while cuts[cuts.len() - 1] < body.len() {
        let s = cuts[cuts.len() - 1] + (4 << 20);
        cuts.push(if s >= body.len() { body.len() } else { body[s..].iter().position(|&c| c == b'\n').map_or(body.len(), |e| s + e + 1) });
    }
    let parts: Vec<Vec<(u32, u32, f64)>> = he_par::map(&cuts.windows(2).collect::<Vec<_>>(), |w| parse_chunk(&body[w[0]..w[1]])).into_iter().collect::<Result<_>>()?;
    drop(buf);
    // entries by barcode
    let mut indptr = vec![0usize; nb + 1];
    for &(r, c, _) in parts.iter().flatten() {
        if r as usize >= ng || c as usize >= nb {
            bail!("{prefix}matrix.mtx: index out of range");
        }
        indptr[c as usize + 1] += 1;
    }
    for i in 0..nb {
        indptr[i + 1] += indptr[i];
    }
    let mut fill = indptr.clone();
    m.indices = vec![0; indptr[nb]];
    m.data = vec![0.0; indptr[nb]];
    for (r, c, v) in parts.into_iter().flatten() {
        let q = &mut fill[c as usize];
        m.indices[*q] = r;
        m.data[*q] = v;
        *q += 1;
    }
    m.indptr = indptr;
    Ok(m)
}
