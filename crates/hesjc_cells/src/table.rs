//! The tables: CSV written, CSV or TSV read.

use anyhow::{Context, Result};
use std::borrow::Cow;
use std::fs::File;
use std::io::{BufRead, BufWriter};
use std::path::Path;

/// A field, quoted when it holds a comma, a quote or a line break.
pub fn q(s: &str) -> Cow<'_, str> {
    if s.contains([',', '"', '\n', '\r']) {
        Cow::Owned(format!("\"{}\"", s.replace('"', "\"\"")))
    } else {
        Cow::Borrowed(s)
    }
}

pub fn create(path: &str) -> Result<BufWriter<File>> {
    if let Some(d) = Path::new(path).parent() {
        std::fs::create_dir_all(d)?;
    }
    Ok(BufWriter::new(File::create(path).with_context(|| format!("create {path}"))?))
}

/// The non-empty lines of a table, plain or .gz.
pub fn lines(path: &Path) -> Result<impl Iterator<Item = std::io::Result<String>>> {
    let r = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
    Ok(r.lines().filter(|l| l.as_ref().map_or(true, |l| !l.trim().is_empty())))
}

/// The separator of a table, from its first line.
pub fn sep(head: &str) -> char {
    if head.contains('\t') {
        '\t'
    } else {
        ','
    }
}

/// The fields of a line (a quoted field does not span lines).
pub fn split(line: &str, sep: char) -> Vec<Cow<'_, str>> {
    let mut out = Vec::new();
    let mut rest = line;
    loop {
        if sep == ',' && rest.starts_with('"') {
            let mut s = String::new();
            let mut it = rest[1..].char_indices().peekable();
            let mut end = rest.len();
            while let Some((i, c)) = it.next() {
                if c != '"' {
                    s.push(c);
                } else if it.next_if(|x| x.1 == '"').is_some() {
                    s.push('"');
                } else {
                    end = i + 2;
                    break;
                }
            }
            out.push(Cow::Owned(s));
            match rest[end..].find(sep) {
                Some(p) => rest = &rest[end + p + 1..],
                None => return out,
            }
        } else {
            match rest.find(sep) {
                Some(p) => {
                    out.push(Cow::Borrowed(&rest[..p]));
                    rest = &rest[p + 1..];
                }
                None => {
                    out.push(Cow::Borrowed(rest));
                    return out;
                }
            }
        }
    }
}

/// Tab-separated text to CSV.
pub fn tsv_to_csv(tsv: &str) -> String {
    let mut o = String::with_capacity(tsv.len() + tsv.len() / 20);
    for line in tsv.lines() {
        for (i, f) in line.split('\t').enumerate() {
            if i > 0 {
                o.push(',');
            }
            o.push_str(&q(f));
        }
        o.push('\n');
    }
    o
}
