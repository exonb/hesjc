//! Rows as text: CSV under the program's field rule, JSON arrays; the schema.
use super::types::*;
use super::VIEWS;
use he_rec::table::csv_field;
use std::fmt::Write;

/// One line of CSV; a missing value is an empty field
pub fn csv(row: &[Val], out: &mut String) {
    for (i, v) in row.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = match v {
            Val::Null => Ok(()),
            Val::Int(x) => write!(out, "{x}"),
            Val::Real(x) => write!(out, "{x}"),
            v => {
                let t = v.text().unwrap_or("");
                if t.contains([',', '"', '\n', '\r']) { out.push_str(&csv_field(t)) } else { out.push_str(t) }
                Ok(())
            }
        };
    }
    out.push('\n');
}

pub fn csv_header(names: &[String]) -> String {
    let mut t = String::new();
    csv(&names.iter().map(|n| Val::Str(n)).collect::<Vec<_>>(), &mut t);
    t
}

/// `[v, v, ...]`
pub fn json(row: &[Val], out: &mut String) {
    out.push('[');
    for (i, v) in row.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = match v {
            Val::Null => write!(out, "null"),
            Val::Int(x) => write!(out, "{x}"),
            Val::Real(x) if x.is_finite() => write!(out, "{x}"),
            Val::Real(_) => write!(out, "null"),
            v => {
                json_str(v.text().unwrap_or(""), out);
                Ok(())
            }
        };
    }
    out.push(']');
}

pub fn json_str(t: &str, out: &mut String) {
    out.push('"');
    for c in t.chars() {
        let _ = match c {
            '"' | '\\' => write!(out, "\\{c}"),
            c if (c as u32) < 0x20 => write!(out, "\\u{:04x}", c as u32),
            c => write!(out, "{c}"),
        };
    }
    out.push('"');
}

/// The tables and their columns, and what the two conditions on places mean
pub fn schema() -> String {
    let mut t = String::from(
        "SELECT columns | * | count, sum, min, max, avg  FROM table  WHERE condition AND ...  GROUP BY columns  ORDER BY ... DESC  LIMIT n\n\
         conditions: = != < <= > >=, IN (...), BETWEEN a AND b, LIKE 'a%', IS NULL, and NOT before IN, BETWEEN, LIKE\n\
         region = 'chr1:100-200' (1-based, inclusive) and gene = 'Ttn' (needs --jcdb; a name or an id, any case) keep the rows that overlap; both take IN\n\
         columns are 0-based, half-open; chr1 and 1 are the same chromosome; rows come by sample, then in genome order\n",
    );
    for v in &VIEWS {
        let _ = write!(t, "\n{}: {}\n", v.name, v.doc);
        for c in v.cols {
            let _ = writeln!(t, "  {:<16}{:<6}{}", c.name, match c.kind { Kind::Int => "int", Kind::Real => "real", Kind::Text => "text" }, c.doc);
        }
    }
    t
}
