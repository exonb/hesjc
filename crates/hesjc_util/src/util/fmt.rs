//! Number formatting that reproduces the text conventions of rMATS output
//! (C `%.12g`, Python `str(float)` / `round(x, 3)`).

/// Python-style chromosome normalisation used by rMATS: prefix "chr" when missing.
pub fn norm_chrom(name: &str) -> String {
    if name.starts_with("chr") {
        name.to_string()
    } else {
        format!("chr{}", name)
    }
}

pub use he_rec::fmt::{fmt_g, num, nums};

/// C printf `%.12g`.
pub fn fmt_g12(v: f64) -> String {
    fmt_g(v, 12)
}

fn split_exp(s: &str) -> (String, i32) {
    let mut it = s.split('e');
    let m = it.next().unwrap_or("0").to_string();
    let e = it.next().unwrap_or("0").parse::<i32>().unwrap_or(0);
    (m, e)
}

/// Python 3 `repr(float)` / `str(float)`.
pub fn py_float(v: f64) -> String {
    if v.is_nan() {
        return "nan".to_string();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf".to_string() } else { "-inf".to_string() };
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0.0".to_string() } else { "0.0".to_string() };
    }
    let neg = v < 0.0;
    // shortest round-trip digits in scientific form: d.ddde[-]x
    let e_str = format!("{:e}", v.abs());
    let (mant, exp) = split_exp(&e_str);
    let digits: String = mant.chars().filter(|c| *c != '.').collect();
    let n = digits.len() as i32;
    let body = if (-4..16).contains(&exp) {
        if exp >= 0 {
            if n <= exp + 1 {
                // integer valued: pad zeros then ".0"
                let mut s = digits.clone();
                for _ in 0..(exp + 1 - n) {
                    s.push('0');
                }
                s.push_str(".0");
                s
            } else {
                let (a, b) = digits.split_at((exp + 1) as usize);
                format!("{}.{}", a, b)
            }
        } else {
            let mut s = String::from("0.");
            for _ in 0..(-exp - 1) {
                s.push('0');
            }
            s.push_str(&digits);
            s
        }
    } else {
        let sign = if exp < 0 { '-' } else { '+' };
        let m = if n > 1 { format!("{}.{}", &digits[..1], &digits[1..]) } else { digits.clone() };
        format!("{}e{}{:02}", m, sign, exp.abs())
    };
    if neg {
        format!("-{}", body)
    } else {
        body
    }
}

/// Python `round(x, 3)` (correctly rounded decimal, ties on the exact binary value).
pub fn round3(x: f64) -> f64 {
    format!("{:.3}", x).parse::<f64>().unwrap_or(x)
}

pub fn join_nums<T: ToString>(v: &[T], sep: &str) -> String {
    let mut s = String::new();
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push_str(sep);
        }
        s.push_str(&x.to_string());
    }
    s
}

