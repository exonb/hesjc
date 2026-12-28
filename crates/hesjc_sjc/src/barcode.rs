//! Cell / spot barcodes: strings as codes, their table, the lookup of a string, and the ids of a scan.
//!
//! A sample can have ten million barcodes (spatial bins of 2 um), so no barcode is a string of its own, in memory or in the file.
//! `BcForm` holds the characters seen at each position; a barcode is its mixed-radix number over them (`BcCode`). A position with
//! one character (a prefix, a `-1` suffix, a separator) costs nothing, bases cost 2 bits, digits of a grid coordinate log2(10); the
//! end of a shorter string counts as the character 0, so codes sort as their strings do. Ids are ranks (1-based), the codes are a
//! `Tab` like any other table of the file: sorted, delta coded, decoded block by block, left in the file when it is opened lazily.
use crate::col::{get_col, put_col, put_varint};
use crate::types::{BcCode, BcForm, BcIds, BcList, BcLookup, Barcodes, Cur, Rec, TabBuilder, BC_WORDS};
use anyhow::{bail, ensure, Context, Result};
use he_hash::{Interner, StrCol};
use std::path::Path;
use std::sync::{Arc, RwLock};

/// first code words stay below this, so that they fit the signed positions of a block index
const WORD_MAX: u64 = 1 << 62;
/// no such character at this position (`BcLookup::rank`)
const ABSENT: u8 = u8::MAX;

impl Rec for BcCode {
    const BLOCK: usize = 4096;
    fn ref_id(&self) -> u32 {
        0
    }
    fn span(&self) -> (i64, i64) {
        (self.0[0] as i64, self.0[0] as i64 + 1)
    }
    /// words in use, the first word (first value, steps), the other words, the reads
    fn put_block(v: &[(BcCode, u32)], b: &mut Vec<u8>) {
        let nw = (1..BC_WORDS).rev().find(|&w| v.iter().any(|x| x.0 .0[w] != 0)).map_or(1, |w| w + 1);
        b.push(nw as u8);
        put_varint(b, v.first().map_or(0, |x| x.0 .0[0]));
        put_col(b, &v.windows(2).map(|x| x[1].0 .0[0] - x[0].0 .0[0]).collect::<Vec<_>>());
        for w in 1..nw {
            put_col(b, &v.iter().map(|x| x.0 .0[w]).collect::<Vec<_>>());
        }
        put_col(b, &v.iter().map(|x| x.1 as u64).collect::<Vec<_>>());
    }
    fn get_block(b: &[u8], n: usize, _ref_id: u32, out: &mut Vec<(BcCode, u32)>) -> Result<()> {
        let mut r = Cur::new(b);
        let nw = r.u8()? as usize;
        ensure!((1..=BC_WORDS).contains(&nw), "sjc: bad barcode block");
        let mut cols = [const { Vec::new() }; BC_WORDS];
        let mut x = r.varint()?;
        cols[0].reserve(n);
        cols[0].push(x);
        for d in get_col(&mut r, n.saturating_sub(1))? {
            x = x.wrapping_add(d);
            cols[0].push(x);
        }
        for c in cols.iter_mut().take(nw).skip(1) {
            *c = get_col(&mut r, n)?;
        }
        let reads = get_col(&mut r, n)?;
        ensure!(r.done(), "sjc: bad barcode block");
        out.extend((0..n).map(|i| (BcCode(std::array::from_fn(|w| cols[w].get(i).copied().unwrap_or(0))), reads[i] as u32)));
        Ok(())
    }
}

impl BcForm {
    fn new(alphabets: Vec<Vec<u8>>) -> Result<BcForm> {
        let (mut words, mut size) = (vec![0], 1u64);
        for (p, a) in alphabets.iter().enumerate() {
            ensure!(!a.is_empty() && a.len() < ABSENT as usize, "barcodes: {} characters at position {}", a.len(), p + 1);
            size = match size.checked_mul(a.len() as u64) {
                Some(s) if s <= WORD_MAX => s,
                _ => {
                    words.push(p);
                    a.len() as u64
                }
            };
        }
        ensure!(words.len() <= BC_WORDS, "barcodes: too long and too varied ({} positions)", alphabets.len());
        words.push(alphabets.len());
        Ok(BcForm { alphabets, words })
    }

    /// The form of these strings.
    fn of(v: &StrCol) -> Result<BcForm> {
        let mut seen: Vec<[bool; 256]> = vec![[false; 256]; v.iter().map(|s| s.len()).max().unwrap_or(0)];
        for s in v.iter() {
            s.bytes().zip(&mut seen).for_each(|(c, p)| p[c as usize] = true);
            // the end of a shorter string; the positions after it are never told apart from it
            seen[s.len()..].iter_mut().for_each(|p| p[0] = true);
        }
        BcForm::new(seen.iter().map(|p| (0..=255u8).filter(|&c| p[c as usize]).collect()).collect())
    }

    pub(crate) fn put(&self, b: &mut Vec<u8>) {
        put_varint(b, self.alphabets.len() as u64);
        for a in &self.alphabets {
            b.push(a.len() as u8);
            b.extend_from_slice(a);
        }
    }
    pub(crate) fn get(r: &mut Cur) -> Result<BcForm> {
        let n = r.varint()?;
        let alphabets = (0..n).map(|_| (0..r.u8()?).map(|_| r.u8()).collect()).collect::<Result<_>>()?;
        BcForm::new(alphabets)
    }

    /// The string of a code, into `out` (cleared first).
    pub fn decode(&self, c: &BcCode, out: &mut String) {
        let mut b = std::mem::take(out).into_bytes();
        b.clear();
        b.resize(self.alphabets.len(), 0);
        for (w, r) in self.words.windows(2).enumerate() {
            let mut x = c.0[w];
            for p in (r[0]..r[1]).rev() {
                let a = &self.alphabets[p];
                b[p] = a[(x % a.len() as u64) as usize];
                x /= a.len() as u64;
            }
        }
        if let Some(e) = b.iter().position(|&c| c == 0) {
            b.truncate(e);
        }
        *out = String::from_utf8(b).unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned());
    }
}

/// `rank[position][character]` of a form
fn ranks(f: &BcForm) -> Vec<[u8; 256]> {
    f.alphabets
        .iter()
        .map(|a| {
            let mut t = [ABSENT; 256];
            a.iter().enumerate().for_each(|(i, &c)| t[c as usize] = i as u8);
            t
        })
        .collect()
}

/// The code of a string, None when the form cannot write it.
fn encode(f: &BcForm, rank: &[[u8; 256]], s: &[u8]) -> Option<BcCode> {
    if s.len() > rank.len() {
        return None;
    }
    let mut c = BcCode::default();
    for (w, r) in f.words.windows(2).enumerate() {
        for p in r[0]..r[1] {
            let i = rank[p][s.get(p).copied().unwrap_or(0) as usize];
            if i == ABSENT {
                return None;
            }
            c.0[w] = c.0[w] * f.alphabets[p].len() as u64 + i as u64;
        }
    }
    Some(c)
}

impl Barcodes {
    /// The table of sorted, distinct strings (barcode `i` is `v[i - 1]`), no reads counted yet.
    pub fn new(v: &StrCol) -> Result<Barcodes> {
        if let Some(i) = (1..v.len()).find(|&i| v[i - 1] >= v[i]) {
            bail!("barcodes: not sorted and distinct at {}", &v[i]);
        }
        let form = BcForm::of(v)?;
        let rank = ranks(&form);
        let mut b = TabBuilder::new();
        for s in v.iter() {
            b.push(&encode(&form, &rank, s.as_bytes()).with_context(|| format!("barcode {s:?}"))?, 0);
        }
        Ok(Barcodes { form, tab: b.finish() })
    }
    /// The same barcodes with their reads (`reads[i]` of barcode `i`; `reads[0]`, the reads without one, is not kept).
    pub fn with_reads(&self, reads: &[u64]) -> Barcodes {
        let mut b = TabBuilder::new();
        self.tab.iter().zip(&reads[1..]).for_each(|((c, _), &n)| b.push(&c, n.min(u32::MAX as u64) as u32));
        Barcodes { form: self.form.clone(), tab: b.finish() }
    }
    pub fn len(&self) -> usize {
        self.tab.len()
    }
    pub fn is_empty(&self) -> bool {
        self.tab.is_empty()
    }
    /// The reads of every barcode, by id (index 0: 0).
    pub fn reads(&self) -> Vec<u64> {
        std::iter::once(0).chain(self.tab.iter().map(|x| x.1 as u64)).collect()
    }
    /// Barcode `id` (1-based); decodes one block. Many of them: `strings`.
    pub fn get(&self, id: u32) -> String {
        let (i, mut v, mut s) = (id as usize - 1, Vec::new(), String::new());
        self.tab.decode_block(i / BcCode::BLOCK, &mut v);
        self.form.decode(&v[i % BcCode::BLOCK].0, &mut s);
        s
    }
    /// Every string, in id order (`[id - 1]`).
    pub fn strings(&self) -> StrCol {
        let mut v = StrCol::with_capacity(self.len(), self.len() * self.form.alphabets.len());
        let mut s = String::new();
        for (c, _) in self.tab.iter() {
            self.form.decode(&c, &mut s);
            v.push(&s);
        }
        v
    }
    pub fn lookup(&self) -> BcLookup {
        let nw = self.form.words.len() - 1;
        let mut keys = Vec::with_capacity(self.len() * nw);
        self.tab.iter().for_each(|(c, _)| keys.extend_from_slice(&c.0[..nw]));
        let n = self.len();
        let top = if n == 0 { 0 } else { keys[(n - 1) * nw] };
        // about one directory entry a barcode: the codes of bases or of a full grid are spread evenly
        let bits = u64::BITS - top.leading_zeros();
        let shift = bits.saturating_sub(n.max(1).ilog2() + 1);
        let mut dir = vec![0u32; (top >> shift) as usize + 2];
        (0..n).for_each(|i| dir[(keys[i * nw] >> shift) as usize + 1] += 1);
        (1..dir.len()).for_each(|i| dir[i] += dir[i - 1]);
        BcLookup { rank: ranks(&self.form), form: self.form.clone(), nw, keys, shift, dir }
    }
}

impl PartialEq for Barcodes {
    fn eq(&self, o: &Barcodes) -> bool {
        self.form == o.form && self.len() == o.len() && self.tab.iter().eq(o.tab.iter())
    }
}

impl BcLookup {
    /// The id of a barcode (1-based), 0 when it is not in the table.
    pub fn id(&self, s: &[u8]) -> u32 {
        let Some(c) = encode(&self.form, &self.rank, s) else { return 0 };
        let d = (c.0[0] >> self.shift) as usize;
        if d + 1 >= self.dir.len() {
            return 0;
        }
        let (mut a, mut b) = (self.dir[d] as usize, self.dir[d + 1] as usize);
        let want = &c.0[..self.nw];
        while a < b {
            let m = (a + b) / 2;
            match self.keys[m * self.nw..(m + 1) * self.nw].cmp(want) {
                std::cmp::Ordering::Equal => return m as u32 + 1,
                std::cmp::Ordering::Less => a = m + 1,
                std::cmp::Ordering::Greater => b = m,
            }
        }
        0
    }
}

impl std::fmt::Debug for BcList {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "BcList({} barcodes, {:016x})", self.barcodes.len(), self.fp)
    }
}

impl BcList {
    /// The barcodes a scan keeps: the first column of a text file, plain or gzip (`barcodes.tsv` of STARsolo / Cell Ranger).
    pub fn read(path: &Path) -> Result<BcList> {
        let mut b = std::fs::read(path).with_context(|| format!("read {}", path.display()))?;
        if b.starts_with(&[0x1f, 0x8b]) {
            b = he_zip::gunzip(&b)?;
        }
        let txt = String::from_utf8(b).with_context(|| format!("{}: not a text file", path.display()))?;
        let mut v: Vec<&str> = txt.lines().map(|l| l.split(['\t', ',']).next().unwrap_or("").trim().trim_matches('"')).filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("barcode")).collect();
        v.sort_unstable();
        v.dedup();
        ensure!(!v.is_empty(), "{}: no barcodes", path.display());
        let barcodes = Barcodes::new(&v.iter().copied().collect()).with_context(|| path.display().to_string())?;
        let fp = v.iter().fold(hesjc_util::util::cache::Fp::new("barcodes"), |f, s| f.str(s)).0;
        Ok(BcList { lookup: barcodes.lookup(), barcodes, fp })
    }
}

impl BcIds {
    pub fn new(list: Option<Arc<BcList>>) -> BcIds {
        list.map_or_else(|| BcIds::Open(RwLock::new(Interner::new())), BcIds::List)
    }
    /// The ids are final (a list): nothing is renumbered at the end.
    pub fn is_final(&self) -> bool {
        matches!(self, BcIds::List(_))
    }
    /// The id of a read's barcode, 0 = not on the list. `cache`: the calling worker's own; open ids missing from it are looked up
    /// under the shared lock, and only a new barcode takes the lock exclusively.
    pub fn id(&self, s: &[u8], cache: &mut he_hash::AHashMap<Vec<u8>, u32>) -> u32 {
        match self {
            BcIds::List(l) => l.lookup.id(s),
            BcIds::Open(m) => match cache.get(s) {
                Some(&i) => i,
                None => {
                    let s8 = String::from_utf8_lossy(s);
                    let known = m.read().unwrap().id(&s8);
                    let i = known.unwrap_or_else(|| m.write().unwrap().intern(&s8)) + 1;
                    if cache.len() >= 1 << 18 {
                        cache.clear();
                    }
                    cache.insert(s.to_vec(), i);
                    i
                }
            },
        }
    }
    /// The barcodes at the end of a scan, and of open ids the final one of each (`[provisional]`): the rank of its string, so
    /// that a file does not depend on thread timing.
    pub fn finish(&self) -> Result<(Barcodes, Option<Vec<u32>>)> {
        match self {
            BcIds::List(l) => Ok((l.barcodes.clone(), None)),
            BcIds::Open(m) => {
                let col = std::mem::take(&mut *m.write().unwrap()).into_col();
                let mut ord: Vec<u32> = (0..col.len() as u32).collect();
                ord.sort_unstable_by(|&a, &b| col[a as usize].cmp(&col[b as usize]));
                let mut remap = vec![0u32; col.len() + 1];
                ord.iter().enumerate().for_each(|(r, &i)| remap[i as usize + 1] = r as u32 + 1);
                let sorted: StrCol = ord.iter().map(|&i| &col[i as usize]).collect();
                Ok((Barcodes::new(&sorted)?, Some(remap)))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(v: Vec<String>, words: usize) -> Barcodes {
        let c: StrCol = v.iter().map(|s| s.as_str()).collect();
        let b = Barcodes::new(&c).unwrap();
        assert_eq!(b.form.words.len() - 1, words);
        assert_eq!(b.strings(), c);
        let l = b.lookup();
        for (i, s) in v.iter().enumerate() {
            assert_eq!(l.id(s.as_bytes()), i as u32 + 1);
        }
        assert_eq!(b.get(v.len() as u32), v[v.len() - 1]);
        assert_eq!((l.id(b""), l.id(b"~"), l.id(format!("{}A", v[0]).as_bytes())), (0, 0, 0));
        b
    }

    #[test]
    fn codes_of_cells_and_grids() {
        let mut x = 7u64;
        let mut seq = |n: usize| -> String {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 60) as usize & 3] as char
                })
                .collect()
        };
        let sorted = |mut v: Vec<String>| {
            v.sort();
            v.dedup();
            v
        };
        check(sorted((0..9000).map(|_| seq(16) + "-1").collect()), 1);
        // three segments of combinatorial indexing: more than one word
        check(sorted((0..5000).map(|_| format!("{}_{}_{}", seq(14), seq(14), seq(14))).collect()), 2);
        // strings of different lengths sort by their codes too
        check(vec!["AC".into(), "ACG".into(), "ACGT".into(), "C".into()], 1);
        let grid = check((0..120).flat_map(|r| (0..100).map(move |c| format!("s_002um_{r:05}_{c:05}-1"))).collect(), 1);
        // a full grid is one run of codes per row: far below a byte a barcode
        assert!(grid.tab.data_len() * 4 < grid.len(), "{} bytes", grid.tab.data_len());
        assert!(Barcodes::new(&["B", "A"].into_iter().collect()).is_err());
        assert_eq!(Barcodes::new(&StrCol::new()).unwrap().lookup().id(b"A"), 0);
    }
}
