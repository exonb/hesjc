//! Two BAM files of the same reads (two aligners, two versions of one) compared mate by mate at given positions: what A did with
//! every mate that B shows with the base looked for. Both files are streamed in parallel (`stream_work`), sorted or not, without
//! an index; A is read a second time for the mates it has not at the site, wherever they went (unmapped included).
//!
//! A mate of B counts when it is primary, has NH 1 (or no NH), base quality >= 20 and the base looked for. In A it is: `same` (that
//! base, NH 1), `multi` (that base, NH > 1), `other_base`, `clipped` (the position in a soft clip), `gap` (in a deletion or an
//! intron), or `absent` (no primary record of the mate over the position).
use crate::record::{Aux, Record};
use crate::types::Site;
use crate::{header, stream_work, StreamOpts, Work};
use anyhow::Result;
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::Path;
use std::sync::{Arc, Mutex};

/// what a mate shows at a site: its base (A C G T N), b'S' in a soft clip, b'-' in a deletion or an intron
struct Hit {
    site: u32,
    key: u64,
    base: u8,
    qual: u8,
    primary: bool,
    nh: u8,
    flag: u16,
    cigar: String,
    pos: i32,
    name: String,
}

/// a record of A of a traced mate: key, reference, 1-based position, flag, cigar, NH, tags ml / uT / tl (an aligner's own reasons)
type Found = (u64, String, i32, u16, String, i64, String, String, String);

/// name and mate (READ1 / READ2) of a record
pub(crate) fn mate_key(name: &[u8], flag: u16) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &c in name {
        h = (h ^ c as u64).wrapping_mul(0x100_0000_01b3);
    }
    h ^ (((flag & 0xC0) as u64) << 56)
}

fn cigar_str(r: &Record) -> String {
    r.cigar().map(|(op, n)| format!("{n}{}", b"MIDNSHP=X"[op as usize] as char)).collect()
}

fn base_char(b4: u8) -> u8 {
    match b4 {
        1 => b'A',
        2 => b'C',
        4 => b'G',
        8 => b'T',
        _ => b'N',
    }
}

fn tag_str(r: &Record, t: [u8; 2]) -> String {
    match r.aux(t) {
        Some(Aux::Str(s)) => String::from_utf8_lossy(s).into_owned(),
        Some(Aux::Char(c)) => (c as char).to_string(),
        Some(Aux::Int(i)) => i.to_string(),
        _ => String::new(),
    }
}

/// The sites one record spans (its blocks, deletions and introns, and the reference span its soft clips would take).
/// `v`: (position, site) of the record's reference, sorted.
fn hits(r: Record, v: &[(u32, u32)], out: &mut Vec<Hit>) {
    let cig: Vec<(u8, u32)> = r.cigar().collect();
    let p0 = r.pos() as i64;
    let lead = if cig.first().is_some_and(|c| c.0 == 4) { cig[0].1 as i64 } else { 0 };
    let tail = if cig.len() > 1 && cig[cig.len() - 1].0 == 4 { cig[cig.len() - 1].1 as i64 } else { 0 };
    let end = p0 + r.ref_len();
    let (lo, hi) = ((p0 - lead).max(0) as u32, (end + tail).max(0) as u32);
    let (a, b) = (v.partition_point(|x| x.0 < lo), v.partition_point(|x| x.0 < hi));
    if a == b {
        return;
    }
    let (primary, nh) = (r.flag() & 0x900 == 0, r.aux_int(*b"NH").unwrap_or(1).clamp(0, 255) as u8);
    let (cs, key) = (cigar_str(&r), mate_key(r.name(), r.flag()));
    for &(p, site) in &v[a..b] {
        let p = p as i64;
        let (base, qual) = if p < p0 || p >= end { (b'S', 0) } else { base_at(&r, &cig, p0, p) };
        out.push(Hit { site, key, base, qual, primary, nh, flag: r.flag(), cigar: cs.clone(), pos: r.pos(), name: String::from_utf8_lossy(r.name()).into_owned() });
    }
}

/// (base, quality) of the record at reference position p inside its span
fn base_at(r: &Record, cig: &[(u8, u32)], p0: i64, p: i64) -> (u8, u8) {
    let (mut g, mut k) = (p0, 0i64);
    for &(op, n) in cig {
        let n = n as i64;
        match op {
            0 | 7 | 8 => {
                if p < g + n {
                    let i = (k + p - g) as usize;
                    return (base_char(r.base4(i)), r.qual()[i]);
                }
                g += n;
                k += n;
            }
            2 | 3 => {
                if p < g + n {
                    return (b'-', 0);
                }
                g += n;
            }
            1 | 4 => k += n,
            _ => {}
        }
    }
    (b'-', 0)
}

struct Collect {
    by_ref: Vec<Vec<(u32, u32)>>,
    all: Mutex<Vec<Hit>>,
}

impl Work for Collect {
    type Run = Vec<Hit>;
    type Out = Vec<Hit>;
    fn begin(&self) -> Vec<Hit> {
        Vec::new()
    }
    fn record(&self, run: &mut Vec<Hit>, r: Record<'_>) {
        if r.ref_id() >= 0 && r.flag() & 0x4 == 0 {
            if let Some(v) = self.by_ref.get(r.ref_id() as usize) {
                hits(r, v, run)
            }
        }
    }
    fn finish(&self, run: Vec<Hit>) -> Vec<Hit> {
        run
    }
    fn commit(&self, out: Vec<Hit>, _seq: u64) {
        self.all.lock().unwrap().extend(out);
    }
    fn fail(&self, e: anyhow::Error) {
        eprintln!("bamcmp: {e:#}");
    }
}

struct Trace {
    want: HashSet<u64>,
    refs: Vec<String>,
    all: Mutex<Vec<Found>>,
}

impl Work for Trace {
    type Run = Vec<Found>;
    type Out = Vec<Found>;
    fn begin(&self) -> Vec<Found> {
        Vec::new()
    }
    fn record(&self, run: &mut Vec<Found>, r: Record<'_>) {
        let k = mate_key(r.name(), r.flag());
        if self.want.contains(&k) {
            let c = if r.ref_id() >= 0 { self.refs[r.ref_id() as usize].clone() } else { "*".into() };
            run.push((k, c, r.pos() + 1, r.flag(), cigar_str(&r), r.aux_int(*b"NH").unwrap_or(-1), tag_str(&r, *b"ml"), tag_str(&r, *b"uT"), tag_str(&r, *b"tl")));
        }
    }
    fn finish(&self, run: Vec<Found>) -> Vec<Found> {
        run
    }
    fn commit(&self, out: Vec<Found>, _seq: u64) {
        self.all.lock().unwrap().extend(out);
    }
    fn fail(&self, e: anyhow::Error) {
        eprintln!("bamcmp: {e:#}");
    }
}

pub(crate) fn run<W: Work>(bam: &Path, w: Arc<W>) -> Result<()> {
    let g = he_par::global().group();
    stream_work(bam, &StreamOpts { batch_bytes: 8 << 20 }, &g, w)?;
    g.wait();
    Ok(())
}

/// The mates of a BAM over the sites; also its reference names.
fn collect(bam: &Path, sites: &[Site]) -> Result<(Vec<Hit>, Vec<String>)> {
    let refs: Vec<String> = header(bam)?.refs.into_iter().map(|r| r.0).collect();
    let id: HashMap<&str, usize> = refs.iter().enumerate().map(|(i, n)| (n.trim_start_matches("chr"), i)).collect();
    let mut by_ref = vec![Vec::new(); refs.len()];
    for (i, s) in sites.iter().enumerate() {
        if let Some(&r) = id.get(s.chrom.trim_start_matches("chr")) {
            by_ref[r].push((s.pos, i as u32));
        }
    }
    by_ref.iter_mut().for_each(|v| v.sort_unstable());
    let w = Arc::new(Collect { by_ref, all: Mutex::new(Vec::new()) });
    run(bam, w.clone())?;
    let v = std::mem::take(&mut *w.all.lock().unwrap());
    Ok((v, refs))
}

/// Compare A with B at the sites: `out.summary.csv` (class, status, mates; class `all` over every site) and `out.absent.csv` (each
/// mate of B that A has not over its site, with A's primary record of it, or its first one, or none).
pub fn bamcmp(sites: &[Site], a: &Path, b: &Path, out: &Path) -> Result<()> {
    let t0 = std::time::Instant::now();
    let (ha, refs_a) = collect(a, sites)?;
    let (hb, _) = collect(b, sites)?;
    eprintln!("[bamcmp] {} sites, mates over them: A {}, B {}, {:.1}s", sites.len(), ha.len(), hb.len(), t0.elapsed().as_secs_f64());

    let am: HashMap<(u32, u64), &Hit> = ha.iter().filter(|h| h.primary).map(|h| ((h.site, h.key), h)).collect();
    let mut tally: HashMap<(&str, &str), u64> = HashMap::new();
    let mut absent: HashMap<u64, &Hit> = HashMap::new();
    for h in hb.iter().filter(|h| h.primary && h.nh == 1 && h.qual >= 20 && h.base == sites[h.site as usize].alt) {
        let s = match am.get(&(h.site, h.key)) {
            None => {
                absent.insert(h.key, h);
                "absent"
            }
            Some(x) if x.base == b'S' => "clipped",
            Some(x) if x.base == b'-' => "gap",
            Some(x) if x.base != h.base => "other_base",
            Some(x) if x.nh != 1 => "multi",
            Some(_) => "same",
        };
        *tally.entry((sites[h.site as usize].class.as_str(), s)).or_default() += 1;
        *tally.entry(("all", s)).or_default() += 1;
    }
    let path = |ext: &str| format!("{}.{ext}", out.display());
    let mut f = std::io::BufWriter::new(std::fs::File::create(path("summary.csv"))?);
    writeln!(f, "class,status,mates")?;
    let mut rows: Vec<_> = tally.into_iter().collect();
    rows.sort();
    for ((c, s), n) in rows {
        writeln!(f, "{c},{s},{n}")?;
    }
    f.flush()?;

    let w = Arc::new(Trace { want: absent.keys().copied().collect(), refs: refs_a, all: Mutex::new(Vec::new()) });
    run(a, w.clone())?;
    let found = std::mem::take(&mut *w.all.lock().unwrap());
    let mut by: HashMap<u64, Vec<&Found>> = HashMap::new();
    for x in &found {
        by.entry(x.0).or_default().push(x);
    }
    let mut f = std::io::BufWriter::new(std::fs::File::create(path("absent.csv"))?);
    writeln!(f, "chrom,pos,alt,class,name,flag_b,b_pos,b_cigar,a_records,a_chrom,a_pos,a_flag,a_cigar,a_nh,a_ml,a_uT,a_tl")?;
    let mut keys: Vec<_> = absent.iter().map(|(k, h)| (h.site, h.key, *k)).collect();
    keys.sort_unstable();
    for (_, _, k) in keys {
        let (h, v) = (absent[&k], by.get(&k).cloned().unwrap_or_default());
        let s = &sites[h.site as usize];
        let pick = v.iter().find(|x| x.3 & 0x900 == 0).or(v.first());
        write!(f, "{},{},{},{},{},{},{},{},{}", s.chrom, s.pos + 1, s.alt as char, s.class, h.name, h.flag, h.pos + 1, h.cigar, v.len())?;
        match pick {
            Some(x) => writeln!(f, ",{},{},{},{},{},{},{},{}", x.1, x.2, x.3, x.4, x.5, x.6, x.7, x.8)?,
            None => writeln!(f, ",,,,,,,,")?,
        }
    }
    f.flush()?;
    eprintln!("[bamcmp] {} absent mates traced, {:.1}s", absent.len(), t0.elapsed().as_secs_f64());
    Ok(())
}

/// Keys of the primary mapped mates of a BAM, sorted.
struct Keys {
    all: Mutex<Vec<u64>>,
}

impl Work for Keys {
    type Run = Vec<u64>;
    type Out = Vec<u64>;
    fn begin(&self) -> Vec<u64> {
        Vec::new()
    }
    fn record(&self, run: &mut Vec<u64>, r: Record<'_>) {
        if r.flag() & 0x904 == 0 {
            run.push(mate_key(r.name(), r.flag()));
        }
    }
    fn finish(&self, run: Vec<u64>) -> Vec<u64> {
        run
    }
    fn commit(&self, out: Vec<u64>, _seq: u64) {
        self.all.lock().unwrap().extend(out);
    }
    fn fail(&self, e: anyhow::Error) {
        eprintln!("matediff: {e:#}");
    }
}

fn keys(bam: &Path) -> Result<Vec<u64>> {
    let w = Arc::new(Keys { all: Mutex::new(Vec::new()) });
    run(bam, w.clone())?;
    let mut v = std::mem::take(&mut *w.all.lock().unwrap());
    v.sort_unstable();
    Ok(v)
}

/// class of a primary mapped mate the other file lacks: (rescued, tier, mismatches, shape, multi, mate in other)
type Class = (bool, String, &'static str, &'static str, bool, bool);

/// The primary mapped mates of one file the other has not: their classes counted, every 1000th (by key) kept as a row.
struct Only {
    other: Arc<Vec<u64>>,
    refs: Vec<String>,
    tally: Mutex<HashMap<Class, u64>>,
    rows: Mutex<Vec<String>>,
}

impl Only {
    fn class(&self, r: &Record, mate_in: bool) -> Class {
        let nm = r.aux_int(*b"nM").or(r.aux_int(*b"NM")).unwrap_or(-1);
        let nm = match nm {
            ..0 => "?",
            0 => "0",
            1..=2 => "1-2",
            3..=5 => "3-5",
            6..=10 => "6-10",
            _ => ">10",
        };
        let ops: Vec<u8> = r.cigar().map(|c| c.0).collect();
        let shape = match (ops.iter().any(|&o| o == 1 || o == 2), ops.contains(&4), ops.contains(&3)) {
            (true, _, _) => "indel",
            (false, true, _) => "clip",
            (false, false, true) => "spliced",
            _ => "plain",
        };
        // the tier the aligner gives the mate (the last part of its ml label), when it has one
        let ml = tag_str(r, *b"ml");
        let tier = ml.rsplit('.').next().unwrap_or("").to_string();
        (r.aux(*b"rs").is_some(), tier, nm, shape, r.aux_int(*b"NH").unwrap_or(1) > 1, mate_in)
    }
}

impl Work for Only {
    type Run = (HashMap<Class, u64>, Vec<String>);
    type Out = (HashMap<Class, u64>, Vec<String>);
    fn begin(&self) -> Self::Run {
        Default::default()
    }
    fn record(&self, run: &mut Self::Run, r: Record<'_>) {
        if r.flag() & 0x904 != 0 {
            return;
        }
        let k = mate_key(r.name(), r.flag());
        if self.other.binary_search(&k).is_ok() {
            return;
        }
        let mate_in = r.flag() & 0x1 != 0 && self.other.binary_search(&mate_key(r.name(), r.flag() ^ 0xC0)).is_ok();
        let c = self.class(&r, mate_in);
        if k % 1000 == 0 {
            let chrom = self.refs.get(r.ref_id() as usize).map_or("*", |s| s.as_str());
            run.1.push(format!(
                "{},{},{},{},{},{},{},{},{},{},{},{}",
                String::from_utf8_lossy(r.name()),
                r.flag(),
                chrom,
                r.pos() + 1,
                cigar_str(&r),
                r.aux_int(*b"NH").unwrap_or(-1),
                r.aux_int(*b"nM").unwrap_or(-1),
                c.0 as u8,
                c.1,
                mate_in as u8,
                tag_str(&r, *b"ml"),
                tag_str(&r, *b"ty")
            ));
        }
        *run.0.entry(c).or_default() += 1;
    }
    fn finish(&self, run: Self::Run) -> Self::Out {
        run
    }
    fn commit(&self, out: Self::Out, _seq: u64) {
        let mut t = self.tally.lock().unwrap();
        for (k, n) in out.0 {
            *t.entry(k).or_default() += n;
        }
        self.rows.lock().unwrap().extend(out.1);
    }
    fn fail(&self, e: anyhow::Error) {
        eprintln!("matediff: {e:#}");
    }
}

/// The primary mapped mates only one of two BAM files of the same reads has: `out.summary.csv` (side, rescued (rs tag), tier (the
/// last part of the ml label), mismatches (nM), shape (indel / clip / spliced / plain), multi (NH > 1), whether the other file
/// maps the mate's mate; mates) and `out.sample.csv` (every 1000th such mate by name hash).
pub fn matediff(a: &Path, b: &Path, out: &Path) -> Result<()> {
    let t0 = std::time::Instant::now();
    let (ka, kb) = (Arc::new(keys(a)?), Arc::new(keys(b)?));
    eprintln!("[matediff] primary mapped mates: A {}, B {}, {:.1}s", ka.len(), kb.len(), t0.elapsed().as_secs_f64());
    let path = |ext: &str| format!("{}.{ext}", out.display());
    let mut fs = std::io::BufWriter::new(std::fs::File::create(path("summary.csv"))?);
    writeln!(fs, "side,rescued,tier,mismatches,shape,multi,mate_in_other,mates")?;
    let mut fr = std::io::BufWriter::new(std::fs::File::create(path("sample.csv"))?);
    writeln!(fr, "side,name,flag,chrom,pos,cigar,nh,nm,rescued,tier,mate_in_other,ml,ty")?;
    for (side, bam, other) in [("a_only", a, &kb), ("b_only", b, &ka)] {
        let refs: Vec<String> = header(bam)?.refs.into_iter().map(|r| r.0).collect();
        let w = Arc::new(Only { other: other.clone(), refs, tally: Mutex::new(HashMap::new()), rows: Mutex::new(Vec::new()) });
        run(bam, w.clone())?;
        let mut t: Vec<_> = std::mem::take(&mut *w.tally.lock().unwrap()).into_iter().collect();
        t.sort();
        let total: u64 = t.iter().map(|x| x.1).sum();
        for (c, n) in t {
            writeln!(fs, "{side},{},{},{},{},{},{},{n}", c.0 as u8, c.1, c.2, c.3, c.4 as u8, c.5 as u8)?;
        }
        let mut rows = std::mem::take(&mut *w.rows.lock().unwrap());
        rows.sort();
        for r in rows {
            writeln!(fr, "{side},{r}")?;
        }
        eprintln!("[matediff] {side}: {total} mates, {:.1}s", t0.elapsed().as_secs_f64());
    }
    fs.flush()?;
    fr.flush()?;
    Ok(())
}
