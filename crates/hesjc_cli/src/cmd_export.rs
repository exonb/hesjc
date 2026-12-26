//! `hesjc export`: what another program would otherwise extract from the BAM files, written from `.sjc` files.
use anyhow::{anyhow, bail, ensure, Context, Result};
use clap::{Args, ValueEnum};
use hesjc_algo::{dexseq, epbam, lc, lsv, rmats, shiba};
use he_hash::AHashMap;
use he_rec::dest::{text, Dest, Files, Head};
use he_rec::table::{Format, Writer};
use hesjc_core::indexer::jcdb::{fasta::Fasta, JcDb};
use hesjc_core::indexer::sjc::{self, flags, strand, Level, LibType, ReadPolicy, Sjc};
use hesjc_core::samlike;
use hesjc_core::jmat::{chrom_table, sjc__regtools, JFilter};
use std::io::IsTerminal;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum What {
    /// <sample>.SJ.out.tab: STAR's junction table
    Tab,
    /// <sample>.junc: regtools `junctions extract` (BED12)
    Junc,
    /// fromGTF.*.txt, JC / JCEC .raw.input.*.txt: the input of `rmats.py --task stat`
    Rmats,
    /// leafcutter_perind_numers.counts.gz: the intron clusters `leafcutter_ds.R` reads
    Leafcutter,
    /// events/EVENT_*.txt, junctions/junctions.bed: the input of Shiba's PSI step
    Shiba,
    /// lsv.csv: local splicing variations, all junctions and retained introns that leave or enter one exon, with their reads
    Lsv,
    /// flattened.gff, counts/<sample>.txt: the input of DEXSeqDataSetFromHTSeq
    Dexseq,
    /// events.csv, counts.csv: EventPointer's events with the reads of their paths
    Eventpointer,
    /// <sample>.bam and its index (.bai): the reads for programs that take nothing but BAM files. With --fasta they have the bases of
    /// the genome, and the alleles of a file scanned with snp_links; names and qualities are made up
    Bam,
    /// <sample>.bw: the base coverage of unique fragments, a merged mate pair once (as `cov` counts it), for genome browsers and
    /// programs that read bigWig; places without reads are left out
    Bigwig,
}

#[derive(Args, Debug)]
pub struct ExportArgs {
    /// the format
    #[arg(value_enum)]
    format: What,
    /// .sjc files; the events are those of all of them together
    #[arg(required = true)]
    sjc: Vec<PathBuf>,
    /// output folder; bam: `-` writes the one sample to the standard output, for a pipe (no index)
    #[arg(short = 'o', long)]
    out: PathBuf,
    /// annotation index: needed by the event formats; tab: marks the annotated junctions
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// genome (with .fai): tab: the splice motif of every junction (without it the motif follows from the strand: GT/AG); bam: the
    /// bases of the reads (without it they have none)
    #[arg(long)]
    fasta: Option<PathBuf>,
    /// fr-unstranded | fr-firststrand | fr-secondstrand (default: from the strand counts of the files)
    #[arg(long)]
    lib_type: Option<String>,
    /// bam: only the reads over chr1, chr1:100-200 (1-based, inclusive); repeat for several
    #[arg(short = 'r', long)]
    region: Vec<String>,
    /// read length of the effective lengths (rmats)
    #[arg(long, default_value_t = 150)]
    read_length: i64,
    /// rmats: the samples of the first / second group, `,` separated (default: all in the first)
    #[arg(long, value_delimiter = ',')]
    b1: Vec<String>,
    #[arg(long, value_delimiter = ',')]
    b2: Vec<String>,
    /// rmats: exons with unannotated splice sites too (`--novelSS`)
    #[arg(long)]
    novel_ss: bool,
    #[arg(long)]
    threads: Option<usize>,
}

/// Sample names -> positions in `names`.
fn columns<'a>(names: &[String], pick: impl Iterator<Item = &'a str>) -> Result<Vec<usize>> {
    pick.map(|n| names.iter().position(|x| x == n).ok_or_else(|| anyhow!("export: no sample {n} (there are {})", names.join(", ")))).collect()
}

/// The library type of the files: `--lib-type`, else the one their strand counts agree on.
fn lib_of(a: &ExportArgs, sjcs: &[&Sjc]) -> Result<LibType> {
    if let Some(l) = &a.lib_type {
        return LibType::parse(l).ok_or_else(|| anyhow!("export: unknown --lib-type {l}"));
    }
    let one = |s: &Sjc| {
        let (x, y) = s.strand();
        strand::lib_of_counts(x, y).unwrap_or(LibType::Unstranded)
    };
    let l = one(sjcs[0]);
    if let Some(s) = sjcs.iter().find(|s| one(s) != l) {
        bail!("export: {} looks {}, {} {}: give --lib-type", sjcs[0].sample, l.name(), s.sample, one(s).name());
    }
    Ok(l)
}

/// The reader of the pipe stopped before the end (`| head`): not an error.
fn closed(e: &anyhow::Error) -> bool {
    e.downcast_ref::<std::io::Error>().is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe)
}

/// `export bam`: a file per sample, one after the other (each takes all threads), or one sample to the standard output.
fn export_bam(a: &ExportArgs) -> Result<()> {
    let samples = hesjc_core::sql::open(&a.sjc, None)?.samples;
    if let Some((i, s)) = samples.iter().enumerate().find(|(i, s)| samples[..*i].iter().any(|x| x.sjc.sample == s.sjc.sample)) {
        bail!("export: two files are the sample {} (the second: {})", s.sjc.sample, a.sjc[i].display());
    }
    let pipe = a.out.as_os_str() == "-";
    if pipe {
        ensure!(samples.len() == 1, "export bam: -o - takes one .sjc file, there are {}", samples.len());
        ensure!(!std::io::stdout().is_terminal(), "export bam: -o - writes binary data: pipe it into a program or a file");
    } else {
        std::fs::create_dir_all(&a.out)?;
    }
    let (area, _) = samlike::area(&samples, &a.region, None)?;
    for (i, s) in samples.iter().enumerate() {
        let s = &s.sjc;
        let reg = (!a.region.is_empty()).then(|| samlike::windows(s, i, &area.chroms));
        let path = a.out.join(format!("{}.bam", s.sample));
        let d = match samlike::bam::write(s, a.fasta.as_deref(), reg.as_ref(), (!pipe).then_some(path.as_path())) {
            Err(e) if pipe && closed(&e) => return Ok(()),
            d => d?,
        };
        // the standard output may be the BAM
        eprintln!("{} reads{} -> {}", d.reads, if s.paired { format!(", {} of them with their mate", d.paired) } else { String::new() }, if pipe { "standard output".into() } else { path.display().to_string() });
        if s.paired && !s.has_pairs() {
            eprintln!("  {} reads are without their mate: the file was scanned without --pairs, only mates that overlap are known", d.alone);
        }
        if !d.indexed && !pipe {
            eprintln!("  no index: a reference is longer than a .bai can hold (512 Mb)");
        }
        if a.fasta.is_some() && s.alleles.is_some() && s.links.is_none() {
            eprintln!("  the bases are those of the genome: the file has allele counts, but not the reads they are on (snp_links)");
        }
    }
    Ok(())
}

/// `export bigwig`: a file per sample, one after the other (each takes all threads).
fn export_bigwig(a: &ExportArgs) -> Result<()> {
    use hesjc_core::feat::cov::{cov_policy, CovFn};
    use hesjc_r3::{bigwig::Value, bigwig_write};
    std::fs::create_dir_all(&a.out)?;
    let (pol, mut done) = (cov_policy(), Vec::<String>::new());
    for f in &a.sjc {
        let s = sjc::open(f)?;
        ensure!(!done.contains(&s.sample), "export: two files are the sample {} (the second: {})", s.sample, f.display());
        let chroms = s.refs.iter().map(|(n, l)| Ok((n.clone(), u32::try_from(*l)?))).collect::<Result<Vec<_>>>()?;
        let ids: Vec<u32> = (0..chroms.len() as u32).collect();
        let values = he_par::map(&ids, |&r| {
            let runs = CovFn::of_sample(&s, r, &pol).runs(0, chroms[r as usize].1 as i64);
            runs.into_iter().map(|(x, y, d)| Value { start: x as u32, end: y as u32, value: d as f32 }).collect::<Vec<_>>()
        });
        bigwig_write::write(&a.out.join(format!("{}.bw", s.sample)), &chroms, &values)?;
        done.push(s.sample.clone());
    }
    println!("{} samples -> {}", done.len(), a.out.display());
    Ok(())
}

pub fn export_cmd(a: &ExportArgs) -> Result<()> {
    he_par::init(a.threads, None);
    ensure!(a.region.is_empty() || a.format == What::Bam, "export: --region is for bam");
    if a.format == What::Bam {
        return export_bam(a);
    }
    ensure!(a.out.as_os_str() != "-", "export: -o - is for bam; the other formats are folders of files");
    if a.format == What::Bigwig {
        return export_bigwig(a);
    }
    let files = he_par::map(&a.sjc, |f| sjc::open(f)).into_iter().collect::<Result<Vec<Sjc>>>()?;
    let sjcs: Vec<&Sjc> = files.iter().collect();
    let names: Vec<String> = files.iter().map(|s| s.sample.clone()).collect();
    if let Some((i, n)) = names.iter().enumerate().find(|(i, n)| names[..*i].contains(n)) {
        bail!("export: two files are the sample {n} (the second: {})", a.sjc[i].display());
    }
    let lib = lib_of(a, &sjcs)?;
    let db = a.jcdb.as_ref().map(|p| JcDb::load(p)).transpose()?.map(|(_, db)| db);
    let need = || db.as_ref().context("export: this format needs the annotation: --jcdb FILE.jcdb");
    let (to, dir) = (Files, a.out.as_path());
    match a.format {
        What::Bam | What::Bigwig => unreachable!("written above"),
        What::Tab => {
            let fa = a.fasta.as_ref().map(|p| Fasta::open(p)).transpose()?;
            export_tab(&to, dir, &sjcs, lib, db.as_ref(), fa.as_ref())?;
        }
        What::Junc => {
            let f = JFilter::regtools(lib, false, 8, 50, 500_000);
            for s in &sjcs {
                write_junc(&to, &dir.join(format!("{}.junc", s.sample)), s, lib, &f)?;
            }
        }
        What::Rmats => {
            let db = need()?;
            let p = rmats::EvParams { lib, read_length: a.read_length, novel_ss: a.novel_ss, ..Default::default() };
            let g2 = columns(&names, a.b2.iter().map(String::as_str))?;
            let g1 = if a.b1.is_empty() { (0..names.len()).filter(|i| !g2.contains(i)).collect() } else { columns(&names, a.b1.iter().map(String::as_str))? };
            let (es, counts) = rmats::prep(db, &sjcs, &p);
            rmats::export(&to, dir, db, &es, &counts, &g1, &g2)?;
        }
        What::Leafcutter => {
            let p = lc::EvParams { lib, ..Default::default() };
            lc::export(&to, dir, &lc::prep(need()?, &sjcs, &p))?;
        }
        What::Shiba => {
            let db = need()?;
            let x = shiba::prep(db, &sjcs, &Default::default());
            shiba::export(&to, dir, db, &x.evs, &x.cnt)?;
        }
        What::Lsv => {
            let db = need()?;
            lsv::export(&to, dir, db, &lsv::prep(db, &sjcs, &lsv::EvParams { lib, ..Default::default() }), &names)?;
        }
        What::Dexseq => {
            let db = need()?;
            let un = dexseq::unpaired(&sjcs);
            if !un.is_empty() {
                eprintln!("note: {} of {} samples were scanned without --pairs: their mates that do not overlap count one by one, so the counts differ slightly from DEXSeq's (add the pairs: `hesjc scan pairs`)", un.len(), sjcs.len());
            }
            let (bins, count) = dexseq::prep(db, &sjcs, &dexseq::EvParams { lib });
            dexseq::export(&to, dir, db, &bins, &count, &names)?;
        }
        What::Eventpointer => {
            let db = need()?;
            ensure!(sjcs.iter().all(|s| s.refs == sjcs[0].refs), "export: the files were aligned to different references");
            let p = epbam::EvParams { read_length: a.read_length, ..Default::default() };
            let x = epbam::prep(db, &sjcs, &p)?;
            epbam::export(&to, dir, db, &x.g, &x.ev, &x.pt, &names)?;
        }
    }
    println!("{} samples ({}) -> {}", names.len(), lib.name(), dir.display());
    Ok(())
}

/// regtools `junctions extract`: BED12, a block of the longest overhang on each side. Returns the number of junctions.
pub fn write_junc(to: &impl Dest, path: &Path, s: &Sjc, lib: LibType, f: &JFilter) -> Result<usize> {
    let v = sjc__regtools(s, &ReadPolicy::regtools(lib, true, false), f, None);
    let cols = ["chrom", "start", "end", "name", "score", "strand", "thick_start", "thick_end", "rgb", "blocks", "sizes", "starts"];
    let mut t = Writer::to_names(to.table(path, text(Format::Tsv, Head::None))?, &cols)?;
    for (i, (c, st, js, je, n, la, ra)) in v.iter().enumerate() {
        let (a, b) = (js - la, je + ra);
        t.row(&((c.as_str(), a, b), (format!("JUNC{:08}", i + 1), n, *st as char), (a, b, "255,0,0"), (2, format!("{la},{ra}"), format!("0,{}", b - a - ra))))?;
    }
    t.into_inner()?;
    Ok(v.len())
}

/// STAR's motif code of an intron: 0 non-canonical; GT/AG, GC/AG, AT/AC on '+' 1, 3, 5, on '-' 2, 4, 6.
fn motif_code(fa: &Fasta, chrom: &str, js: i64, je: i64) -> u8 {
    let (Some(d), Some(a)) = (fa.fetch(chrom, js, js + 2), fa.fetch(chrom, je - 2, je)) else { return 0 };
    match (&d[..], &a[..]) {
        (b"GT", b"AG") => 1,
        (b"CT", b"AC") => 2,
        (b"GC", b"AG") => 3,
        (b"CT", b"GC") => 4,
        (b"AT", b"AC") => 5,
        (b"GT", b"AT") => 6,
        _ => 0,
    }
}

/// The reads of a junction in one sample.
#[derive(Clone, Copy, Default)]
struct Sj {
    uniq: u32,
    multi: u32,
    /// the longest overhang: the shorter of the two blocks at the junction, in one mate
    over: u32,
    /// reads on '+' and on '-' (XS tag, else the library)
    st: [u32; 2],
}

impl Sj {
    fn add(&mut self, o: &Sj) {
        self.uniq += o.uniq;
        self.multi += o.multi;
        self.over = self.over.max(o.over);
        (0..2).for_each(|i| self.st[i] += o.st[i]);
    }
}

/// (chromosome id, first intron base 0-based, end)
type SjKey = (u32, u32, u32);

/// Every junction of the fragments of `s`, sorted (`cid`: reference -> chromosome id).
#[allow(non_snake_case)]
fn sjc__sj(s: &Sjc, lib: LibType, cid: &[u32]) -> Vec<(SjKey, Sj)> {
    let mut pol = ReadPolicy::unique_fragments(lib);
    pol.allow |= flags::MULTI | flags::SECONDARY;
    let parts = pol.par_fold_splice(s, 256, AHashMap::<SjKey, Sj>::new, |m, k, n, req| {
        let many = k.flags & (flags::MULTI | flags::SECONDARY) != 0;
        let st = match (k.xs, req) {
            (1, _) | (0, Some(b'+')) => [n, 0],
            (2, _) | (0, Some(b'-')) => [0, n],
            _ => [0, 0],
        };
        for &(js, je) in k.j.iter() {
            m.entry((cid[k.ref_id as usize], js, je)).or_default().add(&Sj { uniq: if many { 0 } else { n }, multi: if many { n } else { 0 }, over: 0, st });
        }
    });
    let mut all: AHashMap<SjKey, Sj> = AHashMap::new();
    for (k, v) in parts.into_iter().flatten() {
        all.entry(k).or_default().add(&v);
    }
    // the reads are fragments, the overhang is that of a mate
    pol.level = Level::Mate;
    let over = pol.par_fold_splice(s, 256, AHashMap::<SjKey, u32>::new, |m, k, _, _| {
        for (i, &(js, je)) in k.j.iter().enumerate() {
            let (l, r) = k.anchors(i);
            let o = m.entry((cid[k.ref_id as usize], js, je)).or_default();
            *o = (*o).max(l.min(r).max(0) as u32);
        }
    });
    for (k, o) in over.into_iter().flatten() {
        if let Some(x) = all.get_mut(&k) {
            x.over = x.over.max(o);
        }
    }
    let mut rows: Vec<(SjKey, Sj)> = all.into_iter().collect();
    rows.sort_unstable_by_key(|x| x.0);
    rows
}

/// STAR's `SJ.out.tab` of every sample: chromosome, first and last base of the intron (1-based), strand (0 unknown, 1 '+', 2 '-'),
/// motif, annotated, reads of unique and of multi-mapped fragments, the longest overhang. Without the filters STAR puts on
/// unannotated junctions: every junction of the reads is there. The motif and the annotation are looked up once for all samples.
fn export_tab(to: &impl Dest, dir: &Path, sjcs: &[&Sjc], lib: LibType, db: Option<&JcDb>, fa: Option<&Fasta>) -> Result<()> {
    let (chroms, raw, maps) = chrom_table(sjcs);
    let per: Vec<Vec<(SjKey, Sj)>> = sjcs.iter().zip(&maps).map(|(s, m)| sjc__sj(s, lib, m)).collect();
    let mut keys: Vec<SjKey> = per.iter().flatten().map(|x| x.0).collect();
    keys.sort_unstable();
    keys.dedup();
    let cid: Vec<Option<u32>> = chroms.iter().map(|c| db.and_then(|d| d.chrom_id(c))).collect();
    // motif, strand by the annotation (its splice sites too), an annotated junction itself
    let marks: Vec<(Option<u8>, Option<u8>, bool)> = he_par::map(&keys, |&(c, js, je)| {
        let (a, b) = (js as i64, je as i64);
        let an = cid[c as usize].zip(db);
        (fa.map(|f| motif_code(f, &chroms[c as usize], a, b)), an.and_then(|(c, d)| d.annotated_strand(c, a, b)), an.is_some_and(|(c, d)| d.junction_mask(c, a, b) != 0))
    });
    let cols = ["chrom", "start", "end", "strand", "motif", "annotated", "unique", "multi", "overhang"];
    for (s, rows) in sjcs.iter().zip(&per) {
        let mut t = Writer::to_names(to.table(&dir.join(format!("{}.SJ.out.tab", s.sample)), text(Format::Tsv, Head::None))?, &cols)?;
        // both lists are sorted
        let mut at = 0;
        for (k, sj) in rows {
            at += keys[at..].iter().position(|x| x == k).expect("a junction of the union");
            let (motif, side, known) = marks[at];
            let strand = match (motif, side, sj.st) {
                (Some(m), _, _) if m > 0 => 2 - m % 2,
                (_, Some(b'+'), _) => 1,
                (_, Some(b'-'), _) => 2,
                (_, _, [p, q]) if p > q => 1,
                (_, _, [p, q]) if q > p => 2,
                _ => 0u8,
            };
            t.row(&((raw[k.0 as usize].as_str(), k.1 + 1, k.2), (strand, motif.unwrap_or(strand), known as u8), (sj.uniq, sj.multi, sj.over)))?;
        }
        t.into_inner()?;
    }
    Ok(())
}
