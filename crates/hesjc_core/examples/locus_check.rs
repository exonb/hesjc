//! Build the loci and pattern tables of a set of `.sjc` files and report their size and time; with `--keys`, read
//! the two-sided (SE) counts of the events listed there.
//!
//! cargo run --profile quick -p hesjc_core --example locus_check -- [--lib unstranded|firststrand|secondstrand] [--anchor 8]
//!     [--jcdb x.jcdb] [--fasta genome.fa] [--filter short|long|none] [--keys keys.txt --out se.tsv] a.sjc b.sjc ...
//! keys.txt: one sjc_key per line, `chrom:strand:js-je,js-je|js-je` (inclusion junctions | the skip), as event.csv writes them.
use anyhow::{bail, Result};
use hesjc_core::indexer::sjc::{LibType, Sjc};
use hesjc_core::indexer::jcdb::JcDb;
use hesjc_core::locus::{sjcs__loci, two_sided, JunctionFilter, LocusParams};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

fn main() -> Result<()> {
    let mut lib = LibType::Unstranded;
    let mut anchor = 8;
    let (mut keys, mut out, mut jcdb): (Option<PathBuf>, Option<PathBuf>, Option<PathBuf>) = (None, None, None);
    let mut fasta: Option<PathBuf> = None;
    let mut admit = JunctionFilter::short_reads();
    let mut files: Vec<PathBuf> = Vec::new();
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        match a.as_str() {
            "--lib" => {
                lib = match it.next().as_deref() {
                    Some("unstranded") => LibType::Unstranded,
                    Some("firststrand") => LibType::FirstStrand,
                    Some("secondstrand") => LibType::SecondStrand,
                    x => bail!("--lib: {x:?}"),
                }
            }
            "--anchor" => anchor = it.next().unwrap_or_default().parse()?,
            "--keys" => keys = it.next().map(PathBuf::from),
            "--jcdb" => jcdb = it.next().map(PathBuf::from),
            "--fasta" => fasta = it.next().map(PathBuf::from),
            "--filter" => {
                admit = match it.next().as_deref() {
                    Some("short") => JunctionFilter::short_reads(),
                    Some("long") => JunctionFilter::long_reads(),
                    Some("none") => JunctionFilter::none(),
                    x => bail!("--filter: {x:?}"),
                }
            }
            "--out" => out = it.next().map(PathBuf::from),
            _ => files.push(PathBuf::from(a)),
        }
    }
    let t = Instant::now();
    let sjcs: Vec<Sjc> = files.iter().map(|f| hesjc_core::indexer::sjc::open(f)).collect::<Result<_>>()?;
    let refs: Vec<&Sjc> = sjcs.iter().collect();
    eprintln!("opened {} samples ({:.1}s)", refs.len(), t.elapsed().as_secs_f64());
    let t = Instant::now();
    let db: Option<JcDb> = jcdb.map(|p| JcDb::load(&p).map(|x| x.1)).transpose()?;
    let mut lp = LocusParams::new(lib, anchor);
    lp.admit = admit;
    let fa = fasta.map(|p| hesjc_core::indexer::jcdb::fasta::Fasta::open(&p)).transpose()?;
    let ls = sjcs__loci(&refs, &lp, db.as_ref(), fa.as_ref());
    let ad = &ls.admitted;
    eprintln!("admission on {}: junctions {}, kept {} ({} annotated), non-canonical new {}, dropped {:?}", ad.level, ad.junctions, ad.kept, ad.annotated, ad.noncanonical, ad.dropped);
    let nj: usize = ls.loci.iter().map(|l| l.juncs.len()).sum();
    let np: usize = ls.loci.iter().map(|l| l.patterns.len()).sum();
    let mut size: Vec<usize> = ls.loci.iter().map(|l| l.juncs.len()).collect();
    size.sort_unstable();
    let q = |f: f64| size[((size.len() - 1) as f64 * f) as usize];
    let merged: f64 = ls.loci.iter().flat_map(|l| &l.patterns).filter(|p| p.merged).map(|p| p.counts.iter().map(|&c| c as f64).sum::<f64>()).sum();
    let all: f64 = ls.loci.iter().flat_map(|l| &l.patterns).map(|p| p.counts.iter().map(|&c| c as f64).sum::<f64>()).sum();
    eprintln!(
        "loci {}, junctions {}, patterns {} ({:.1}s); junctions per locus median {} q90 {} q99 {} max {}; observations from merged pairs {:.1}%",
        ls.loci.len(), nj, np, t.elapsed().as_secs_f64(), q(0.5), q(0.9), q(0.99), size[size.len() - 1], 100.0 * merged / all.max(1.0)
    );
    let (Some(keys), Some(out)) = (keys, out) else { return Ok(()) };
    // junction -> locus, per (chrom, strand)
    let mut at: he_hash::AHashMap<(String, u8, i64, i64), usize> = he_hash::AHashMap::new();
    for (li, l) in ls.loci.iter().enumerate() {
        for &(a, b) in &l.juncs {
            at.insert((ls.chroms[l.chrom as usize].clone(), l.strand, a, b), li);
        }
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(w, "sjc_key\tfound\tinc\texc\tboth")?;
    let parse = |s: &str| -> Vec<(i64, i64)> {
        s.split(',').filter_map(|x| x.split_once('-')).filter_map(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?))).collect()
    };
    let mut shifts = [0usize; 2];
    for line in std::fs::read_to_string(keys)?.lines() {
        let k = line.trim();
        let mut f = k.splitn(3, ':');
        let (Some(chrom), Some(strand), Some(rest)) = (f.next(), f.next(), f.next()) else { continue };
        let Some((inc, exc)) = rest.split_once('|') else { continue };
        let (inc, exc) = (parse(inc), parse(exc));
        if inc.len() != 2 || exc.len() != 1 {
            continue;
        }
        let st = strand.as_bytes()[0];
        // the loci hold an intron 0-based half-open; the key's start is taken as written, else one less (1-based)
        let found = [0i64, 1].iter().find_map(|&sh| {
            let skip = (exc[0].0 - sh, exc[0].1);
            [st, b'.', b'?'].iter().find_map(|&s| at.get(&(chrom.to_string(), s, skip.0, skip.1)).copied()).map(|li| (li, sh))
        });
        if let Some((_, sh)) = found {
            shifts[sh as usize] += 1;
        }
        let row = found.and_then(|(li, sh)| two_sided(&ls.loci[li], inc[0].1, inc[1].0 - sh));
        match row {
            Some(b) => {
                let j = |v: &[f64]| v.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(",");
                writeln!(w, "{k}\t1\t{}\t{}\t{}", j(&b.inc), j(&b.exc), j(&b.both))?;
            }
            None => writeln!(w, "{k}\t0\t\t\t")?,
        }
    }
    eprintln!("keys found as written: {}, one less at the start: {}", shifts[0], shifts[1]);
    Ok(())
}
