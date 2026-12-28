use super::*;
use crate::indexer::jcdb;
use crate::indexer::sjc::{flags, ExKey, Sjc, SpKey, MERGED_CLIP};
use crate::query;
use std::collections::BTreeMap;
use std::path::PathBuf;

/// Two chromosomes of random reads: spliced and not, single and merged mates, some multi-mapped, over more than one block
fn sample(seed: u64) -> Sjc {
    let mut x = seed;
    let mut rnd = |n: u64| {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (x >> 33) % n
    };
    let mut t: [BTreeMap<(u32, u32, u32, u8, u8), u32>; 4] = Default::default();
    for _ in 0..30_000 {
        let which = rnd(4) as usize;
        let fl = [0, 0, flags::CLIPPED, flags::MULTI, if which < 2 { flags::MERGED } else { 0 }][rnd(5) as usize];
        // introns between a few sites, reads anywhere
        let at = if which % 2 == 0 { 1000 * (1 + rnd(30)) } else { 900 + rnd(40_000) } as u32;
        *t[which].entry((rnd(2) as u32, at, 1 + rnd(60) as u32, rnd(3) as u8, fl)).or_default() += 1 + rnd(3) as u32;
    }
    let sp = |m: &BTreeMap<_, u32>, clip| -> Vec<(SpKey, u32)> {
        m.iter()
            .map(|(&(ref_id, at, l, xs, flags), &c)| {
                let j = if l % 3 == 0 { vec![(at, at + 500), (at + 560, at + 1000)] } else { vec![(at, at + 1000 * (1 + l % 2))] };
                (SpKey { ref_id, ori: 0, xs, flags, pair: 0, qual: 0, clip, lclip: 0, tail: 0, l, r: 61 - l, j, bc: 0, ind: None }, c)
            })
            .collect()
    };
    let ex = |m: &BTreeMap<_, u32>, clip| -> Vec<(ExKey, u32)> { m.iter().map(|(&(ref_id, start0, l, ori, flags), &c)| (ExKey { ref_id, ori, flags, pair: 0, qual: 0, clip, lclip: 0, tail: 0, start0, alen: 40 + l, bc: 0, net: 0 }, c)).collect() };
    let mut s = Sjc { refs: vec![("chr1".into(), 100_000), ("2".into(), 100_000)], ..Default::default() };
    s.set_tables(sp(&t[0], 0), ex(&t[1], 0), sp(&t[2], MERGED_CLIP), ex(&t[3], MERGED_CLIP));
    s
}

fn all(set: &Set, q: &str, max: Option<usize>) -> (Vec<String>, Report) {
    let mut out = String::new();
    let rep = run(set, &parse(q).unwrap(), max, &mut |r| Ok(text::csv(r, &mut out))).unwrap();
    (out.lines().map(String::from).collect(), rep)
}

fn rows(set: &Set, q: &str) -> Vec<String> {
    all(set, q, None).0
}

#[test]
fn rows_groups_and_agreement_with_query() {
    let dir = std::env::temp_dir().join(format!("hesjc_sql_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let files: Vec<PathBuf> = ["b", "a"].iter().map(|n| dir.join(format!("{n}.sjc"))).collect();
    files.iter().zip([7, 8]).for_each(|(f, s)| sample(s).write(f).unwrap());
    let gtf = dir.join("t.gtf");
    let exon = |s: u32, e: u32, g: &str, t: &str| format!("chr2\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"{g}\"; gene_name \"N{g}\"; transcript_id \"{t}\"; transcript_biotype \"protein_coding\";\n");
    std::fs::write(&gtf, exon(5001, 5500, "G1", "T1") + &exon(7001, 7200, "G1", "T1") + &exon(7001, 7300, "G1", "T2") + &exon(6001, 6100, "G2", "T3")).unwrap();
    let j = dir.join("t.jcdb");
    jcdb::gtf__jcdb(&gtf, None).unwrap().save(&j, jcdb::fingerprint(&gtf, None)).unwrap();
    let set = open(&files, Some(&j)).unwrap();

    // the numbers of `hesjc query`, chromosome names with and without chr
    let places = ["1:3,500-9000", "chr2:5001-7300", "chr2:20001-20001"];
    let loci: Vec<query::Locus> = places.iter().map(|p| query::parse(p).unwrap()).collect();
    let want = query::query(&files, &loci).unwrap();
    for (l, p) in places.iter().enumerate() {
        let got = rows(&set, &format!("SELECT sample, sum(bases) FROM depth WHERE region = '{p}' GROUP BY sample"));
        assert_eq!(got, ["b", "a"].iter().zip(&want).map(|(n, w)| format!("{n},{}", w.hits[l].bases)).collect::<Vec<_>>(), "{p}");
        for (n, w) in ["b", "a"].iter().zip(&want) {
            // `query` takes the introns with an end in the place or at its edge
            let (s, e) = (loci[l].s, loci[l].e);
            let c = &loci[l].chrom;
            let near = format!("{c}:{}-{}", s, e + 1);
            let ends: Vec<String> = rows(&set, &format!("SELECT start, end, reads FROM junctions WHERE sample = '{n}' AND region = '{near}'"))
                .into_iter()
                .filter(|r| r.split(',').take(2).any(|x| (s..=e).contains(&x.parse().unwrap())))
                .collect();
            assert_eq!(ends, w.junc.iter().filter(|j| j.0 .0 == l as u32).map(|(j, c)| format!("{},{},{c}", j.1, j.2)).collect::<Vec<_>>(), "{p} {n}");
        }
    }
    assert_eq!(rows(&set, "SELECT * FROM depth WHERE gene = 'ng1'"), rows(&set, "SELECT * FROM depth WHERE region IN ('2:5001-6000', 'chr2:5500-7300')"));

    // the marks of `reads` reproduce the read rule of `junctions`
    let unique = "multi = 0 AND secondary = 0 AND supplementary = 0";
    assert_eq!(rows(&set, &format!("SELECT sample, chrom, sum(reads) FROM reads WHERE junctions = 1 AND introns LIKE '%' AND {unique} AND introns IN ('3000-4000', '3000-5000') GROUP BY sample, chrom")), rows(&set, "SELECT sample, chrom, sum(reads) FROM junctions WHERE start = 3000 AND end BETWEEN 4000 AND 5000 GROUP BY sample, chrom"));

    // a condition pushed down to the blocks gives the rows of one that is not
    let runs = rows(&set, "SELECT * FROM depth");
    let field = |r: &str, k: usize| r.split(',').nth(k).unwrap().parse::<i64>().unwrap();
    for (cond, keep) in [("start >= 20000", Box::new(|r: &str| field(r, 2) >= 20000) as Box<dyn Fn(&str) -> bool>), ("start <= 9000", Box::new(|r| field(r, 2) <= 9000)), ("end > 30000.5 AND end < 31000", Box::new(|r| (30001..31000).contains(&field(r, 3)))), ("chrom != '2' AND depth = 3", Box::new(|r| r.contains("chr1") && field(r, 4) == 3))] {
        assert_eq!(rows(&set, &format!("SELECT * FROM depth WHERE {cond}")), runs.iter().filter(|r| keep(r)).cloned().collect::<Vec<_>>(), "{cond}");
    }

    // order, limits, and what the caller's maximum leaves out
    let mut deep = runs.clone();
    deep.sort_by_key(|r| std::cmp::Reverse(field(r, 4)));
    assert_eq!(rows(&set, "SELECT * FROM depth ORDER BY depth DESC LIMIT 50"), deep[..50]);
    let (some, rep) = all(&set, "SELECT * FROM depth", Some(5000));
    assert!(some == runs[..5000] && rep.truncated && rep.rows == 5000);
    let (some, rep) = all(&set, "SELECT * FROM depth LIMIT 5000", Some(5000));
    assert!(some == runs[..5000] && !rep.truncated);
    assert_eq!(rows(&set, "SELECT count(*) AS n, min(chrom), avg(depth) FROM depth WHERE sample = 'x'"), ["0,,"]);
    assert_eq!(rows(&set, "SELECT chrom FROM junctions GROUP BY chrom ORDER BY chrom DESC"), ["chr1", "2"]);

    // the annotation: a gene is itself, a region takes what overlaps
    assert_eq!(rows(&set, "SELECT gene, transcript_id, start, end, main FROM transcripts WHERE gene = 'G1'"), ["NG1,T1,5000,7200,1", "NG1,T2,7000,7300,0"]);
    assert_eq!(rows(&set, "SELECT gene_id, start, transcripts FROM exons WHERE region = '2:5500-7000' ORDER BY start"), ["G1,5000,1", "G2,6000,1"]);
    assert!(run(&set, &parse("SELECT * FROM genes WHERE gene = 'zz'").unwrap(), None, &mut |_| Ok(())).unwrap_err().to_string().contains("no gene zz"));
    assert!(run(&set, &parse("SELECT * FROM alleles").unwrap(), None, &mut |_| Ok(())).is_err());
    assert_eq!(rows(&set, "SELECT sample, library, alleles FROM samples"), ["b,,0", "a,,0"]);
    drop(set);
    std::fs::remove_dir_all(&dir).unwrap();
}
