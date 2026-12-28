//! The `.sjc` file (`types::VERSION`): the tables of a sample (`types.rs`) written to and read from disk, things appended to a
//! stored file, and its summary. The header is `header.rs`, the block index `index.rs`. Older files are not read here:
//! `hesjc_upgrade` turns them into this version.
use crate::index::{container, entry_of, index_bytes, put_table, MAGIC};
use crate::keys::sort_canon;
use crate::meta::set_scan_pairs;
use crate::pairs::pairs__links;
use crate::tab::read_exact_at;
use crate::types::{flags, outcome, table, Blk, CellSite, Cur, ExKey, Link, Pairs, Rec, Site, Sjc, SjcFile, SpKey, Tab, MAGIC_PREFIX, VERSION};
use anyhow::{anyhow, bail, Result};
use hesjc_util::util::codec;
use std::fs::File;
use std::path::Path;

/// The index entries of a pair section, its bytes after `out`.
fn put_pairs(p: &Pairs, ex: &Tab<ExKey>, out: &mut Vec<u8>) -> Vec<Vec<u8>> {
    let mut e = vec![put_table(table::FPAIR, &p.rest, out, 0), put_table(table::FPAIR_EX, ex, out, 0)];
    let at = out.len() as u64;
    out.extend_from_slice(&p.links.data);
    e.push(entry_of(table::PAIR_LINKS, &p.links.blocks.iter().map(|b| Blk { off: at + b.off, ..*b }).collect::<Vec<_>>()));
    e
}

impl Sjc {
    /// Sort freshly counted tables into canonical order (the file format and every consumer rely on it) and keep them compactly.
    pub fn set_tables(&mut self, mut sp: Vec<(SpKey, u32)>, mut ex: Vec<(ExKey, u32)>, mut fsp: Vec<(SpKey, u32)>, mut fex: Vec<(ExKey, u32)>) {
        // the four tables in parallel; keys are unique, so the parallel unstable sort is deterministic
        he_par::join(|| he_par::join(|| sort_canon(&mut sp), || sort_canon(&mut fsp)), || he_par::join(|| sort_canon(&mut ex), || sort_canon(&mut fex)));
        let ((a, b), (c, d)) = he_par::join(|| he_par::join(|| Tab::from_slice(&sp), || Tab::from_slice(&fsp)), || he_par::join(|| Tab::from_slice(&ex), || Tab::from_slice(&fex)));
        (self.splice, self.fsplice, self.exon, self.fexon) = (a, b, c, d);
    }

    /// Install already canonical tables.
    pub fn set_tabs(&mut self, sp: Tab<SpKey>, ex: Tab<ExKey>, fsp: Tab<SpKey>, fex: Tab<ExKey>) {
        (self.splice, self.exon, self.fsplice, self.fexon) = (sp, ex, fsp, fex);
    }

    /// The pair section from freshly counted patterns (canonical order, as `set_tables`); the file then has it (`has_pairs`).
    pub fn set_pairs(&mut self, mut fpr: Vec<(SpKey, u32)>, mut fpx: Vec<(ExKey, u32)>) {
        he_par::join(|| sort_canon(&mut fpr), || sort_canon(&mut fpx));
        let (a, b) = he_par::join(|| Tab::from_slice(&fpr), || Tab::from_slice(&fpx));
        (self.pairs, self.fpair_ex) = (a.into(), b);
        self.fpair_info = true;
    }

    /// The file has the pair section (`fpair` / `fpair_ex`, `Level::Pair`). A pair-level reader needs it: without it the
    /// unmerged pairs are not there at all, so the caller decides (rescan with pairs, `hesjc scan pairs`, or another level).
    pub fn has_pairs(&self) -> bool {
        self.fpair_info
    }

    /// The pair section holds the molecules of a barcode scan with UMIs (each once: of short reads the union of its reads, of long
    /// reads the read that shows the most of it), not mate pairs.
    pub fn molecules(&self) -> bool {
        self.fpair_info && self.bc.as_ref().is_some_and(|b| b.umi_dedup)
    }

    /// Bytes of the read tables held in memory.
    pub fn table_bytes(&self) -> usize {
        self.splice.heap_bytes() + self.exon.heap_bytes() + self.fsplice.heap_bytes() + self.fexon.heap_bytes() + self.pairs.rest.heap_bytes() + self.pairs.links.data.len() + self.fpair_ex.heap_bytes()
    }

    /// Encoded bytes of the read tables (resident, or the blocks of a table left in its file).
    pub fn table_data_bytes(&self) -> usize {
        self.splice.data_len() + self.exon.data_len() + self.fsplice.data_len() + self.fexon.data_len() + self.pairs.rest.data_len() + self.pairs.links.data.len() + self.fpair_ex.data_len()
    }

    /// Spliced mate-level reads whose read orientation agrees / disagrees with the aligner's XS strand (primary alignments
    /// only). Stored in the header so a viewer knows the library type without a full scan.
    pub fn strand_counts(&self) -> (u64, u64) {
        self.splice.par_fold(
            || (0u64, 0u64),
            |a, k, c| {
                if k.flags & (flags::SECONDARY | flags::SUPPL) == 0 && k.ori != 0 && k.xs != 0 {
                    if k.ori == k.xs {
                        a.0 += c as u64
                    } else {
                        a.1 += c as u64
                    }
                }
            },
            |a, b| (a.0 + b.0, a.1 + b.1),
        )
    }

    /// `strand_counts` from the header when known, else counted now.
    pub fn strand(&self) -> (u64, u64) {
        self.strand_hdr.unwrap_or_else(|| self.strand_counts())
    }

    /// The bytes of the file.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        let multi = self.multi.as_ref().map(|m| crate::multi::encode(m).map(|z| (z, m.len()))).transpose()?;
        Ok(container(&MAGIC, &self.header(), self.table_data_bytes(), |out| {
            let mut e = vec![
                put_table(table::SPLICE, &self.splice, out, 0),
                put_table(table::EXON, &self.exon, out, 0),
                put_table(table::FSPLICE, &self.fsplice, out, 0),
                put_table(table::FEXON, &self.fexon, out, 0),
            ];
            if let Some((_, t)) = &self.alleles {
                e.push(put_table(table::ALLELES, t, out, 0));
            }
            if let Some(t) = &self.links {
                e.push(put_table(table::LINKS, t, out, 0));
            }
            if let Some(t) = &self.cell_alleles {
                e.push(put_table(table::CELL_ALLELES, t, out, 0));
            }
            if self.fpair_info {
                // molecules of a barcode file are not pairs of mates: kept as they are
                let p = if self.bc.is_some() { self.fpair().clone().into() } else { pairs__links(&self.splice, &self.exon, self.fpair()) };
                e.extend(put_pairs(&p, &self.fpair_ex, out));
            }
            if let Some(m) = &self.bc {
                e.push(put_table(table::BARCODES, &m.barcodes.tab, out, 0));
            }
            if let Some((z, n)) = &multi {
                e.push(entry_of(table::MULTI, &[Blk { off: out.len() as u64, len: z.len(), n: *n, ref_id: 0, lo: 0, hi: 0 }]));
                out.extend_from_slice(z);
            }
            e
        }))
    }

    pub fn write(&self, path: &Path) -> Result<()> {
        codec::write_atomic(path, &self.to_bytes()?)
    }

    /// `write`, but never over a file written by a newer program: that one decides about its own files.
    pub fn write_safe(&self, path: &Path) -> Result<()> {
        if let Some(why) = Self::newer_than_us(path) {
            bail!("refusing to overwrite {}", why);
        }
        self.write(path)
    }

    /// The version byte of a `.sjc` (any version), or None (not an `.sjc`).
    pub fn version(path: &Path) -> Option<u8> {
        let mut magic = [0u8; 8];
        File::open(path).and_then(|f| read_exact_at(&f, &mut magic, 0)).ok()?;
        (magic[..7] == MAGIC_PREFIX[..]).then_some(magic[7])
    }

    /// Read a file: header and block index first, then the tables (`lazy`: left in the file, read as they are iterated, so a
    /// sample in flight holds a few MB, not its whole tables; else each table's blocks in one read).
    fn load(path: &Path, lazy: bool) -> Result<Sjc> {
        let x = SjcFile::open(File::open(path)?)?;
        let mut s = Self::decode_header(&x.head, true)?;
        s.meta = x.meta()?;
        (s.splice, s.exon, s.fsplice, s.fexon) = (x.table(table::SPLICE, lazy)?, x.table(table::EXON, lazy)?, x.table(table::FSPLICE, lazy)?, x.table(table::FEXON, lazy)?);
        if x.blocks(table::FPAIR).is_some() {
            (s.pairs, s.fpair_ex, s.fpair_info) = (x.table(table::FPAIR, lazy)?.into(), x.table(table::FPAIR_EX, lazy)?, true);
            s.pairs.links = x.pair_links()?;
        }
        match (&mut s.alleles, x.blocks(table::ALLELES)) {
            (Some(a), _) => a.1 = x.table::<Site>(table::ALLELES, lazy)?,
            (None, Some(_)) => bail!("sjc: allele blocks without their rules"),
            (None, None) => {}
        }
        if let (Some(m), Some(_)) = (&mut s.bc, x.blocks(table::BARCODES)) {
            m.barcodes.tab = x.table(table::BARCODES, lazy)?;
        }
        if x.blocks(table::LINKS).is_some() {
            s.links = Some(x.table::<Link>(table::LINKS, lazy)?);
        }
        if x.blocks(table::CELL_ALLELES).is_some() {
            s.cell_alleles = Some(x.table::<CellSite>(table::CELL_ALLELES, lazy)?);
        }
        if let Some(b) = x.blocks(table::MULTI).and_then(|b| b.first()) {
            s.multi = Some(crate::multi::decode(&x.at(b.off, b.len)?)?);
        }
        Ok(s)
    }

    /// Read a file whole into memory.
    pub fn read(path: &Path) -> Result<Sjc> {
        Self::load(path, false).map_err(|e| anyhow!("{}: {e}", path.display()))
    }

    /// A sample for passes over its tables: they stay in the file (only the header and the block index are read now). The
    /// records are the same as `read`'s, in the same order.
    pub fn open(path: &Path) -> Result<Sjc> {
        Self::load(path, true).map_err(|e| anyhow!("{}: {e}", path.display()))
    }

    /// The header of a file; of its tables only which it has (`fpair_info`, `alleles`, `links`), empty.
    pub fn peek(path: &Path) -> Option<Sjc> {
        let x = SjcFile::open(File::open(path).ok()?).ok()?;
        let mut s = Self::decode_header(&x.head, false).ok()?;
        s.meta = x.meta().ok()?;
        // the tables a file has, without their blocks
        s.fpair_info = x.blocks(table::FPAIR).is_some();
        s.links = x.blocks(table::LINKS).map(|_| Tab::default());
        s.cell_alleles = x.blocks(table::CELL_ALLELES).map(|_| Tab::default());
        s.multi = x.blocks(table::MULTI).map(|_| Vec::new());
        Some(s)
    }

    /// (bam_fp, opts_fp) stored in a file, without reading the tables.
    pub fn peek_fps(path: &Path) -> Option<(u64, u64)> {
        Self::peek(path).map(|s| (s.bam_fp, s.opts_fp))
    }

    /// (agree, disagree) from the header of a file, without reading the tables (library type checks).
    pub fn peek_strand(path: &Path) -> Option<(u64, u64)> {
        Self::peek(path).and_then(|s| s.strand_hdr)
    }

    /// The file has the pair section (`has_pairs`), from its index alone.
    pub fn peek_has_pairs(path: &Path) -> bool {
        Self::peek(path).is_some_and(|s| s.fpair_info)
    }

    /// Why this build must not replace the file at `path`: it was written by a newer format (later version) or a newer build
    /// that asks for a reader newer than this one. `None`: absent, not an sjc, or not newer (replacing it is fine).
    pub fn newer_than_us(path: &Path) -> Option<String> {
        let v = Self::version(path)?;
        if v > VERSION {
            return Some(format!("{}: written by a newer sjc format (v{v})", path.display()));
        }
        if v != VERSION {
            return None;
        }
        let x = SjcFile::open(File::open(path).ok()?).ok()?;
        let mut r = Cur::new(&x.head);
        Self::get_fields(&mut r).ok()?;
        for _ in 0..3 {
            r.varint().ok()?;
        }
        let build = r.varint().ok()?;
        let min_reader = r.varint().ok()?;
        let cur = hesjc_util::build_info::build() as u64;
        // the writer's build is not compared: hesjc and the programs embedding it number their builds apart; a file of this
        // format that this build can read is one it can write
        (cur != 0 && min_reader > cur).then(|| format!("{}: written by build {build}, needs reader {min_reader}, this is build {cur}", path.display()))
    }

    /// Set one value of the metadata of a file (`section.key`, e.g. `qc.rin`; YAML value). `scan` and `reads` are made from
    /// the file and cannot be set.
    pub fn set_meta(path: &Path, key: &str, value: &str) -> Result<()> {
        let (sec, k) = key.split_once('.').ok_or_else(|| anyhow!("meta key: section.key (e.g. qc.rin)"))?;
        if sec == "scan" || sec == "reads" {
            bail!("meta: `{sec}` is made from the file itself");
        }
        let meta = SjcFile::open(File::open(path)?)?.meta()?;
        let mut m = match he_yml::yml::from_str::<he_yml::Value>(&meta) {
            Ok(he_yml::Value::Mapping(m)) => m,
            _ => he_yml::Mapping::new(),
        };
        let v: he_yml::Value = he_yml::yml::from_str(value).unwrap_or_else(|_| he_yml::Value::String(value.to_string()));
        if let Some(sm) = m.get_mut(sec).and_then(|x| x.as_mapping_mut()) {
            sm.insert(he_yml::Value::String(k.into()), v);
        } else {
            let mut sm = he_yml::Mapping::new();
            sm.insert(he_yml::Value::String(k.into()), v);
            m.insert(he_yml::Value::String(sec.into()), he_yml::Value::Mapping(sm));
        }
        Self::append_meta(path, &he_yml::yml::to_string(&he_yml::Value::Mapping(m))?)
    }

    /// Replace the metadata of a file without re-encoding its tables.
    pub fn append_meta(path: &Path, text: &str) -> Result<()> {
        Self::add_to_file(path, "metadata", &[], |_, _| Ok((Vec::new(), text.to_string())))
    }

    /// Add the pair section of `q` (`fpair` / `fpair_ex`, from `bam__pairs` of the file's BAM) to a file without re-encoding its
    /// tables, with the metadata's `scan.pairs` set. A pair section already there is replaced only with `force`.
    pub fn append_pairs(path: &Path, q: &Sjc, force: bool) -> Result<()> {
        Self::add_to_file(path, "pair section", &[table::FPAIR, table::FPAIR_EX, table::PAIR_LINKS], |x, out| {
            if x.blocks(table::FPAIR).is_some() && !force {
                bail!("{} already has a pair section (force to replace it)", path.display());
            }
            // the links are to the mates of this file
            let links = pairs__links(&x.table(table::SPLICE, true)?, &x.table(table::EXON, true)?, q.fpair());
            let e = put_pairs(&links, &q.fpair_ex, out);
            Ok((e, set_scan_pairs(&x.meta()?, true)?))
        })
    }

    /// Add to a stored file: the header and the blocks of every table not in `replaced` are copied as bytes (the tables are not
    /// decoded), `make` writes the new blocks after them and gives their index entries and the metadata; the metadata, the index
    /// and the trailer follow. The file is written whole through `write_atomic`, so an interrupted run leaves the old file and a
    /// replaced section leaves no dead bytes.
    fn add_to_file(path: &Path, what: &str, replaced: &[u8], make: impl FnOnce(&SjcFile, &mut Vec<u8>) -> Result<(Vec<Vec<u8>>, String)>) -> Result<()> {
        if let Some(why) = Self::newer_than_us(path) {
            bail!("refusing to change {}", why);
        }
        let x = SjcFile::open(File::open(path)?).map_err(|e| anyhow!("{}: {e}", path.display()))?;
        let mut out = Vec::with_capacity(x.size as usize + 64 * 1024);
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&(x.head.len() as u32).to_le_bytes());
        out.extend_from_slice(&x.head);
        let mut e = Vec::with_capacity(x.tables.len() + replaced.len());
        for (code, blocks) in x.tables.iter().filter(|t| !replaced.contains(&t.0)) {
            let moved: Vec<Blk> = blocks
                .iter()
                .map(|k| {
                    let off = out.len();
                    out.resize(off + k.len, 0);
                    read_exact_at(&x.f, &mut out[off..], k.off)?;
                    Ok(Blk { off: off as u64, ..*k })
                })
                .collect::<std::io::Result<_>>()?;
            e.push(entry_of(*code, &moved));
        }
        let (new, meta) = make(&x, &mut out)?;
        e.extend(new);
        let mo = out.len() as u64;
        out.extend_from_slice(meta.as_bytes());
        let io = out.len() as u64;
        out.extend_from_slice(&index_bytes(&e, Some((mo, meta.len()))));
        out.extend_from_slice(&io.to_le_bytes());
        out.extend_from_slice(&MAGIC);
        drop(x);
        codec::write_atomic(path, &out).map_err(|err| anyhow!("add {what} to {}: {err}", path.display()))
    }

    /// Human readable summary for `hesjc file info`.
    pub fn summary(&self) -> String {
        let mut s = String::new();
        s.push_str(&format!("sample={} reads={} paired={} refs={}\n", self.sample, if self.long { "long" } else { "short" }, self.paired, self.refs.len()));
        s.push_str(&format!("written by build {}\n", self.build));
        if let Some((p, sites)) = &self.alleles {
            s.push_str(&format!(
                "alleles: reference {} (min_q {}, trim {}, min_alt {}): bases {} mismatches {} ({:.3}%) sites {}\n",
                p.fasta,
                p.min_q,
                p.trim,
                p.min_alt,
                p.bases,
                p.mismatches,
                100.0 * p.mismatches as f64 / p.bases.max(1) as f64,
                sites.len()
            ));
            if let Some(m) = &self.multi {
                s.push_str(&format!("multi-mapped reads: {} in {} sets of places\n", m.iter().map(|x| x.n as u64).sum::<u64>(), m.len()));
            }
            if let Some(l) = &self.links {
                s.push_str(&format!("allele links: {} (pattern x site x base)\n", l.len()));
            }
            if let Some(t) = &self.cell_alleles {
                s.push_str(&format!("alleles by cell: {} (cell x site)\n", t.len()));
            }
        }
        s.push_str(&format!("records={} paired_records={}\n", self.stats.n_records, self.stats.n_paired));
        for i in 0..outcome::N {
            s.push_str(&format!("  {:<36} {}\n", outcome::NAMES[i], self.stats.outcomes[i]));
        }
        let sp = |t: &Tab<SpKey>| marks(t, |k| (k.flags, k.pair, k.qual, side(k.clip, k.lclip, k.tail)));
        let ex = |t: &Tab<ExKey>| marks(t, |k| (k.flags, k.pair, k.qual, side(k.clip, k.lclip, k.tail)));
        let (m, me) = (sp(&self.splice), ex(&self.exon));
        s.push_str(&format!("mate level: splice patterns={} (alignments={})  exon patterns={} (alignments={})\n", self.splice.len(), m[ALL], self.exon.len(), me[ALL]));
        s.push_str(&format!("fragments : splice patterns={} (fragments={})  exon patterns={} (fragments={})\n", self.fsplice.len(), sp(&self.fsplice)[ALL], self.fexon.len(), ex(&self.fexon)[ALL]));
        s.push_str(&format!(
            "{} splice patterns={} (n={})  exon patterns={} (n={}) {}\n",
            if self.molecules() { "molecules :" } else { "pairs     :" },
            self.fpair().len(),
            sp(self.fpair())[ALL],
            self.fpair_ex.len(),
            ex(&self.fpair_ex)[ALL],
            crate::meta::pairs_word(self.fpair_info)
        ));
        let both = |i: usize| m[i] + me[i];
        s.push_str(&format!(
            "paired-end bits ({}): mate unmapped={} mate on another reference={} of {} mate-level alignments\n",
            if self.pair_info { "recorded" } else { "not recorded, rescan" },
            both(PAIR),
            both(PAIR + 1),
            both(ALL)
        ));
        s.push_str(&format!(
            "quality marks ({}): duplicate={} qc-fail={} mapq<30={} mapq<10={} mapq<1={} of {} mate-level alignments\n",
            if self.qual_info { "recorded" } else { "not recorded, rescan" },
            both(QUAL),
            both(QUAL + 1),
            both(QUAL + 2),
            both(QUAL + 3),
            both(QUAL + 4),
            both(ALL)
        ));
        s.push_str(&if self.clip_info {
            format!(
                "clip sides: clipped before={} after={} poly(A) after={} poly(T) before={} of {} mate-level alignments\n",
                both(SIDE),
                both(SIDE + 1),
                both(SIDE + 2),
                both(SIDE + 3),
                both(ALL)
            )
        } else {
            "clip sides: not recorded, rescan\n".to_string()
        });
        s.push_str(&format!("spliced alignments by flag: indel={} multi={} nonproper={} merged={} secondary={} suppl={} clipped={}\n", m[0], m[1], m[2], m[3], m[4], m[5], m[6]));
        if !self.meta.is_empty() {
            s.push_str("metadata:\n");
            s.push_str(&self.meta);
        }
        s
    }
}

/// Slots of `marks`: the reads with each flag bit, pair bit and quality bit, and all reads
const PAIR: usize = 8;
const QUAL: usize = 10;
const ALL: usize = 15;
const SIDE: usize = 16;

/// clipped before, clipped after, `tail` bits (slots `SIDE..`); none of a merged fragment's
fn side(clip: u16, lclip: u16, tail: u8) -> u8 {
    if clip == crate::types::MERGED_CLIP {
        return 0;
    }
    (lclip > 0) as u8 | ((clip > lclip) as u8) << 1 | tail << 2
}

fn marks<K: Rec>(t: &Tab<K>, of: impl Fn(&K) -> (u8, u8, u8, u8) + Sync + Send) -> [u64; 20] {
    t.par_fold(
        || [0u64; 20],
        |a, k, c| {
            let (f, p, q, sd) = of(k);
            let bits = f as u32 | ((p & 3) as u32) << PAIR | ((q & 31) as u32) << QUAL | 1 << ALL | ((sd & 15) as u32) << SIDE;
            a.iter_mut().enumerate().for_each(|(i, n)| *n += (bits >> i & 1) as u64 * c as u64);
        },
        |mut a, b| {
            a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
            a
        },
    )
}

#[cfg(test)]
impl Sjc {
    /// The file of these bytes, read back (tests)
    pub(crate) fn via_file(b: &[u8]) -> Sjc {
        static N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let p = std::env::temp_dir().join(format!("hesjc_via_{}_{}.sjc", std::process::id(), N.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
        std::fs::write(&p, b).unwrap();
        let s = Sjc::read(&p).unwrap();
        std::fs::remove_file(&p).ok();
        s
    }
}
