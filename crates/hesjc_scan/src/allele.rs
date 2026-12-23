//! Allele counts of a sample: an optional part of the scan (`snp_fasta`), stored in the `.sjc` after the four pattern tables.
//! Every aligned base of a usable read is compared with the reference; the table keeps, for every
//! position where at least `min_alt` bases differ from the reference, the counts of A, C, G and T there (the reference base
//! included), so the allele share and the depth come from the same bases.
//!
//! Bases counted: mapped, primary, not QC-fail / duplicate, NH = 1; aligned blocks (M = X) only, base quality >= `min_q`, `trim`
//! bases at both ends of every block left out (alignment ends and splice sites carry most misplaced bases), N in the read or the
//! reference left out. A fragment counts once: where the mates of a proper pair overlap, only the mate that starts later counts.
//!
//! The scan workers count the bases of each batch into pages of `PAGE` positions; one thread adds the pages in file order and
//! closes a page once the batches still to come all start after it (the BAM is sorted by coordinate), so the counts of a site
//! are complete before it is tested.
use crate::types::{AlLocal, BatchCounts, Genome, Merger, Page, SnpOpts, PAGE};
use anyhow::{bail, Result};
use he_hash::{AHashMap, AHashSet};
use hesjc_jcdb::fasta::Fasta;
use hesjc_sjc::alleles::ref_fp;
use hesjc_sjc::{AlleleSpec, LKey, Link, Site, Tab};
use hesjc_bam::record::{flag, Aux, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X};
use hesjc_bam::Record;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, Weak};



impl SnpOpts {
    pub fn new(fasta: std::path::PathBuf) -> SnpOpts {
        SnpOpts { fasta, min_q: 20, trim: 3, min_alt: 2, links: false }
    }
    /// a stored allele table with these rules can stand for a scan with these options
    pub fn same_rules(&self, a: &AlleleSpec) -> bool {
        (a.min_q, a.trim, a.min_alt) == (self.min_q, self.trim, self.min_alt) && ref_fp(&self.fasta).is_ok_and(|f| f == a.ref_fp)
    }
}


/// The references of the scans running now (`Genome::shared`): one copy each, let go with its last scan.
type Held = Vec<(SnpOpts, Vec<(String, u32)>, Weak<Genome>)>;
static HELD: Mutex<Held> = Mutex::new(Vec::new());

impl Genome {
    /// The reference of a scan (`load`), shared with the scans running at the same time on the same fasta, rules and references:
    /// samples scanned side by side hold one copy.
    pub fn shared(o: &SnpOpts, refs: &[(String, u32)]) -> Result<Arc<Genome>> {
        let mut h = HELD.lock().unwrap_or_else(|e| e.into_inner());
        h.retain(|x| x.2.strong_count() > 0);
        if let Some(g) = h.iter().find(|x| &x.0 == o && x.1 == refs).and_then(|x| x.2.upgrade()) {
            return Ok(g);
        }
        let g = Arc::new(Genome::load(o, refs)?);
        h.push((o.clone(), refs.to_vec(), Arc::downgrade(&g)));
        Ok(g)
    }

    /// Bytes of the reference of `refs` in memory (one per base).
    pub fn bytes(refs: &[(String, u32)]) -> u64 {
        refs.iter().map(|r| r.1 as u64).sum()
    }

    pub fn load(o: &SnpOpts, refs: &[(String, u32)]) -> Result<Genome> {
        let fa = Fasta::open(&o.fasta)?;
        let seqs: Vec<Vec<u8>> = he_par::global()
            .map(refs, |(name, len)| -> Result<Vec<u8>> {
                let Some(s) = fa.fetch(name, 0, *len as i64) else { return Ok(Vec::new()) };
                if s.len() != *len as usize {
                    bail!("reference {name}: {} bases in {}, {len} in the BAM", s.len(), o.fasta.display());
                }
                Ok(s.into_iter().map(code_ref).collect())
            })
            .into_iter()
            .collect::<Result<_>>()?;
        if seqs.iter().all(|s| s.is_empty()) {
            bail!("{}: none of the BAM's references is in the fasta", o.fasta.display());
        }
        let spec = AlleleSpec {
            fasta: o.fasta.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
            ref_fp: ref_fp(&o.fasta)?,
            min_q: o.min_q,
            trim: o.trim,
            min_alt: o.min_alt,
            ..Default::default()
        };
        Ok(Genome { seqs, spec, links: o.links })
    }
}

#[inline]
fn code_ref(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// 4-bit BAM base -> 0..3, 4 = other
const READ_CODE: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

fn new_page() -> Page {
    vec![[0u32; 4]; PAGE].into_boxed_slice().try_into().expect("page size")
}



impl AlLocal {
    pub fn new(g: Arc<Genome>) -> AlLocal {
        AlLocal { g, pages: AHashMap::default(), pv: Vec::new(), first: None, bases: 0, mismatches: 0, links: Vec::new(), lkeys: Vec::new(), obs: Vec::new() }
    }

    /// the scan keeps allele links
    pub fn linking(&self) -> bool {
        self.g.links
    }

    /// Link the bases of one alignment that are not the reference to its pattern `key` (`link.rs`; the caller leaves out
    /// alignments with an insertion or deletion). Blocks are the runs of M = X, `trim` bases left out at both ends of each.
    pub fn link(&mut self, rec: &Record, cig: &[(u8, u32)], ref_id: u32, key: impl FnOnce() -> LKey) {
        let seq = match self.g.seqs.get(ref_id as usize) {
            Some(s) if !s.is_empty() => s,
            _ => return,
        };
        let q = rec.qual();
        // a secondary alignment may come without its sequence
        if q.is_empty() {
            return;
        }
        let (min_q, trim) = (self.g.spec.min_q, self.g.spec.trim as u32);
        self.obs.clear();
        let (mut rp, mut qp) = (rec.pos().max(0) as u32, 0usize);
        let mut i = 0;
        while i < cig.len() {
            let (op, l) = cig[i];
            match op {
                CIGAR_M | CIGAR_EQ | CIGAR_X => {
                    // one run of aligned bases
                    let mut len = l;
                    let mut j = i + 1;
                    while j < cig.len() && matches!(cig[j].0, CIGAR_M | CIGAR_EQ | CIGAR_X) {
                        len += cig[j].1;
                        j += 1;
                    }
                    if len > 2 * trim {
                        for k in trim..len - trim {
                            let x = rp + k;
                            if x as usize >= seq.len() {
                                break;
                            }
                            let r = seq[x as usize];
                            if r > 3 {
                                continue;
                            }
                            let y = qp + k as usize;
                            if q[y] < min_q || q[y] == 0xff {
                                continue;
                            }
                            let a = READ_CODE[rec.base4(y) as usize];
                            if a <= 3 && a != r {
                                self.obs.push((x, a));
                            }
                        }
                    }
                    rp += len;
                    qp += len as usize;
                    i = j;
                    continue;
                }
                CIGAR_I | CIGAR_S => qp += l as usize,
                CIGAR_D | CIGAR_N => rp += l,
                _ => {}
            }
            i += 1;
        }
        if self.obs.is_empty() {
            return;
        }
        let k = self.lkeys.len() as u32;
        self.lkeys.push(key());
        for &(x, b) in &self.obs {
            self.links.push((ref_id, x, b, k));
        }
    }

    /// Count the bases of one record (`cig`: its CIGAR).
    pub fn add(&mut self, rec: &Record, cig: &[(u8, u32)]) {
        let fl = rec.flag();
        if fl & (flag::UNMAPPED | flag::SECONDARY | flag::SUPPLEMENTARY | flag::QCFAIL | flag::DUP) != 0 || rec.ref_id() < 0 {
            return;
        }
        if !matches!(rec.aux(*b"NH"), Some(Aux::Int(1))) {
            return;
        }
        let rid = rec.ref_id() as u32;
        let seq = match self.g.seqs.get(rid as usize) {
            Some(s) if !s.is_empty() => s,
            _ => return,
        };
        let pos = rec.pos().max(0) as u32;
        if self.first.is_none() {
            self.first = Some((rid, pos));
        }
        // the earlier mate of an overlapping proper pair stops where its mate starts (a fragment counts once)
        let mut stop = u32::MAX;
        if fl & flag::PAIRED != 0 && fl & flag::PROPER_PAIR != 0 && fl & flag::MATE_UNMAPPED == 0 && rec.mate_ref_id() == rec.ref_id() {
            let mp = rec.mate_pos().max(0) as u32;
            if pos < mp || (pos == mp && fl & flag::READ1 != 0) {
                stop = mp;
            }
        }
        let q = rec.qual();
        let (min_q, trim) = (self.g.spec.min_q, self.g.spec.trim as u32);
        let (mut rp, mut qp) = (pos, 0usize);
        let mut cur: (u64, usize) = (u64::MAX, 0);
        for &(op, l) in cig {
            match op {
                CIGAR_M | CIGAR_EQ | CIGAR_X => {
                    if l > 2 * trim {
                        for k in trim..l - trim {
                            let x = rp + k;
                            if x >= stop || x as usize >= seq.len() {
                                break;
                            }
                            let y = qp + k as usize;
                            if q[y] < min_q || q[y] == 0xff {
                                continue;
                            }
                            let a = READ_CODE[rec.base4(y) as usize];
                            let r = seq[x as usize];
                            if a > 3 || r > 3 {
                                continue;
                            }
                            let key = (rid as u64) << 32 | (x as usize / PAGE) as u64;
                            if key != cur.0 {
                                let pv = &mut self.pv;
                                let i = *self.pages.entry(key).or_insert_with(|| {
                                    pv.push((key, new_page()));
                                    pv.len() - 1
                                });
                                cur = (key, i);
                            }
                            self.pv[cur.1].1[x as usize % PAGE][a as usize] += 1;
                            self.bases += 1;
                            self.mismatches += (a != r) as u64;
                        }
                    }
                    rp += l;
                    qp += l as usize;
                }
                CIGAR_I | CIGAR_S => qp += l as usize,
                CIGAR_D | CIGAR_N => rp += l,
                _ => {}
            }
        }
    }

    /// the counts of the batch just finished
    pub fn take(&mut self, seq: u64) -> BatchCounts {
        self.pages.clear();
        let pages = std::mem::take(&mut self.pv);
        let b = BatchCounts {
            seq,
            first: self.first.take(),
            pages,
            bases: self.bases,
            mismatches: self.mismatches,
            links: std::mem::take(&mut self.links),
            lkeys: std::mem::take(&mut self.lkeys),
        };
        (self.bases, self.mismatches) = (0, 0);
        b
    }
}


impl Merger {
    pub fn new(g: Arc<Genome>) -> Merger {
        Merger {
            g,
            open: BTreeMap::new(),
            last_first: None,
            sites: Vec::new(),
            bases: 0,
            mismatches: 0,
            lopen: BTreeMap::new(),
            closed: AHashSet::default(),
            links: Vec::new(),
        }
    }

    /// the next batch in file order
    pub fn add(&mut self, b: BatchCounts) -> Result<()> {
        self.bases += b.bases;
        self.mismatches += b.mismatches;
        if let Some(f) = b.first {
            if self.last_first.is_some_and(|l| f < l) {
                bail!("allele counts need a BAM sorted by coordinate");
            }
            self.last_first = Some(f);
            // every read still to come starts at or after f: the pages before it are complete
            let bound = (f.0 as u64) << 32 | (f.1 as usize / PAGE) as u64;
            self.close_below(bound);
        }
        if !b.links.is_empty() {
            let keys: Vec<Arc<LKey>> = b.lkeys.into_iter().map(Arc::new).collect();
            for (rid, x, base, k) in b.links {
                let page = (rid as u64) << 32 | (x as usize / PAGE) as u64;
                self.lopen.entry(page).or_default().push((x, base, keys[k as usize].clone()));
            }
        }
        for (k, p) in b.pages {
            match self.open.get_mut(&k) {
                Some(d) => {
                    for (x, y) in d.iter_mut().zip(p.iter()) {
                        for i in 0..4 {
                            x[i] += y[i];
                        }
                    }
                }
                None => {
                    self.open.insert(k, p);
                }
            }
        }
        Ok(())
    }

    fn close_below(&mut self, bound: u64) {
        while let Some(e) = self.open.first_entry() {
            if *e.key() >= bound {
                break;
            }
            let (k, p) = e.remove_entry();
            self.close(k, &p);
        }
        // the links below the bound: every site of their pages is known now (a page of links closes with its allele page)
        while let Some(e) = self.lopen.first_entry() {
            if *e.key() >= bound {
                break;
            }
            let (k, mut v) = e.remove_entry();
            let rid = (k >> 32) as u32;
            v.retain(|x| self.closed.contains(&((rid as u64) << 32 | x.0 as u64)));
            v.sort_unstable();
            let mut i = 0;
            while i < v.len() {
                let mut j = i + 1;
                while j < v.len() && v[j] == v[i] {
                    j += 1;
                }
                self.links.push((Link { ref_id: rid, pos: v[i].0, base: v[i].1, key: (*v[i].2).clone() }, (j - i) as u32));
                i = j;
            }
        }
        self.closed.clear();
    }

    fn close(&mut self, key: u64, p: &[[u32; 4]; PAGE]) {
        let rid = (key >> 32) as u32;
        let base = (key & 0xffff_ffff) as usize * PAGE;
        let seq = &self.g.seqs[rid as usize];
        for (i, c) in p.iter().enumerate() {
            if *c == [0; 4] {
                continue;
            }
            let r = seq[base + i];
            if r > 3 {
                continue;
            }
            let alt = c[0] + c[1] + c[2] + c[3] - c[r as usize];
            if alt >= self.g.spec.min_alt {
                if self.g.links {
                    self.closed.insert((rid as u64) << 32 | (base + i) as u64);
                }
                self.sites.push((Site { ref_id: rid, pos: (base + i) as u32, refb: r, n: *c }, c.iter().sum()));
            }
        }
    }

    /// every batch added: the table
    pub fn finish(mut self) -> Result<((AlleleSpec, Tab<Site>), Option<Tab<Link>>)> {
        self.close_below(u64::MAX);
        let spec = AlleleSpec { bases: self.bases, mismatches: self.mismatches, ..self.g.spec.clone() };
        let links = self.g.links.then(|| Tab::from_slice(&self.links));
        Ok(((spec, Tab::from_slice(&self.sites)), links))
    }
}
