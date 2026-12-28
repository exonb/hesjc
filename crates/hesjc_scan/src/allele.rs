//! Allele counts of a sample: an optional part of the scan (`snp_fasta`), stored in the `.sjc` after the four pattern tables.
//! Every aligned base of a usable read is compared with the reference; the table keeps, for every
//! position where at least `min_alt` bases differ from the reference, the counts of A, C, G and T there (the reference base
//! included), so the allele share and the depth come from the same bases.
//!
//! Bases counted: mapped, primary, not QC-fail / duplicate, NH = 1; aligned blocks (M = X) only, base quality >= `min_q`, `trim`
//! bases at both ends of every block left out (alignment ends and splice sites carry most misplaced bases), N in the read or the
//! reference left out. A fragment counts once: where the mates of a proper pair overlap, only the mate that starts later counts.
//!
//! The scan workers count the bases of each batch into pages of `PAGE` positions; one stage adds the pages in file order and
//! closes a page once the batches still to come all start after it (the BAM is sorted by coordinate), so the counts of a site
//! are complete before it is tested. The rows of closed pages are made by tasks and encoded as they come: memory holds the open
//! pages, not the tables.
//!
//! A barcode scan has the sites of all its reads together, chosen as in a bulk scan, and for every cell its counts at them
//! (`CellCounts`). The copies of a molecule count once, as in the read tables.
use crate::types::{AlLocal, AlRows, AlTabs, AlleleOut, BatchCounts, CellCounts, CellObs, Genome, Merger, OpenPage, Page, SnpOpts, PAGE};
use anyhow::{bail, Result};
use he_hash::AHashMap;
use he_par::{Group, Ordered, HIGH, ORDER};
use hesjc_jcdb::fasta::Fasta;
use hesjc_sjc::alleles::ref_fp;
use hesjc_sjc::{AlleleSpec, Canon, CellSite, LKey, Link, Rec, Site, Tab, TabBuilder};
use hesjc_bam::record::{flag, Aux, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X};
use hesjc_bam::Record;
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

    /// A reference held elsewhere (base codes 0..3, 4 other; one sequence per reference) under the rules of `o`; `fasta`: the file
    /// name it was made from, `ref_fp` of its sequences (`hesjc_sjc::alleles::ref_fp_of`).
    pub fn of(seqs: Vec<Vec<u8>>, o: &SnpOpts, fasta: &str, ref_fp: u64) -> Genome {
        let spec = AlleleSpec { fasta: fasta.to_string(), ref_fp, min_q: o.min_q, trim: o.trim, min_alt: o.min_alt, ..Default::default() };
        Genome { seqs, spec, links: o.links }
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

/// (reference, page) as one number, in table order
#[inline]
fn page_of(ref_id: u32, pos: u32) -> u64 {
    (ref_id as u64) << 32 | (pos as usize / PAGE) as u64
}

/// entries of equal key summed, those that cancel out dropped
fn summed(v: &mut CellCounts) {
    v.dedup_by(|x, kept| {
        let same = x.0 == kept.0;
        if same {
            kept.1 += x.1;
        }
        same
    });
    v.retain(|x| x.1 != 0);
}

impl CellObs {
    fn put(&mut self, pos: u32, kind: u8, n: i32) {
        self.v.push((page_of(self.ref_id, pos), ((self.bc as u64) << 16 | (pos as u64 % PAGE as u64) << 3 | kind as u64, n)));
    }
    /// the read has base `a` at `x`, the reference `r`
    #[inline]
    fn see(&mut self, x: u32, a: u8, r: u8) {
        if a != r {
            return self.put(x, 1 + a, 1);
        }
        if self.run.1 != x {
            self.end_run();
            self.run.0 = x;
        }
        self.run.1 = x + 1;
    }
    fn end_run(&mut self) {
        let (mut s, e) = std::mem::take(&mut self.run);
        while s < e {
            // a run is cut at the end of a page, where every depth ends
            let next = (s / PAGE as u32 + 1) * PAGE as u32;
            self.put(s, 0, 1);
            if e < next {
                self.put(e, 0, -1);
            }
            s = next;
        }
    }
    /// The batch's entries by page, summed.
    fn take(&mut self) -> Vec<(u64, CellCounts)> {
        self.v.sort_unstable_by_key(|x| (x.0, x.1 .0));
        let out = self
            .v
            .chunk_by(|a, b| a.0 == b.0)
            .map(|p| {
                let mut c: CellCounts = p.iter().map(|x| x.1).collect();
                summed(&mut c);
                (p[0].0, c)
            })
            .collect();
        self.v.clear();
        out
    }
}

impl AlLocal {
    pub fn new(g: Arc<Genome>, by_cell: bool) -> AlLocal {
        AlLocal { g, pages: AHashMap::default(), pv: Vec::new(), cells: by_cell.then(CellObs::default), bases: 0, mismatches: 0, links: Vec::new(), lkeys: Vec::new(), obs: Vec::new() }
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

    /// Count the bases of one record (`cig`: its CIGAR; `bc`: its barcode).
    pub fn add(&mut self, rec: &Record, cig: &[(u8, u32)], bc: u32) {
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
        let mut cell = self.cells.as_mut().filter(|_| bc != 0);
        if let Some(c) = cell.as_mut() {
            (c.ref_id, c.bc) = (rid, bc);
        }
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
                            let key = page_of(rid, x);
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
                            if let Some(c) = cell.as_mut() {
                                c.see(x, a, r);
                            }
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
        if let Some(c) = cell {
            c.end_run();
        }
    }

    /// the counts of the batch just finished, which starts at `first`
    pub fn take(&mut self, first: Option<(u32, u32)>) -> BatchCounts {
        self.pages.clear();
        let pages = std::mem::take(&mut self.pv);
        let b = BatchCounts {
            seq: 0,
            first,
            pages,
            cells: self.cells.as_mut().map(CellObs::take).unwrap_or_default(),
            bases: self.bases,
            mismatches: self.mismatches,
            links: std::mem::take(&mut self.links),
            lkeys: std::mem::take(&mut self.lkeys),
        };
        (self.bases, self.mismatches) = (0, 0);
        b
    }
}


/// entries by cell a page gathers before they are summed
const PACK: usize = 1 << 22;

impl OpenPage {
    fn add_cells(&mut self, c: CellCounts) {
        self.cells.extend(c);
        if self.cells.len() > PACK.max(2 * self.packed) {
            self.pack();
            self.packed = self.cells.len();
        }
    }
    fn pack(&mut self) {
        he_par::sort_unstable_by(&mut self.cells, |a, b| a.0.cmp(&b.0));
        summed(&mut self.cells);
    }

    /// The rows of a complete page.
    fn close(mut self, g: &Genome, key: u64, out: &mut AlRows) {
        let Some(p) = self.n.take() else { return };
        let (ref_id, base) = ((key >> 32) as u32, (key & 0xffff_ffff) as u32 * PAGE as u32);
        let seq = &g.seqs[ref_id as usize];
        let from = out.sites.len();
        for (i, c) in p.iter().enumerate().filter(|x| *x.1 != [0; 4]) {
            let x = Site { ref_id, pos: base + i as u32, refb: seq[base as usize + i], n: *c };
            if x.refb < 4 && x.alt() >= g.spec.min_alt {
                out.sites.push((x, x.depth()));
            }
        }
        let sites = &out.sites[from..];
        if sites.is_empty() {
            return;
        }
        let mut v = std::mem::take(&mut self.links);
        v.retain(|x| sites.binary_search_by_key(&x.0, |s| s.0.pos).is_ok());
        v.sort_unstable();
        out.links.extend(v.chunk_by(|a, b| a == b).map(|l| (Link { ref_id, pos: l[0].0, base: l[0].1, key: (*l[0].2).clone() }, l.len() as u32)));

        self.pack();
        let at = out.cells.len();
        let off = |e: &(u64, i32)| base + ((e.0 & 0xffff) >> 3) as u32;
        for c in self.cells.chunk_by(|a, b| a.0 >> 16 == b.0 >> 16) {
            let bc = (c[0].0 >> 16) as u32;
            // the cell's depth in reference bases as the sites pass
            let (mut i, mut depth) = (0, 0i32);
            for (s, _) in &sites[sites.partition_point(|s| s.0.pos < off(&c[0]))..] {
                let mut n = [0u32; 4];
                while i < c.len() && off(&c[i]) <= s.pos {
                    match (c[i].0 & 7) as usize {
                        0 => depth += c[i].1,
                        k if off(&c[i]) == s.pos => n[k - 1] = c[i].1 as u32,
                        _ => {}
                    }
                    i += 1;
                }
                n[s.refb as usize] = depth as u32;
                if n != [0; 4] {
                    let site = Site { n, ..*s };
                    out.cells.push((CellSite { site, bc }, site.depth()));
                } else if i == c.len() {
                    break;
                }
            }
        }
        out.cells[at..].sort_unstable_by(|a, b| a.0.canon(&b.0));
    }
}

/// Blocks encoded side by side
const TOGETHER: usize = 16;

fn gather<K: Rec>(t: &mut TabBuilder<K>, held: &mut Vec<(K, u32)>, mut rows: Vec<(K, u32)>) {
    held.append(&mut rows);
    if held.len() >= TOGETHER * K::BLOCK {
        t.extend(std::mem::take(held));
    }
}

impl Merger {
    pub fn new(g: Arc<Genome>, group: &Group) -> Merger {
        let tabs = Ordered::new(group, ORDER, "sjc-append-alleles", AlTabs::default(), |t: &mut AlTabs, r: AlRows| {
            t.sites.extend(r.sites);
            gather(&mut t.links, &mut t.held.links, r.links);
            gather(&mut t.cells, &mut t.held.cells, r.cells);
        });
        Merger { g, group: group.clone(), tabs, open: Default::default(), last: (0, 0), n: 0, bases: 0, mismatches: 0 }
    }

    /// the next batch in file order
    pub fn add(&mut self, b: BatchCounts) {
        self.bases += b.bases;
        self.mismatches += b.mismatches;
        if let Some(f) = b.first {
            if f < self.last {
                // not sorted: the scan finds it in the places of the batches and gives no file
                return;
            }
            self.last = f;
            // every read still to come starts at or after f: the pages before it are complete
            self.close_below(page_of(f.0, f.1));
        }
        let keys: Vec<Arc<LKey>> = b.lkeys.into_iter().map(Arc::new).collect();
        for (r, x, base, k) in b.links {
            self.open.entry(page_of(r, x)).or_default().links.push((x, base, keys[k as usize].clone()));
        }
        for (k, p) in b.pages {
            match &mut self.open.entry(k).or_default().n {
                Some(d) => d.iter_mut().zip(p.iter()).for_each(|(x, y)| (0..4).for_each(|i| x[i] += y[i])),
                n => *n = Some(p),
            }
        }
        for (k, c) in b.cells {
            self.open.entry(k).or_default().add_cells(c);
        }
    }

    fn close_below(&mut self, bound: u64) {
        let rest = self.open.split_off(&bound);
        let done = std::mem::replace(&mut self.open, rest);
        if done.is_empty() {
            return;
        }
        let (g, tabs, id) = (self.g.clone(), self.tabs.clone(), self.n);
        self.n += 1;
        self.group.spawn(HIGH, "sjc-alleles-close", move || {
            let mut out = AlRows::default();
            done.into_iter().for_each(|(k, p)| p.close(&g, k, &mut out));
            tabs.send(id, out);
        });
    }

    /// every batch added: the pages left (their rows are in the tables once the group is idle)
    pub fn close_all(&mut self) {
        self.close_below(u64::MAX);
    }

    /// The tables. `by_cell`: a barcode scan; `remap`: as for the read tables.
    pub fn tables(&self, by_cell: bool, remap: Option<&[u32]>) -> AlleleOut {
        fn done<K: Rec + Canon>(b: TabBuilder<K>, rm: Option<&[u32]>) -> Tab<K> {
            match rm {
                Some(rm) => b.finish().renumbered(rm),
                None => b.finish(),
            }
        }
        let mut t = self.tabs.with(std::mem::take);
        t.links.extend(std::mem::take(&mut t.held.links));
        t.cells.extend(std::mem::take(&mut t.held.cells));
        let spec = AlleleSpec { bases: self.bases, mismatches: self.mismatches, ..self.g.spec.clone() };
        ((spec, t.sites.finish()), self.g.links.then(|| done(t.links, remap)), by_cell.then(|| done(t.cells, remap)))
    }
}
