//! The header of a `.sjc`: the scan's fields (`put_fields`, the same since v4), the strand counts, the layout bits, the builds,
//! the barcode table of a `.ssjc`, the metadata (YAML) and the rules of the allele table (0, or 1 + `AlleleSpec`).
use crate::col::put_varint;
use crate::types::{outcome, AlleleSpec, Barcodes, BcForm, BcMeta, Cur, ScanStats, Sjc, Tab};
use anyhow::Result;

pub fn put_str(buf: &mut Vec<u8>, s: &str) {
    put_varint(buf, s.len() as u64);
    buf.extend_from_slice(s.as_bytes());
}

impl BcMeta {
    pub fn put(&self, b: &mut Vec<u8>) {
        put_str(b, &self.tag);
        put_str(b, &self.umi_tag);
        b.push(self.umi_dedup as u8);
        put_varint(b, self.n_umi_dup);
        put_varint(b, self.n_no_bc);
        put_varint(b, self.n_off_list);
        self.barcodes.form.put(b);
    }
    /// `table`: the barcodes are a table of the file (`table::BARCODES`), only their form is here; else (files of before) every
    /// string is.
    pub fn get(r: &mut Cur, table: bool) -> Result<BcMeta> {
        let tag = r.string()?;
        let umi_tag = r.string()?;
        let umi_dedup = r.u8()? != 0;
        let n_umi_dup = r.varint()?;
        let n_no_bc = r.varint()?;
        let (n_off_list, barcodes) = if table {
            (r.varint()?, Barcodes { form: BcForm::get(r)?, ..Default::default() })
        } else {
            let mut v = he_hash::StrCol::new();
            for _ in 0..r.varint()? {
                v.push(&r.string()?);
            }
            (0, Barcodes::new(&v)?)
        };
        Ok(BcMeta { tag, umi_tag, umi_dedup, n_umi_dup, n_no_bc, n_off_list, barcodes })
    }
}

impl Sjc {
    /// The scan's fields at the start of the header (the same in every version since v4).
    pub fn put_fields(&self, b: &mut Vec<u8>) {
        put_str(b, &self.sample);
        b.push(self.paired as u8);
        b.extend_from_slice(&self.bam_fp.to_le_bytes());
        b.extend_from_slice(&self.opts_fp.to_le_bytes());
        put_varint(b, self.refs.len() as u64);
        for (n, l) in &self.refs {
            put_str(b, n);
            put_varint(b, *l as u64);
        }
        put_varint(b, self.stats.n_records);
        put_varint(b, self.stats.n_paired);
        put_varint(b, outcome::N as u64);
        for o in self.stats.outcomes.iter() {
            put_varint(b, *o);
        }
    }

    /// `put_fields` read back.
    pub fn get_fields(r: &mut Cur) -> Result<Sjc> {
        let sample = r.string()?;
        let paired = r.u8()? != 0;
        let bam_fp = r.u64le()?;
        let opts_fp = r.u64le()?;
        let nref = r.varint()? as usize;
        if nref > r.b.len() {
            anyhow::bail!("sjc: bad header");
        }
        let mut refs = Vec::with_capacity(nref);
        for _ in 0..nref {
            let n = r.string()?;
            let l = r.varint()? as u32;
            refs.push((n, l));
        }
        let mut stats = ScanStats { n_records: r.varint()?, n_paired: r.varint()?, ..Default::default() };
        let no = r.varint()? as usize;
        for i in 0..no {
            let v = r.varint()?;
            if i < outcome::N {
                stats.outcomes[i] = v;
            }
        }
        Ok(Sjc { sample, paired, bam_fp, opts_fp, refs, stats, ..Default::default() })
    }

    /// The header: the fields, the strand counts, the layout bits, the builds, the barcode table, the metadata text and the rules
    /// of the allele table.
    pub(crate) fn header(&self) -> Vec<u8> {
        let mut h: Vec<u8> = Vec::with_capacity(4096);
        self.put_fields(&mut h);
        let (agree, dis) = self.strand();
        put_varint(&mut h, agree);
        put_varint(&mut h, dis);
        // bit 0: the `pair` bits are meaningful; bit 1: barcodes (`.ssjc`, `BcMeta` follows); bit 2: indels recorded; bit 3: the
        // `qual` marks are meaningful (v9); bit 4: the barcodes are a table; bit 5: long reads; bit 6: clip sides and poly(A) marks (v11)
        put_varint(&mut h, self.pair_info as u64 | (self.bc.is_some() as u64) << 1 | (self.indel_info as u64) << 2 | (self.qual_info as u64) << 3 | (self.bc.is_some() as u64) << 4 | (self.long as u64) << 5 | (self.clip_info as u64) << 6);
        // build that wrote the file and the oldest build that can read it (see build_info)
        put_varint(&mut h, hesjc_util::build_info::build() as u64);
        use hesjc_util::build_info::{SJC_FORMAT_BUILD, SSJC_ALLELE_BUILD, SSJC_FORMAT_BUILD};
        put_varint(&mut h, match (&self.bc, &self.alleles) {
            (Some(_), Some(_)) => SSJC_ALLELE_BUILD,
            (Some(_), None) => SSJC_FORMAT_BUILD,
            _ => SJC_FORMAT_BUILD,
        } as u64);
        if let Some(m) = &self.bc {
            m.put(&mut h);
        }
        put_str(&mut h, &self.meta_text());
        match &self.alleles {
            Some((spec, _)) => {
                put_varint(&mut h, 1);
                spec.put(&mut h);
            }
            None => put_varint(&mut h, 0),
        }
        h
    }

    /// `header` read back (the allele table an empty one with its rules until its blocks are attached). `check`: refuse a file a
    /// newer build asks a newer reader for.
    pub fn decode_header(head: &[u8], check: bool) -> Result<Sjc> {
        let mut r = Cur::new(head);
        let mut s = Self::get_fields(&mut r)?;
        s.strand_hdr = Some((r.varint()?, r.varint()?));
        let lay = r.varint()?;
        s.pair_info = lay & 1 != 0;
        s.indel_info = lay & 4 != 0;
        s.qual_info = lay & 8 != 0;
        s.long = lay & 32 != 0;
        s.clip_info = lay & 64 != 0;
        s.build = r.varint()? as u32;
        let min_reader = r.varint()? as u32;
        if check {
            hesjc_util::build_info::check(if lay & 2 != 0 { "ssjc" } else { "sjc" }, s.build, min_reader, hesjc_util::build_info::SJC_MIN_BUILD)?;
        }
        if lay & 2 != 0 {
            s.bc = Some(BcMeta::get(&mut r, lay & 16 != 0)?);
        }
        s.meta = r.string()?;
        if r.varint()? == 1 {
            s.alleles = Some((AlleleSpec::get(&mut r)?, Tab::default()));
        }
        Ok(s)
    }
}
