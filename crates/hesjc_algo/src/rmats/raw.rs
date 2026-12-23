//! `<JC|JCEC>.raw.input.<K>.txt`: the reads of the events in two groups of samples.
use anyhow::{bail, Context, Result};
use he_rec::dest::Dest;
use crate::util::table::{self, Format, Ints};
use std::fs;
use std::io::BufReader;
use std::path::Path;

/// One row of `<JC|JCEC>.raw.input.<K>.txt` (also the leading columns of the result rows).
#[derive(Clone, Debug, Default, he_rec::Rec)]
pub struct RawRow {
    #[rec("ID")]
    pub id: u32,
    #[rec("IJC_SAMPLE_1")]
    pub ijc1: Ints,
    #[rec("SJC_SAMPLE_1")]
    pub sjc1: Ints,
    #[rec("IJC_SAMPLE_2")]
    pub ijc2: Ints,
    #[rec("SJC_SAMPLE_2")]
    pub sjc2: Ints,
    #[rec("IncFormLen")]
    pub inc_len: i64,
    #[rec("SkipFormLen")]
    pub skp_len: i64,
}

pub fn read_raw(path: &Path) -> Result<Vec<RawRow>> {
    let f = fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut rd = he_csv::ReaderBuilder::new().delimiter(b'\t').quoting(false).from_reader(BufReader::new(f));
    if rd.headers()?.iter().collect::<Vec<_>>() != table::header::<RawRow>() {
        bail!("{}: unexpected header: {:?}", path.display(), rd.headers()?);
    }
    let mut out = Vec::new();
    let lay = he_rec::table::Layout::<RawRow>::of(rd.headers()?.iter());
    let mut rec = he_csv::ByteRecord::new();
    let mut i = 0;
    while rd.read_byte_record(&mut rec)? {
        i += 1;
        let r = lay.read(rec.iter()).with_context(|| format!("{}:{}: corrupted read count file", path.display(), i + 1))?;
        if r.ijc1.0.len() != r.sjc1.0.len() || r.ijc2.0.len() != r.sjc2.0.len() {
            bail!("{}:{}: inclusion/skipping vectors differ in length", path.display(), i + 1);
        }
        out.push(r);
    }
    Ok(out)
}

pub fn write_raw(dest: &impl Dest, path: &Path, rows: &[RawRow]) -> Result<()> {
    Ok(dest.rows(path, Format::Tsv, rows)?)
}
