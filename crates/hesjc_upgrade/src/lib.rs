//! hesjc_upgrade: the `.sjc` files older than those read as they are (v4 - v7) and their conversion into the current version. The BAM of an old file may
//! be gone: a file is upgraded from itself. What changes: the layout (`hesjc_sjc::file`), the unspliced secondary alignments
//! dropped (no reader counts them: the primary of a multi-mapped read is kept, regtools counts the junctions of the spliced
//! ones). Every other record is kept as it is.
//!
//! `open` / `read` take a file of any version: an older one is upgraded in place first (written next to it, read back and
//! compared record by record, then put in its place); where it cannot be written, it is converted in memory.
mod read;
mod records;
pub mod types;

use anyhow::{anyhow, bail, Result};
use hesjc_sjc::{flags, ExKey, Rec, Sjc, SpKey, Tab, DIRECT, VERSION};
use std::path::Path;

/// The file of an older version as today's tables: v8 and v9 coded anew, of those before them the unspliced secondary alignments
/// dropped.
pub fn convert(path: &Path) -> Result<Sjc> {
    if matches!(Sjc::version(path), Some(v) if v >= DIRECT) {
        let mut s = Sjc::read(path)?;
        ((s.splice, s.exon), (s.fsplice, s.fexon)) = he_par::join(|| he_par::join(|| s.splice.recoded(), || s.exon.recoded()), || he_par::join(|| s.fsplice.recoded(), || s.fexon.recoded()));
        s.fpair_ex = s.fpair_ex.recoded();
        if let Some((_, t)) = &mut s.alleles {
            *t = t.recoded();
        }
        return Ok(s);
    }
    let mut s = read::old(path)?;
    // the kept records gathered with the blocks decoded in parallel, then encoded in parallel
    let (kept, dropped) = s.exon.par_fold(
        || (Vec::new(), 0usize),
        |a, k, c| if k.flags & flags::SECONDARY == 0 { a.0.push((k.clone(), c)) } else { a.1 += 1 },
        |mut a, b| {
            a.0.extend(b.0);
            (a.0, a.1 + b.1)
        },
    );
    if dropped > 0 {
        s.exon = Tab::from_slice(&kept);
    }
    Ok(s)
}

fn same<K: Rec>(a: &Tab<K>, b: &Tab<K>) -> bool {
    let refs = a.blocks().last().map_or(0, |x| x.ref_id + 1);
    a.len() == b.len() && he_par::map_range(refs as usize, |r| a.iter_ref(r as u32).eq(b.iter_ref(r as u32))).into_iter().all(|x| x)
}

/// Upgrade a file of an older version in place (v8 and v9 are read as they are, but take more room). Returns false when it is of
/// this one.
pub fn upgrade(path: &Path) -> Result<bool> {
    match Sjc::version(path) {
        Some(VERSION) => return Ok(false),
        Some(v) if v > VERSION => bail!("{}: written by a newer sjc format (v{v})", path.display()),
        _ => {}
    }
    let old = convert(path)?;
    // one name per process: a run and the upgrade queue may meet on the same file (the last rename wins, both are the same)
    let tmp = path.with_extension(format!("sjc.up.{}.tmp", std::process::id()));
    old.write(&tmp)?;
    let check = || -> Result<()> {
        let new = Sjc::open(&tmp)?;
        let head = (&new.sample, new.paired, new.bam_fp, new.opts_fp, &new.refs, &new.stats, new.pair_info, &new.bc, new.fpair_info) == (&old.sample, old.paired, old.bam_fp, old.opts_fp, &old.refs, &old.stats, old.pair_info, &old.bc, old.fpair_info);
        let sp = |a: &Tab<SpKey>, b: &Tab<SpKey>| same(a, b);
        let ex = |a: &Tab<ExKey>, b: &Tab<ExKey>| same(a, b);
        let al = match (&old.alleles, &new.alleles) {
            (Some(a), Some(b)) => a.0 == b.0 && same(&a.1, &b.1),
            (None, None) => true,
            _ => false,
        };
        let lk = match (&old.links, &new.links) {
            (Some(a), Some(b)) => same(a, b),
            (None, None) => true,
            _ => false,
        };
        if !(head && al && lk && sp(&old.splice, &new.splice) && ex(&old.exon, &new.exon) && sp(&old.fsplice, &new.fsplice) && ex(&old.fexon, &new.fexon) && sp(old.fpair(), new.try_fpair()?) && ex(&old.fpair_ex, &new.fpair_ex)) {
            bail!("the upgraded file does not read back as the old one");
        }
        Ok(())
    };
    if let Err(e) = check() {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    std::fs::rename(&tmp, path).map_err(|e| anyhow!("replace {}: {}", path.display(), e))?;
    Ok(true)
}

/// `Sjc::open` of a file of any version (an older one upgraded in place first; converted in memory where it cannot be written).
pub fn open(path: &Path) -> Result<Sjc> {
    load(path, Sjc::open)
}

/// `Sjc::read` of a file of any version (as `open`).
pub fn read(path: &Path) -> Result<Sjc> {
    load(path, Sjc::read)
}

fn load(path: &Path, current: fn(&Path) -> Result<Sjc>) -> Result<Sjc> {
    if matches!(Sjc::version(path), Some(v) if v < DIRECT) {
        match upgrade(path) {
            Ok(_) => eprintln!("  [sjc] {} upgraded to v{VERSION}", path.display()),
            Err(e) => {
                eprintln!("  [sjc] warning: {}: upgrade to v{VERSION} failed ({e:#}); converted in memory (hesjc file upgrade)", path.display());
                return convert(path);
            }
        }
    }
    current(path)
}

/// `Sjc::peek` of a file of any version (an older one upgraded first).
pub fn peek(path: &Path) -> Option<Sjc> {
    if matches!(Sjc::version(path), Some(v) if v < DIRECT) {
        upgrade(path).ok()?;
    }
    Sjc::peek(path)
}
