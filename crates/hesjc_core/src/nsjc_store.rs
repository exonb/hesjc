//! The novel-junction evidence that older versions accumulated next to an annotation (`<annotation>.nsjc/<species>.nsj`), read
//! only. Nothing is added to it any more: `feat::nsjc::files__merged` takes the same evidence straight from `.sjc` files.
use crate::feat::nsjc;
use crate::indexer::jcdb::{self, JcDb};
use crate::util::codec;
use anyhow::Result;
use std::path::{Path, PathBuf};

/// Folder of the store of an annotation: `<annotation>.nsjc`.
pub fn nsjc_dir(gtf: &Path, jcdb_dir: Option<&Path>) -> PathBuf {
    jcdb::default_path(gtf, None, jcdb_dir).with_extension("nsjc")
}

/// The merged store of a species; None when there is none, or it was made with another annotation or structure.
pub fn open(db: &JcDb, dir: &Path, species: &str) -> Result<Option<nsjc::Merged>> {
    let name: String = species.chars().map(|c| if c.is_ascii_alphanumeric() || "._-".contains(c) { c } else { '_' }).collect();
    let path = dir.join(format!("{name}.nsj"));
    if !path.is_file() {
        return Ok(None);
    }
    if codec::peek_v(&path, &nsjc::MERGED_FMT) != Some(db.content_fp()) {
        eprintln!("warning: {} was made with another annotation or version; ignored", path.display());
        return Ok(None);
    }
    Ok(Some(codec::load_v::<nsjc::Merged>(&path, &nsjc::MERGED_FMT)?.1))
}
