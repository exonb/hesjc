//! Marker panels: the built-in ones (markers/*.yml, see the README there) and the user's files.

use crate::types::Markers;
use anyhow::{anyhow, bail, Context, Result};
use std::path::Path;

macro_rules! panels {
    ($($n:literal),* $(,)?) => { &[$(($n, include_str!(concat!("../markers/", $n, ".yml")))),*] };
}

const PANELS: &[(&str, &str)] = panels![
    "human_brain", "human_heart", "human_kidney", "human_liver", "human_lung", "human_pbmc", "mouse_adipose", "mouse_brain", "mouse_heart",
    "mouse_immune", "mouse_intestine", "mouse_kidney", "mouse_liver", "mouse_lung", "mouse_skeletal_muscle",
];

/// Names of the built-in panels.
pub fn builtin() -> Vec<&'static str> {
    PANELS.iter().map(|p| p.0).collect()
}

/// The text (YAML) of a built-in panel, to start an own one from.
pub fn text(name: &str) -> Option<&'static str> {
    PANELS.iter().find(|p| p.0 == name).map(|p| p.1)
}

/// A built-in panel by its name, else a YAML file.
pub fn load(name_or_path: &str) -> Result<Markers> {
    if let Some(t) = text(name_or_path) {
        return parse(t).with_context(|| format!("panel {name_or_path}"));
    }
    if !Path::new(name_or_path).is_file() {
        bail!("markers {name_or_path}: neither a file nor a built-in panel ({})", builtin().join(", "));
    }
    parse(&he_yml::read_text(name_or_path)?).with_context(|| format!("markers {name_or_path}"))
}

/// YAML: `types:` type -> [genes]; optional `subtypes:` TYPE -> subtype -> [genes] for any listed type. The order is kept.
pub fn parse(text: &str) -> Result<Markers> {
    let root: he_yml::Value = he_yml::from_str(text).map_err(|e| anyhow!("{e}"))?;
    let types = root.get("types").and_then(|v| v.as_mapping()).context("types: expected a map of type -> genes")?;
    let mut m = type_table(types, "type")?;
    if let Some(subs) = root.get("subtypes").filter(|v| !v.is_null()) {
        for (k, v) in subs.as_mapping().context("subtypes: expected a map of type -> subtype -> genes")?.iter() {
            let parent = k.as_str().context("subtypes: names must be text")?;
            if !m.types.iter().any(|t| t == parent) {
                bail!("subtypes.{parent}: {parent} is not in types");
            }
            let t = v.as_mapping().with_context(|| format!("subtypes.{parent}: expected a map"))?;
            m.subtypes.push((parent.to_string(), type_table(t, &format!("subtype of {parent}"))?));
        }
    }
    Ok(m)
}

fn type_table(t: &he_yml::Mapping, what: &str) -> Result<Markers> {
    let mut m = Markers::default();
    for (k, v) in t.iter() {
        let name = k.as_str().with_context(|| format!("{what}: names must be text"))?;
        let arr = v.as_sequence().with_context(|| format!("{what} {name}: expected a list of genes"))?;
        let gs = arr.iter().map(|x| x.as_str().map(str::to_string).with_context(|| format!("{what} {name}: genes must be strings"))).collect::<Result<Vec<_>>>()?;
        m.types.push(name.to_string());
        m.genes.push(gs);
    }
    Ok(m)
}
