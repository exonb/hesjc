//! Commands of the annotation index and the project file.
use anyhow::{anyhow, Context, Result};
use hesjc_core::indexer::jcdb::{self};
use hesjc_core::proj::{self};
use hesjc_core::settings::Settings;
use std::path::PathBuf;
use crate::args::Cmd;
#[allow(unused_imports)]
use crate::*;

pub fn run(cmd: Cmd) -> Result<()> {
    #[allow(unused_variables)]
    let log = |m: &str| eprintln!("{m}");
    match cmd {
        Cmd::Jcdb { config, gtf, out, only_chrom, add_gtf } => {
            let inp = read_config(config.as_ref())?;
            let gtf = proj::annotation(inp.as_ref(), gtf, None, None).0.ok_or_else(|| anyhow!("no annotation: give a project file with gtf: (or db_dir: and species:), or --gtf"))?;
            let oc = only_chrom.or_else(|| inp.as_ref().and_then(|x| x.only_chrom.clone())).map(|c| hesjc_core::util::fmt::norm_chrom(&c));
            let dir = inp.as_ref().and_then(|x| x.jcdb_dir.as_ref().map(PathBuf::from));
            let out = out.unwrap_or_else(|| jcdb::default_path(&gtf, oc.as_deref(), dir.as_deref()));
            let db = match &add_gtf {
                Some(add) => {
                    let (fp, db, st) = jcdb::gtf_merged__jcdb(&gtf, add, oc.as_deref())?;
                    println!("merged {}: {} transcripts read, {} off the base chromosomes, {} same intron chain as a base transcript, {} single-exon inside a base gene (not added), {} joined to base genes, {} in {} new genes", add.display(), st.read, st.off_chrom, st.same_chain, st.single_in_gene, st.joined, st.in_new_genes, st.new_genes);
                    db.save(&out, fp)?;
                    db
                }
                None => jcdb::load_or_build(&gtf, oc.as_deref(), Some(&out), true)?,
            };
            println!("{}\nwritten {}", db.summary(), out.display());
        }
        Cmd::Annot { jcdb, out } => {
            use hesjc_core::indexer::jcdb::gtf::{bio, exf, txf};
            use std::io::Write;
            let db = jcdb::JcDb::load(&jcdb)?.1;
            let open = |ext: &str| -> Result<std::io::BufWriter<std::fs::File>> {
                let p = PathBuf::from(format!("{}.{ext}", out.display()));
                Ok(std::io::BufWriter::new(std::fs::File::create(&p).with_context(|| format!("create {}", p.display()))?))
            };
            const EXF: [(u16, &str); 9] = [(exf::CODING, "coding"), (exf::NMD, "nmd"), (exf::POISON, "poison"), (exf::RI_TX, "ri_tx"), (exf::TERMINAL_ONLY, "terminal_only"),
                (exf::TERM_OVERLAP, "term_overlap"), (exf::IN_CDS, "in_cds"), (exf::TERMINAL, "terminal"), (exf::INTERNAL, "internal")];
            const TXF: [(u8, &str); 5] = [(txf::CANONICAL, "canonical"), (txf::BASIC, "basic"), (txf::MANE, "mane"), (txf::REFSEQ, "refseq"), (txf::PREDICTED, "predicted")];
            let names = |f: u64, tab: &[(u64, &str)]| tab.iter().filter(|(b, _)| f & b != 0).map(|(_, n)| *n).collect::<Vec<_>>().join(";");
            let exf_t: Vec<(u64, &str)> = EXF.iter().map(|&(b, n)| (b as u64, n)).collect();
            let txf_t: Vec<(u64, &str)> = TXF.iter().map(|&(b, n)| (b as u64, n)).collect();
            let (mut we, mut wt) = (open("exons.csv")?, open("tx.csv")?);
            writeln!(we, "gene_id,gene,chrom,strand,start,end,flags")?;
            writeln!(wt, "gene_id,gene,tx_id,biotype,tags,chrom,strand,start,end,end5,end3,cds_start,cds_end,main")?;
            let (mut ne, mut nt) = (0usize, 0usize);
            for g in &db.genes {
                let (id, name, ch, st) = (g.id.trim_matches('"'), g.name.trim_matches('"'), g.chrom.name(), g.strand as char);
                for (x, &(s, e)) in g.exons.iter().enumerate() {
                    writeln!(we, "{id},{name},{ch},{st},{s},{e},{}", names(g.exon_flags.get(x).copied().unwrap_or(0) as u64, &exf_t))?;
                    ne += 1;
                }
                for (t, ex) in g.txs.iter().enumerate() {
                    let (s, e) = (g.exons[ex[0] as usize].0, g.exons[ex[ex.len() - 1] as usize].1);
                    let (e5, e3) = if g.strand == b'-' { (e, s) } else { (s, e) };
                    let (cs, ce) = g.tx_cds[t].map_or((String::new(), String::new()), |(a, b)| (a.to_string(), b.to_string()));
                    writeln!(wt, "{id},{name},{},{},{},{ch},{st},{s},{e},{e5},{e3},{cs},{ce},{}", g.tx_ids[t], g.tx_biotype_names.get(t).filter(|b| !b.is_empty()).map_or(bio::name(g.tx_bio[t]), |b| b.trim_matches('"')), names(g.tx_flags[t] as u64, &txf_t), (g.main_tx == Some(t as u32)) as u8)?;
                    nt += 1;
                }
            }
            println!("written {}.exons.csv ({ne} exons) and {}.tx.csv ({nt} transcripts)", out.display(), out.display());
        }
        Cmd::Params => {
            println!("keys of the hesjc: section (also --set key=value; `hesjc docs template` writes them with what they do):");
            for k in he_template::keys(hesjc_core::settings::KEYS) {
                println!("  {}: {}", k.key, k.value);
            }
        }
        Cmd::Template { out, full } => {
            let mut text = format!(
                "# hesjc project file, written by `hesjc docs template{}`: the shared keys (samples, BAM files, annotation,\n\
                 # folders) and the hesjc: section. Other programs can read the same file and skip the keys they do not know.\n",
                if full { " --full" } else { "" }
            );
            hesjc_core::proj::common_template(&mut text, full, false, &[]);
            text.push('\n');
            text.push_str(&Settings::template(full));
            if full {
                text.push('\n');
                he_template::entry(&mut text, false, "", "poison", "", "settings of `hesjc anno poison`");
                he_template::fields(&mut text, false, false, crate::cmd_label::POISON);
            }
            match out {
                Some(f) => {
                    std::fs::write(&f, text).with_context(|| format!("write {}", f.display()))?;
                    println!("written {}", f.display());
                }
                None => print!("{}", text),
            }
        }
        _ => unreachable!("not a command of this group"),
    }
    Ok(())
}
