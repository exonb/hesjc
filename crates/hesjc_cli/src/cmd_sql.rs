//! `hesjc sql` and `hesjc serve`: the queries of `hesjc_core::sql` on the command line and over HTTP.
use anyhow::{bail, ensure, Context, Result};
use clap::Args;
use he_http::{fail, Answer, Request, Rules};
use hesjc_core::sql::{self, text, types::Table, Query, Report, Set};
use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;

#[derive(Args)]
pub(crate) struct SqlArgs {
    /// SELECT ... FROM samples | junctions | reads | depth | alleles | genes | transcripts | exons
    #[arg(required_unless_present = "tables")]
    query: Option<String>,
    /// .sjc files (none needed for genes, transcripts and exons)
    files: Vec<PathBuf>,
    /// annotation index (.jcdb): gene = '...', and the tables genes, transcripts and exons
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// output table (CSV; default: print it)
    #[arg(short = 'o', long = "out")]
    out: Option<PathBuf>,
    /// print the language, the tables and their columns
    #[arg(long, visible_alias = "schema")]
    tables: bool,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct ServeArgs {
    /// .sjc files (none needed for genes, transcripts and exons)
    #[arg(required_unless_present = "jcdb")]
    files: Vec<PathBuf>,
    /// annotation index (.jcdb): gene = '...', and the tables genes, transcripts and exons
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// 0: the first free one from 8650 on
    #[arg(long, default_value_t = 0)]
    port: u16,
    /// address to listen on; any other than the loopback address opens the files to everyone who reaches it
    #[arg(long, default_value = "127.0.0.1")]
    host: String,
    /// most rows of one answer; a cut answer says so
    #[arg(long = "max-rows", default_value_t = 1_000_000)]
    max_rows: usize,
    #[arg(long)]
    threads: Option<usize>,
}

/// longest query sent as a body
const BODY_MAX: u64 = 1 << 20;
/// text gathered before it is written
const CHUNK: usize = 1 << 16;

pub(crate) fn sql_cmd(a: &SqlArgs) -> Result<()> {
    if a.tables {
        print!("{}", text::schema());
        return Ok(());
    }
    he_par::init(a.threads, None);
    // a wrong query is told before the files are opened
    let q = sql::parse(a.query.as_deref().unwrap_or(""))?;
    has_files(&q, !a.files.is_empty())?;
    let set = sql::open(&a.files, a.jcdb.as_deref())?;
    let mut w: Box<dyn Write> = match &a.out {
        Some(o) => Box::new(std::fs::File::create(o).with_context(|| o.display().to_string())?),
        None => Box::new(std::io::stdout()),
    };
    let mut t = text::csv_header(&q.names);
    let rep = sql::run(&set, &q, None, &mut |r| {
        text::csv(r, &mut t);
        if t.len() >= CHUNK {
            w.write_all(t.as_bytes())?;
            t.clear();
        }
        Ok(())
    })?;
    w.write_all(t.as_bytes())?;
    w.flush()?;
    rep.notes.iter().for_each(|n| eprintln!("note: {n}"));
    if let Some(o) = &a.out {
        eprintln!("{} rows -> {}", rep.rows, o.display());
    }
    Ok(())
}

/// The annotation tables alone can be asked without .sjc files.
fn has_files(q: &Query, any: bool) -> Result<()> {
    ensure!(any || matches!(q.view.table, Table::Genes | Table::Transcripts | Table::Exons), "no .sjc files given");
    Ok(())
}

struct Site {
    set: Set,
    max_rows: usize,
}

const USAGE: &str = "GET /sql?q=SELECT...  or POST /sql with the query as the body: CSV; format=json: {\"columns\", \"rows\", \"truncated\", \"notes\"}\n\
                     GET /tables: the language, the tables and their columns\n\
                     GET /samples: SELECT * FROM samples\n\
                     X-Hesjc-Rows: rows of the answer; X-Hesjc-Truncated: true when there were more; X-Hesjc-Note: what else to know\n";

pub(crate) fn serve_cmd(a: &ServeArgs) -> Result<()> {
    he_par::init(a.threads, None);
    let site = Arc::new(Site { set: sql::open(&a.files, a.jcdb.as_deref())?, max_rows: a.max_rows });
    let l = he_http::listen(&a.host, a.port, 8650)?;
    let at = l.local_addr()?;
    let local = at.ip().is_loopback();
    if !local {
        eprintln!("WARNING: listening on {at}, and there is NO AUTHENTICATION: everyone who reaches this address can read all {} files", site.set.samples.len());
    }
    println!("hesjc serve: http://{at}/  {} samples, {}  (Ctrl+C ends it)", site.set.samples.len(), if site.set.anno.is_some() { "with annotation" } else { "no annotation (--jcdb)" });
    he_http::serve(&l, &site, Rules { any_host: !local, body_max: BODY_MAX }, answer);
    Ok(())
}

fn answer<'a>(s: &'a Site, r: &Request) -> Answer<'a> {
    let plain = |t: String| Answer { status: 200, mime: "text/plain; charset=utf-8", head: String::new(), body: t.into_bytes().into() };
    let got = match r.path.as_str() {
        "/" => return plain(USAGE.into()),
        "/tables" => return plain(text::schema()),
        "/samples" => rows(s, r, "SELECT * FROM samples"),
        "/sql" => asked(r).and_then(|q| rows(s, r, &q)),
        p => return fail(404, &format!("no {p}\n{USAGE}")),
    };
    got.unwrap_or_else(|e| fail(400, &format!("{e:#}\n")))
}

/// The query of a request: `q=` of the address or of a form, or the body itself
fn asked(r: &Request) -> Result<String> {
    if let Some(q) = r.query.get("q") {
        return Ok(q.clone());
    }
    let b = std::str::from_utf8(&r.body).context("the body is not UTF-8")?;
    match he_http::pairs(b).remove("q").filter(|_| b.starts_with("q=")) {
        Some(q) => Ok(q),
        None if b.trim().is_empty() => bail!("no query: q=, or the body of a POST"),
        None => Ok(b.to_string()),
    }
}

fn rows(s: &Site, r: &Request, query: &str) -> Result<Answer<'static>> {
    let q = sql::parse(query)?;
    has_files(&q, !s.set.samples.is_empty())?;
    let (mime, t, rep) = match r.query.get("format").map_or("csv", String::as_str) {
        "csv" => {
            let mut t = text::csv_header(&q.names);
            let rep = sql::run(&s.set, &q, Some(s.max_rows), &mut |r| {
                text::csv(r, &mut t);
                Ok(())
            })?;
            ("text/csv; charset=utf-8", t, rep)
        }
        "json" => {
            let (t, rep) = json(s, &q)?;
            ("application/json", t, rep)
        }
        f => bail!("format {f}: csv or json"),
    };
    let mut head = format!("X-Hesjc-Rows: {}\r\nX-Hesjc-Truncated: {}\r\n", rep.rows, rep.truncated);
    for n in &rep.notes {
        // a header is one line of plain characters
        head += &format!("X-Hesjc-Note: {}\r\n", n.replace(|c: char| !(' '..='~').contains(&c), "?"));
    }
    Ok(Answer { status: 200, mime, head, body: t.into_bytes().into() })
}

fn json(s: &Site, q: &Query) -> Result<(String, Report)> {
    let list = |v: &[String], t: &mut String| {
        t.push('[');
        for (i, x) in v.iter().enumerate() {
            if i > 0 {
                t.push(',');
            }
            text::json_str(x, t);
        }
        t.push(']');
    };
    let mut t = String::from("{\"columns\":");
    list(&q.names, &mut t);
    t += ",\"rows\":[";
    let mut first = true;
    let rep = sql::run(&s.set, q, Some(s.max_rows), &mut |r| {
        if !std::mem::take(&mut first) {
            t.push(',');
        }
        text::json(r, &mut t);
        Ok(())
    })?;
    t += &format!("],\"truncated\":{},\"notes\":", rep.truncated);
    list(&rep.notes, &mut t);
    t.push('}');
    Ok((t, rep))
}
