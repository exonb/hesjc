//! Text -> `Query`: a tokenizer and one function per clause. What the language does not have is an error that names it.
use super::tables::VIEWS;
use super::types::*;
use crate::query;
use anyhow::{anyhow, bail, Result};

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Word(String),
    /// "a name in double quotes"
    Name(String),
    Text(String),
    Num(Val<'static>),
    Sym(&'static str),
}

const SYMS: [&str; 19] = ["<=", ">=", "<>", "!=", "==", "||", "=", "<", ">", "(", ")", ",", "*", ";", ".", "+", "-", "/", "%"];
/// words that end an expression, so that a plain word after one is its name
const CLAUSES: [&str; 28] = ["from", "where", "group", "order", "limit", "having", "offset", "union", "intersect", "except", "join", "inner", "left", "right", "full", "cross", "natural", "on", "using", "and", "or", "as", "by", "asc", "desc", "window", "nulls", "fetch"];

fn tokens(t: &str) -> Result<Vec<Tok>> {
    let (mut out, mut s) = (Vec::new(), t.trim_start());
    while let Some(c) = s.chars().next() {
        let n = if c == '\'' || c == '"' {
            // a doubled quote is the quote itself
            let (mut v, mut i) = (String::new(), 1);
            loop {
                let j = s[i..].find(c).ok_or_else(|| anyhow!("no closing {c} after {}", short(s)))? + i;
                v += &s[i..j];
                i = j + 1;
                if !s[i..].starts_with(c) {
                    break;
                }
                v.push(c);
                i += 1;
            }
            out.push(if c == '"' { Tok::Name(v) } else { Tok::Text(v) });
            i
        } else if c.is_ascii_digit() || c == '.' && s[1..].starts_with(|x: char| x.is_ascii_digit()) {
            let b = s.as_bytes();
            let n = (0..b.len()).find(|&i| !(b[i].is_ascii_alphanumeric() || b[i] == b'.' || matches!(b[i], b'+' | b'-') && b[i - 1].eq_ignore_ascii_case(&b'e'))).unwrap_or(b.len());
            let v = s[..n].parse().map(Val::Int).or_else(|_| s[..n].parse().map(Val::Real)).map_err(|_| anyhow!("not a number: {}", &s[..n]))?;
            out.push(Tok::Num(v));
            n
        } else if c.is_alphabetic() || c == '_' {
            let n = s.find(|x: char| !(x.is_alphanumeric() || x == '_')).unwrap_or(s.len());
            out.push(Tok::Word(s[..n].to_string()));
            n
        } else if s.starts_with("--") || s.starts_with("/*") {
            bail!("comments are not supported");
        } else {
            let y = SYMS.iter().find(|y| s.starts_with(**y)).ok_or_else(|| anyhow!("unexpected character {c}"))?;
            out.push(Tok::Sym(y));
            y.len()
        };
        s = s[n..].trim_start();
    }
    Ok(out)
}

fn short(s: &str) -> String {
    s.chars().take(20).collect()
}

struct Cur {
    t: Vec<Tok>,
    i: usize,
}

impl Cur {
    fn peek(&self) -> Option<&Tok> {
        self.t.get(self.i)
    }
    fn is(&self, k: usize, w: &str) -> bool {
        match self.t.get(self.i + k) {
            Some(Tok::Word(x)) => x.eq_ignore_ascii_case(w),
            Some(Tok::Sym(x)) => *x == w,
            _ => false,
        }
    }
    /// take the word or symbol `w` when it is next
    fn eat(&mut self, w: &str) -> bool {
        let y = self.is(0, w);
        self.i += y as usize;
        y
    }
    fn need(&mut self, w: &str) -> Result<()> {
        if self.eat(w) { Ok(()) } else { Err(self.stop(&w.to_uppercase())) }
    }
    /// what stands here instead of `want`; a construct of SQL this language lacks is called by its name
    fn stop(&self, want: &str) -> anyhow::Error {
        let here = match self.peek() {
            None => return anyhow!("the query ends where {want} is expected"),
            Some(Tok::Word(w) | Tok::Name(w)) => w.clone(),
            Some(Tok::Text(w)) => format!("'{w}'"),
            Some(Tok::Num(v)) => match v {
                Val::Int(x) => x.to_string(),
                Val::Real(x) => x.to_string(),
                _ => String::new(),
            },
            Some(Tok::Sym(y)) => y.to_string(),
        };
        let lacks = match here.to_ascii_lowercase().as_str() {
            "or" => "OR is not supported (IN lists alternatives of one column; otherwise ask twice)",
            "join" | "inner" | "left" | "right" | "full" | "cross" | "natural" => "joins are not supported: a query reads one table",
            "having" => "HAVING is not supported: filter the result",
            "union" | "intersect" | "except" => "set operations (UNION, INTERSECT, EXCEPT) are not supported",
            "offset" | "fetch" => "OFFSET / FETCH are not supported: LIMIT only",
            "over" | "window" => "window functions are not supported",
            "case" => "CASE is not supported",
            "exists" => "subqueries are not supported",
            "nulls" => "NULLS FIRST / LAST is not supported: a missing value sorts first, last with DESC",
            "glob" | "regexp" | "ilike" | "similar" => "only LIKE matches patterns",
            "collate" | "escape" => "COLLATE / ESCAPE are not supported",
            "distinct" => "DISTINCT is not supported: GROUP BY the columns",
            "+" | "-" | "/" | "%" | "*" | "||" => "arithmetic is not supported: columns and aggregates of columns only",
            "." => "names qualified by a table are not supported: a query reads one table",
            _ => return anyhow!("{want} expected at {here}"),
        };
        anyhow!("{lacks}")
    }
    fn name(&mut self, want: &str) -> Result<String> {
        match self.peek() {
            Some(Tok::Word(w)) if CLAUSES.iter().all(|c| !w.eq_ignore_ascii_case(c)) => Ok(w.clone()),
            Some(Tok::Name(w)) => Ok(w.clone()),
            _ => Err(self.stop(want)),
        }
        .inspect(|_| self.i += 1)
    }
    /// a, b, c
    fn list<T>(&mut self, mut f: impl FnMut(&mut Cur) -> Result<T>) -> Result<Vec<T>> {
        let mut v = vec![f(self)?];
        while self.eat(",") {
            v.push(f(self)?);
        }
        Ok(v)
    }
    fn value(&mut self) -> Result<Val<'static>> {
        let neg = self.is(0, "-") && matches!(self.t.get(self.i + 1), Some(Tok::Num(_)));
        self.i += neg as usize;
        let v = match self.peek() {
            Some(Tok::Text(s)) => Val::Text(s.as_str().into()),
            Some(Tok::Num(Val::Int(x))) => Val::Int(if neg { -x } else { *x }),
            Some(Tok::Num(Val::Real(x))) => Val::Real(if neg { -x } else { *x }),
            Some(Tok::Sym("(")) if self.is(1, "select") => bail!("subqueries are not supported"),
            Some(Tok::Word(w) | Tok::Name(w)) if CLAUSES.iter().all(|c| !w.eq_ignore_ascii_case(c)) => bail!("a condition compares a column with a value; text is written in single quotes: '{w}'"),
            _ => return Err(self.stop("a value")),
        };
        self.i += 1;
        Ok(v)
    }
}

/// How a query refers to a column of the result or to an aggregate
struct Expr {
    item: Item,
    name: String,
}

fn col(v: &View, name: &str) -> Result<usize> {
    v.cols.iter().position(|c| c.name.eq_ignore_ascii_case(name)).ok_or_else(|| {
        let hint = if ["region", "gene"].iter().any(|x| x.eq_ignore_ascii_case(name)) { " (region and gene are conditions of WHERE, not columns)" } else { "" };
        anyhow!("{} has no column {name}{hint}; its columns: {}", v.name, v.cols.iter().map(|c| c.name).collect::<Vec<_>>().join(", "))
    })
}

const AGGS: [(&str, Agg); 5] = [("count", Agg::Count), ("sum", Agg::Sum), ("min", Agg::Min), ("max", Agg::Max), ("avg", Agg::Avg)];

/// a column or an aggregate
fn expr(c: &mut Cur, v: &View) -> Result<Expr> {
    if c.is(1, "(") {
        let f = c.name("a column")?;
        let Some(&(word, agg)) = AGGS.iter().find(|a| a.0.eq_ignore_ascii_case(&f)) else { bail!("function {f} is not supported (only count, sum, min, max, avg)") };
        c.need("(")?;
        if c.is(0, "distinct") {
            bail!("{word}(DISTINCT ...) is not supported: GROUP BY the column and count the rows");
        }
        if c.eat("*") {
            if agg != Agg::Count {
                bail!("{word}(*): only count takes *");
            }
            c.need(")")?;
            return Ok(Expr { item: Item::Agg(agg, None), name: "count(*)".into() });
        }
        let i = col(v, &c.name("a column")?)?;
        c.need(")")?;
        if matches!(agg, Agg::Sum | Agg::Avg) && v.cols[i].kind == Kind::Text {
            bail!("{word}({}): the column is text", v.cols[i].name);
        }
        return Ok(Expr { item: Item::Agg(agg, Some(i)), name: format!("{word}({})", v.cols[i].name) });
    }
    if c.is(0, "distinct") || c.is(0, "case") || c.is(0, "exists") {
        return Err(c.stop("a column"));
    }
    if matches!(c.peek(), Some(Tok::Text(_) | Tok::Num(_))) {
        bail!("constants are not supported: columns and aggregates of columns only");
    }
    let i = col(v, &c.name("a column")?)?;
    Ok(Expr { item: Item::Col(i), name: v.cols[i].name.into() })
}

/// SELECT: `*`, or columns and aggregates with their names
fn selected(c: &mut Cur, v: &View) -> Result<Vec<Expr>> {
    let all = || v.cols.iter().enumerate().map(|(i, x)| Expr { item: Item::Col(i), name: x.name.into() }).collect::<Vec<_>>();
    let parts = c.list(|c| {
        if c.eat("*") {
            return Ok(all());
        }
        let mut e = expr(c, v)?;
        if c.eat("as") || matches!(c.peek(), Some(Tok::Name(_))) || matches!(c.peek(), Some(Tok::Word(w)) if CLAUSES.iter().all(|x| !w.eq_ignore_ascii_case(x)) && !w.eq_ignore_ascii_case("over")) {
            e.name = c.name("a name")?;
        }
        Ok(vec![e])
    })?;
    Ok(parts.into_iter().flatten().collect())
}

/// One condition of WHERE, into the conditions on columns or on places
fn condition(c: &mut Cur, v: &View, conds: &mut Vec<Cond>, near: &mut Vec<Near>) -> Result<()> {
    if c.is(0, "(") || c.is(0, "not") {
        bail!("WHERE is a list of conditions joined by AND: no parentheses, and NOT only before IN, BETWEEN and LIKE");
    }
    if c.is(1, "(") {
        bail!("functions are not supported in WHERE");
    }
    let name = c.name("a condition")?;
    let place = |x: &str| name.eq_ignore_ascii_case(x) && v.table != Table::Samples;
    let is = c.is(0, "=") || c.is(0, "==") || c.is(0, "in");
    if place("region") || place("gene") && (is || !v.cols.iter().any(|x| x.name == "gene")) {
        if !is {
            bail!("{name} takes = or IN");
        }
        let texts: Vec<String> = equal_to(c)?.into_iter().map(|x| x.text().map(String::from).ok_or_else(|| anyhow!("{name}: text in single quotes expected"))).collect::<Result<_>>()?;
        near.push(if place("gene") { Near::Genes(texts) } else { Near::Regions(texts.iter().map(|t| query::parse(t)).collect::<Result<_>>()?) });
        return Ok(());
    }
    let i = col(v, &name)?;
    if c.eat("is") {
        let not = c.eat("not");
        c.need("null")?;
        conds.push(Cond { col: i, not, test: Test::IsNull });
        return Ok(());
    }
    let not = c.eat("not");
    let test = if c.is(0, "in") {
        Test::In(equal_to(c)?)
    } else if c.eat("between") {
        let a = c.value()?;
        c.need("and")?;
        Test::Between(a, c.value()?)
    } else if c.eat("like") {
        match c.value()? {
            Val::Text(p) => Test::Like(p.into()),
            _ => bail!("LIKE takes text"),
        }
    } else if not {
        return Err(c.stop("IN, BETWEEN or LIKE"));
    } else {
        const OPS: [(&str, Op); 8] = [("=", Op::Eq), ("==", Op::Eq), ("!=", Op::Ne), ("<>", Op::Ne), ("<=", Op::Le), (">=", Op::Ge), ("<", Op::Lt), (">", Op::Gt)];
        let Some(o) = OPS.iter().find(|o| c.is(0, o.0)) else { return Err(c.stop("a comparison")) };
        c.i += 1;
        Test::Cmp(o.1, c.value()?)
    };
    let text = v.cols[i].kind == Kind::Text;
    let vals: Vec<&Val> = match &test {
        Test::Cmp(_, a) => vec![a],
        Test::In(a) => a.iter().collect(),
        Test::Between(a, b) => vec![a, b],
        Test::Like(_) if !text => bail!("{}: LIKE is for text, the column is a number", v.cols[i].name),
        Test::Like(_) | Test::IsNull => vec![],
    };
    if vals.iter().any(|x| x.text().is_some() != text) {
        bail!("{} is {}", v.cols[i].name, if text { "text: compare it with text in single quotes" } else { "a number: compare it with a number" });
    }
    conds.push(Cond { col: i, not, test });
    Ok(())
}

/// `= value` or `IN (value, ...)`
fn equal_to(c: &mut Cur) -> Result<Vec<Val<'static>>> {
    if c.eat("=") || c.eat("==") {
        return Ok(vec![c.value()?]);
    }
    c.need("in")?;
    c.need("(")?;
    if c.is(0, "select") {
        bail!("subqueries are not supported");
    }
    let v = c.list(Cur::value)?;
    c.need(")")?;
    Ok(v)
}

/// The query of a text, checked against the tables
pub fn parse(text: &str) -> Result<Query> {
    let mut c = Cur { t: tokens(text)?, i: 0 };
    if !c.eat("select") {
        bail!("a query starts with SELECT; nothing else is supported");
    }
    // the table comes after the columns that need it
    let mut depth = 0;
    let from = (c.i..c.t.len()).find(|&i| {
        depth += match &c.t[i] {
            Tok::Sym("(") => 1,
            Tok::Sym(")") => -1,
            _ => 0,
        };
        depth == 0 && matches!(&c.t[i], Tok::Word(w) if w.eq_ignore_ascii_case("from"))
    });
    let start = c.i;
    c.i = from.ok_or_else(|| anyhow!("no FROM; tables: {}", names()))? + 1;
    if c.is(0, "(") {
        bail!("subqueries are not supported");
    }
    let t = c.name("a table")?;
    let v = VIEWS.iter().find(|v| v.name.eq_ignore_ascii_case(&t)).ok_or_else(|| anyhow!("no table {t}; tables: {}", names()))?;
    if c.is(0, ",") {
        bail!("joins are not supported: a query reads one table");
    }
    if c.is(0, "as") || matches!(c.peek(), Some(Tok::Word(w)) if CLAUSES.iter().all(|x| !w.eq_ignore_ascii_case(x))) {
        bail!("another name for a table is not supported");
    }
    let after = c.i;
    c.i = start;
    let shown = selected(&mut c, v)?;
    if !c.is(0, "from") {
        return Err(c.stop("FROM"));
    }
    c.i = after;

    let (mut conds, mut near, mut group, mut order, mut limit) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), None);
    if c.eat("where") {
        condition(&mut c, v, &mut conds, &mut near)?;
        while c.eat("and") {
            condition(&mut c, v, &mut conds, &mut near)?;
        }
    }
    if c.eat("group") {
        c.need("by")?;
        group = c.list(|c| if c.is(1, "(") { bail!("GROUP BY takes columns") } else { col(v, &c.name("a column")?) })?;
    }
    let mut items: Vec<Item> = shown.iter().map(|e| e.item).collect();
    if c.eat("order") {
        c.need("by")?;
        order = c.list(|c| {
            // a place in the result, a name of it, or anything SELECT takes (then a hidden column)
            let named = |w: &str| shown.iter().position(|e| e.name.eq_ignore_ascii_case(w));
            let k = match c.peek() {
                Some(Tok::Num(Val::Int(n))) if (1..=shown.len() as i64).contains(n) => Some(*n as usize - 1),
                Some(Tok::Num(_)) => bail!("ORDER BY: the result has columns 1 to {}", shown.len()),
                Some(Tok::Word(w) | Tok::Name(w)) if !c.is(1, "(") => named(w),
                _ => None,
            };
            let k = match k {
                Some(k) => {
                    c.i += 1;
                    k
                }
                None => {
                    let e = expr(c, v)?;
                    items.iter().position(|x| *x == e.item).unwrap_or_else(|| {
                        items.push(e.item);
                        items.len() - 1
                    })
                }
            };
            let desc = c.eat("desc");
            if !desc {
                c.eat("asc");
            }
            Ok((k, desc))
        })?;
    }
    if c.eat("limit") {
        limit = match c.peek() {
            Some(Tok::Num(Val::Int(n))) => Some(*n as usize),
            _ => bail!("LIMIT takes a whole number"),
        };
        c.i += 1;
        if c.is(0, ",") {
            bail!("OFFSET is not supported: LIMIT takes one number");
        }
    }
    c.eat(";");
    if c.peek().is_some() {
        return Err(c.stop("the end of the query, or the next of WHERE, GROUP BY, ORDER BY, LIMIT (in this order),"));
    }
    let q = Query { view: v, names: shown.into_iter().map(|e| e.name).collect(), items, conds, near, group, order, limit };
    if q.grouped() {
        if let Some(i) = q.items.iter().find_map(|x| matches!(x, Item::Col(i) if !q.group.contains(i)).then_some(x)) {
            let Item::Col(i) = i else { unreachable!("found as a column") };
            bail!("{} is neither in GROUP BY nor in an aggregate", v.cols[*i].name);
        }
    }
    Ok(q)
}

fn names() -> String {
    VIEWS.iter().map(|v| v.name).collect::<Vec<_>>().join(", ")
}

impl Query {
    /// rows are groups, not records
    pub fn grouped(&self) -> bool {
        !self.group.is_empty() || self.items.iter().any(|x| matches!(x, Item::Agg(..)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accepts() {
        let q = parse("select sample, SUM(reads) AS n from Junctions where region in ('chr1:1,001-2000', '2:5') and gene = 'Ttn' and start >= -5 and sample not like 'a''%' group by sample order by n desc, max(\"end\") limit 3;").unwrap();
        assert_eq!((q.view.table, q.names.join(" "), q.group.len(), q.limit), (Table::Junctions, "sample n".to_string(), 1, Some(3)));
        assert_eq!((q.items.len(), &q.order), (3, &vec![(1, true), (2, false)]));
        assert_eq!(q.near.len(), 2);
        assert_eq!(q.conds[1], Cond { col: 0, not: true, test: Test::Like("a'%".into()) });
        assert_eq!(parse("SELECT * FROM depth").unwrap().names.len(), q_cols("depth"));
        // of an annotation table `gene` is a column too
        let q = parse("SELECT transcript FROM transcripts WHERE gene LIKE 'Rbm%' AND gene = 'Rbm20' AND cds_start IS NOT NULL").unwrap();
        assert_eq!((q.conds.len(), q.near.len()), (2, 1));
    }

    fn q_cols(t: &str) -> usize {
        VIEWS.iter().find(|v| v.name == t).unwrap().cols.len()
    }

    #[test]
    fn refuses_by_name() {
        for (t, why) in [
            ("DELETE FROM reads", "SELECT"),
            ("SELECT * FROM junction", "junctions"),
            ("SELECT nreads FROM junctions", "sample, chrom, start, end, strand, reads"),
            ("SELECT gene FROM junctions", "conditions of WHERE"),
            ("SELECT * FROM reads r", "another name"),
            ("SELECT * FROM reads JOIN genes ON 1", "joins"),
            ("SELECT * FROM reads, genes", "joins"),
            ("SELECT * FROM (SELECT * FROM reads)", "subqueries"),
            ("SELECT * FROM reads WHERE sample IN (SELECT sample FROM samples)", "subqueries"),
            ("SELECT * FROM reads WHERE start = 1 OR start = 2", "OR is not"),
            ("SELECT * FROM reads WHERE (start = 1)", "parentheses"),
            ("SELECT * FROM reads WHERE start = '1'", "a number"),
            ("SELECT * FROM reads WHERE chrom = chr1", "'chr1'"),
            ("SELECT * FROM reads WHERE region > 'chr1:1'", "= or IN"),
            ("SELECT * FROM reads WHERE region = 'chr1'", "chrom:start-end"),
            ("SELECT * FROM samples WHERE region = 'chr1:1'", "no column region"),
            ("SELECT DISTINCT chrom FROM reads", "GROUP BY"),
            ("SELECT count(DISTINCT chrom) FROM reads", "DISTINCT"),
            ("SELECT end - start FROM reads", "arithmetic"),
            ("SELECT round(reads) FROM reads", "function round"),
            ("SELECT sum(chrom) FROM reads", "text"),
            ("SELECT chrom, count(*) FROM reads", "neither in GROUP BY"),
            ("SELECT chrom, count(*) FROM reads GROUP BY chrom HAVING count(*) > 1", "HAVING"),
            ("SELECT * FROM reads LIMIT 5 OFFSET 5", "OFFSET"),
            ("SELECT * FROM reads LIMIT 5 ORDER BY start", "in this order"),
            ("SELECT * FROM reads WHERE sample = 'x", "closing"),
            ("SELECT", "FROM"),
        ] {
            let e = parse(t).unwrap_err().to_string();
            assert!(e.contains(why), "{t}: {e}");
        }
    }
}
