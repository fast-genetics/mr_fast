// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The comparison of what a command wrote with a file of the answer key (tests/golden/README.md,
//! `dump_lines` and `run_original` of validation/golden/lib.R): the tables are read back, and
//! every value is compared on its bits. The self-test and the tests of this crate use it.
//!
//! A line of the key is a name and the values of one column. The fields of the table are put
//! into that form twice: as they are written (text, integers, logical values), and with every
//! field read as a double and written with all its bits in hexadecimal, as the key writes a
//! double. The column is identical when one of the two is the line of the key. So a number is
//! identical only when the text in the table reads back to exactly the double R had.
use crate::session::Message;
use crate::tables::{parse_number, Cell, Raw};
use fast_base::hex;

/// What a run of a command left behind.
pub struct Ran {
    pub status: i32,
    pub messages: Vec<Message>,
    /// The value of `--out`.
    pub out: String,
}

/// A file of the key for one call: its warnings, the error if the original stopped, and the
/// lines of its value without the name of the call.
#[derive(Debug, Default)]
pub struct Key {
    pub warnings: Vec<String>,
    pub error: Option<String>,
    pub value: Vec<String>,
}

pub fn key(tag: &str, lines: &[String]) -> Result<Key, String> {
    let mut k = Key::default();
    for line in lines {
        let rest = line.strip_prefix(tag).ok_or_else(|| format!("a line of the key does not start with {tag}: {line}"))?;
        if let Some(w) = rest.strip_prefix(" WARNING ") { k.warnings.push(w.to_string()); }
        else if let Some(e) = rest.strip_prefix(" ERROR ") { k.error = Some(e.to_string()); }
        else { k.value.push(rest.to_string()); }
    }
    Ok(k)
}

fn one_line(s: &str) -> String { s.replace('\n', "\\n") }

/// The warnings on stderr are those of the key in their order, the error is the key's, and
/// the exit status says the same: 3 when the original stopped (2 when the message is the
/// port's own refusal), else `done`.
pub fn check_messages(k: &Key, ran: &Ran, done: i32) -> Result<(), String> {
    let warnings: Vec<String> = ran.messages.iter().filter_map(|m| match m { Message::Warning(w) => Some(one_line(w)), _ => None }).collect();
    let errors: Vec<String> = ran.messages.iter().filter_map(|m| match m { Message::Error(e) => Some(one_line(e)), _ => None }).collect();
    if warnings != k.warnings {
        let i = (0..warnings.len().max(k.warnings.len())).find(|&i| warnings.get(i) != k.warnings.get(i)).unwrap();
        return Err(format!("{} warnings, the key has {}; warning {}: {:?}, the key has {:?}", warnings.len(), k.warnings.len(), i + 1, warnings.get(i), k.warnings.get(i)));
    }
    let want: Vec<String> = k.error.iter().cloned().collect();
    if errors != want { return Err(format!("errors {errors:?}, the key has {want:?}")); }
    let status = match &k.error { Some(e) if e.starts_with("mr_fast:") => 2, Some(_) => 3, None => done };
    if ran.status != status { return Err(format!("exit status {}, expected {status}", ran.status)); }
    Ok(())
}

/// A field as the key shows the value: the text without its quotes.
fn shown(c: &Cell) -> String { if c.quoted { c.text.replace("\"\"", "\"") } else { c.text.clone() } }

/// Whether the fields are the values of a line of the key (`name` and the values, separated
/// by blanks): as text, or as doubles with all their bits.
pub fn same_values(line: &str, name: &str, fields: &[String]) -> bool {
    if line == format!("{name} {}", fields.join(" ")) { return true; }
    let bits: Option<Vec<String>> = fields.iter().map(|f| if f == "NA" { Some("NA".to_string()) } else { parse_number(f).map(hex) }).collect();
    bits.map(|b| line == format!("{name} {}", b.join(" "))).unwrap_or(false)
}

fn differs(what: &str, line: Option<&String>, name: &str, fields: &[String]) -> String {
    let cut = |s: String| if s.chars().count() > 200 { format!("{}...", s.chars().take(200).collect::<String>()) } else { s };
    format!("{what}: the table has {}, the key has {}", cut(format!("{name} {}", fields.join(" "))), cut(line.cloned().unwrap_or_else(|| "<no line>".into())))
}

fn exists(path: &str) -> bool { std::path::Path::new(path).exists() }
fn column(t: &Raw, name: &str) -> Result<Vec<String>, String> { t.col(name).map(|c| c.iter().map(shown).collect()).ok_or_else(|| format!("no column {name}")) }

/// The lines of the key against a list of (name, fields), one after the other.
fn same_lines(value: &[String], got: &[(String, Vec<String>)]) -> Result<(), String> {
    for (i, (name, fields)) in got.iter().enumerate() {
        if !value.get(i).map(|l| same_values(l, name, fields)).unwrap_or(false) { return Err(differs(&format!("line {}", i + 1), value.get(i), name, fields)); }
    }
    if value.len() != got.len() { return Err(format!("{} lines, the key has {}; the key goes on with {}", got.len(), value.len(), value[got.len()])); }
    Ok(())
}

/// A call whose value is a data frame, written to `path`: every column, in its order. An
/// error or NULL is no file, a data frame without columns an empty file.
pub fn frame(tag: &str, lines: &[String], path: &str, ran: &Ran) -> Result<(), String> {
    let k = key(tag, lines)?;
    check_messages(&k, ran, 0)?;
    frame_value(&k, path)
}

/// The same without the messages and the exit status (for a run of several calls).
pub fn frame_value(k: &Key, path: &str) -> Result<(), String> {
    if k.error.is_some() || k.value == [" NULL"] {
        return if exists(path) { Err(format!("{path} was written, but the original returned nothing")) } else { Ok(()) };
    }
    let t = Raw::read(path)?;
    if k.value == [" EMPTY"] { return if t.names.is_empty() { Ok(()) } else { Err("the key has a data frame without columns".into()) }; }
    let got: Vec<(String, Vec<String>)> = t.names.iter().zip(&t.cols).map(|(n, c)| (format!("${n}"), c.iter().map(shown).collect())).collect();
    same_lines(&k.value, &got)
}

/// The rows of a table that belong to one pair: those whose first columns are `ids`.
fn rows_of(t: &Raw, ids: &[(String, String)]) -> Result<Vec<usize>, String> {
    let cols: Vec<Vec<String>> = ids.iter().map(|(n, _)| column(t, n)).collect::<Result<_, _>>()?;
    Ok((0..t.nrow()).filter(|&r| ids.iter().zip(&cols).all(|((_, v), c)| c[r] == *v)).collect())
}

/// What `mr_presso` returned for the pair of row `pair` of `PREFIX.presso_global.tsv`, as
/// the lines of the key (without the name of the call).
fn presso_lines(out: &str, pair: usize) -> Result<Vec<(String, Vec<String>)>, String> {
    let (main, global, outliers) = (Raw::read(&format!("{out}.presso.tsv"))?, Raw::read(&format!("{out}.presso_global.tsv"))?, Raw::read(&format!("{out}.presso_outliers.tsv"))?);
    if pair >= global.nrow() { return Err(format!("{out}.presso_global.tsv has no row {}", pair + 1)); }
    let id_names: Vec<String> = global.names.iter().take_while(|n| *n != "Global Test RSSobs").cloned().collect();
    let ids: Vec<(String, String)> = id_names.iter().map(|n| Ok((n.clone(), column(&global, n)?[pair].clone()))).collect::<Result<_, String>>()?;
    let pick = |t: &Raw, name: &str, rows: &[usize]| -> Result<Vec<String>, String> { let c = column(t, name)?; Ok(rows.iter().map(|&r| c[r].clone()).collect()) };
    let mut got = Vec::new();
    let rows = rows_of(&main, &ids)?;
    for c in ["Exposure", "MR Analysis", "Causal Estimate", "Sd", "T-stat", "P-value"] { got.push((format!("$Main MR results${c}"), pick(&main, c, &rows)?)); }
    let g = |name: &str| pick(&global, name, &[pair]);
    got.push(("$MR-PRESSO results$Global Test$RSSobs".to_string(), g("Global Test RSSobs")?));
    got.push(("$MR-PRESSO results$Global Test$Pvalue".to_string(), g("Global Test Pvalue")?));
    let rows = rows_of(&outliers, &ids)?;
    if !rows.is_empty() {
        got.push(("$MR-PRESSO results$Outlier Test$.rownames".to_string(), pick(&outliers, "row", &rows)?));
        got.push(("$MR-PRESSO results$Outlier Test$RSSobs".to_string(), pick(&outliers, "RSSobs", &rows)?));
        got.push(("$MR-PRESSO results$Outlier Test$Pvalue".to_string(), pick(&outliers, "Pvalue", &rows)?));
    }
    let indices = g("Distortion Test Outliers Indices")?;
    if indices[0] != "NA" {
        got.push(("$MR-PRESSO results$Distortion Test$Outliers Indices".to_string(), indices[0].split(',').map(|s| s.to_string()).collect()));
        got.push(("$MR-PRESSO results$Distortion Test$Distortion Coefficient".to_string(), g("Distortion Test Distortion Coefficient")?));
        got.push(("$MR-PRESSO results$Distortion Test$Pvalue".to_string(), g("Distortion Test Pvalue")?));
    }
    Ok(got)
}

/// `mr_presso` on a table of one pair (`mr_fast presso` without `--run-mr-presso`). When the
/// original stopped, its message is in the column `message` and the exit status is 1.
pub fn presso(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let mut k = key(tag, lines)?;
    let error = k.error.take();
    check_messages(&k, ran, if error.is_some() { 1 } else { 0 })?;
    k.error = error;
    presso_pair(&k, &ran.out, 0)
}

/// The value of `mr_presso` for the pair of row `pair` of `PREFIX.presso_global.tsv`, or
/// the message it stopped with.
pub fn presso_pair(k: &Key, out: &str, pair: usize) -> Result<(), String> {
    let global = Raw::read(&format!("{out}.presso_global.tsv"))?;
    let message = column(&global, "message")?.get(pair).cloned().ok_or_else(|| format!("{out}.presso_global.tsv has no row {}", pair + 1))?;
    if let Some(error) = &k.error {
        if message != *error { return Err(format!("message {message:?}, the key has {error:?}")); }
        let ids: Vec<(String, String)> = global.names.iter().take_while(|n| *n != "Global Test RSSobs").map(|n| Ok((n.clone(), column(&global, n)?[pair].clone()))).collect::<Result<_, String>>()?;
        let main = Raw::read(&format!("{out}.presso.tsv"))?;
        return if rows_of(&main, &ids)?.is_empty() { Ok(()) } else { Err("rows in PREFIX.presso.tsv for a pair that stopped".into()) };
    }
    if message != "NA" { return Err(format!("message {message:?}, but the original returned a value")); }
    same_lines(&k.value, &presso_lines(out, pair)?)
}

/// `run_mr_presso` (`mr_fast presso --run-mr-presso`): a list with one result per pair.
pub fn presso_wrapper(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let k = key(tag, lines)?;
    check_messages(&k, ran, 0)?;
    if k.error.is_some() { return if exists(&format!("{}.presso.tsv", ran.out)) { Err("files were written, but the original stopped".into()) } else { Ok(()) }; }
    let pairs = Raw::read(&format!("{}.presso_global.tsv", ran.out))?.nrow();
    let mut got = Vec::new();
    for p in 0..pairs { got.extend(presso_lines(&ran.out, p)?.into_iter().map(|(n, f)| (format!("${}{n}", p + 1), f))); }
    if pairs == 0 { return if k.value == [" EMPTY"] { Ok(()) } else { Err("no pair in the tables".into()) }; }
    same_lines(&k.value, &got)
}

/// A multivariable function: the table `result`, the matrix `marginal_outcome`, and the data
/// and the two axis labels of every plot. The key also holds, for every plot, an empty theme
/// and the two labels "intercept" and "slope", which are the same for every call and are not
/// in the tables.
pub fn mv(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let k = key(tag, lines)?;
    check_messages(&k, ran, 0)?;
    let path = |s: &str| format!("{}.{s}.tsv", ran.out);
    if k.error.is_some() { return if exists(&path("mv")) { Err("files were written, but the original stopped".into()) } else { Ok(()) }; }
    let mut got: Vec<(String, Vec<String>)> = Vec::new();
    let t = Raw::read(&path("mv"))?;
    got.extend(t.names.iter().zip(&t.cols).map(|(n, c)| (format!("$result${n}"), c.iter().map(shown).collect())));
    if exists(&path("mv_marginal_outcome")) {
        let t = Raw::read(&path("mv_marginal_outcome"))?;
        let cols: Vec<&Vec<Cell>> = t.names.iter().zip(&t.cols).filter(|(n, _)| *n != "SNP").map(|(_, c)| c).collect();
        got.push((format!("$marginal_outcome [{}x{}]", t.nrow(), cols.len()), cols.iter().flat_map(|c| c.iter().map(shown)).collect()));
    }
    if exists(&path("mv_plots")) {
        let t = Raw::read(&path("mv_plots"))?;
        let plot = column(&t, "plot")?;
        let mut numbers: Vec<String> = Vec::new();
        for p in &plot { if !numbers.contains(p) { numbers.push(p.clone()); } }
        for number in numbers {
            let rows: Vec<usize> = (0..t.nrow()).filter(|&r| plot[r] == number).collect();
            let pick = |name: &str| -> Result<Vec<String>, String> { let c = column(&t, name)?; Ok(rows.iter().map(|&r| c[r].clone()).collect()) };
            let names = pick("SNP")?;
            if names.iter().any(|n| n != "NA") { got.push((format!("$plots${number}$data$.rownames"), names)); }
            got.push((format!("$plots${number}$data$outcome"), pick("outcome")?));
            got.push((format!("$plots${number}$data$exposure"), pick("exposure")?));
            got.push((format!("$plots${number}$theme"), vec!["EMPTY".to_string()]));
            got.push((format!("$plots${number}$labels$x"), vec![pick("x")?[0].clone()]));
            got.push((format!("$plots${number}$labels$y"), vec![pick("y")?[0].clone()]));
            got.push((format!("$plots${number}$labels$intercept"), vec!["intercept".to_string()]));
            got.push((format!("$plots${number}$labels$slope"), vec!["slope".to_string()]));
        }
    }
    same_lines(&k.value, &got)
}

/// `mv_harmonise_data` (`mr_fast mv --function mv_harmonise_data`): the list mvdat. The key
/// holds the three matrices each with the names of its rows and columns, the three vectors
/// of the outcome (NULL for one the original does not return), and the two tables.
pub fn mvdat(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let k = key(tag, lines)?;
    check_messages(&k, ran, 0)?;
    let path = |s: &str| format!("{}.mvdat_{s}.tsv", ran.out);
    if k.error.is_some() { return if exists(&path("exposures")) { Err("files were written, but the original stopped".into()) } else { Ok(()) }; }
    let (e, o) = (Raw::read(&path("exposures"))?, Raw::read(&path("outcome"))?);
    let n = o.nrow();
    if n == 0 || e.nrow() % n != 0 { return Err(format!("{} rows of exposures for {n} variants", e.nrow())); }
    let cols = e.nrow() / n;
    let (snp, ids) = (column(&e, "SNP")?, column(&e, "id.exposure")?);
    let mut got: Vec<(String, Vec<String>)> = Vec::new();
    for (name, col) in [("exposure_beta", "beta.exposure"), ("exposure_pval", "pval.exposure"), ("exposure_se", "se.exposure")] {
        got.push((format!("${name} [{n}x{cols}]"), column(&e, col)?));
        got.push((format!("${name}.rownames"), snp[..n].to_vec()));
        got.push((format!("${name}.colnames"), (0..cols).map(|j| ids[j * n].clone()).collect()));
    }
    for (name, col) in [("outcome_beta", "beta.outcome"), ("outcome_pval", "pval.outcome"), ("outcome_se", "se.outcome")] {
        got.push((format!("${name}"), column(&o, col).unwrap_or_else(|_| vec!["NULL".to_string()])));
    }
    for (table, file) in [("expname", "expname"), ("outname", "outname")] {
        let t = Raw::read(&path(file))?;
        got.extend(t.names.iter().zip(&t.cols).map(|(c, v)| (format!("${table}${c}"), v.iter().map(shown).collect())));
    }
    same_lines(&k.value, &got)
}

/// `ld_clump_local`: the key holds the column `rsid` of the rows it returned.
pub fn clump(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let k = key(tag, lines)?;
    check_messages(&k, ran, 0)?;
    let path = format!("{}.clumped.tsv", ran.out);
    if k.error.is_some() { return if exists(&path) { Err(format!("{path} was written, but the original stopped")) } else { Ok(()) }; }
    let t = Raw::read(&path)?;
    same_lines(&k.value, &[(String::new(), column(&t, "rsid")?)])
}

/// `ld_matrix_local`: the matrix, and on a second line of the key (`<call>_names`) the names
/// of its rows, which are also those of its columns.
pub fn ld(tag: &str, lines: &[String], ran: &Ran) -> Result<(), String> {
    let names_tag = format!("{tag}_names");
    let (names, rest): (Vec<String>, Vec<String>) = lines.iter().cloned().partition(|l| l.starts_with(&format!("{names_tag} ")));
    let k = key(tag, &rest)?;
    check_messages(&k, ran, 0)?;
    let path = format!("{}.ld.tsv", ran.out);
    if k.error.is_some() { return if exists(&path) { Err(format!("{path} was written, but the original stopped")) } else { Ok(()) }; }
    let t = Raw::read(&path)?;
    let m = t.nrow();
    if t.names.len() != m + 1 { return Err(format!("{path}: {m} rows and {} columns", t.names.len())); }
    let rows = column(&t, "variant")?;
    if rows[..] != t.names[1..] { return Err(format!("{path}: the names of the rows are not those of the columns")); }
    same_lines(&k.value, &[(format!(" [{m}x{m}]"), t.cols[1..].iter().flat_map(|c| c.iter().map(shown)).collect())])?;
    if names != [format!("{names_tag} {}", rows.join(" "))] { return Err(format!("names {rows:?}, the key has {names:?}")); }
    Ok(())
}
