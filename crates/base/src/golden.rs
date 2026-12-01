// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The bundled answer key (`tests/golden`, described in its README): its cases, their calls,
//! and the comparison of what the port returns with what the original returned. The
//! comparison is of text, and the text holds every bit of every number.
use crate::table::Table;
use crate::value::{Frame, Outcome};
use std::collections::HashSet;
use std::path::PathBuf;

pub fn root() -> PathBuf { PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/golden")) }

pub struct Case {
    pub name: String,
    pub dir: PathBuf,
}
/// One line of `calls.tsv`: the name of the call, the R function, the seed set before it
/// (`set.seed`), and its arguments (`name=value;name=value`).
#[derive(Clone, Debug)]
pub struct Call {
    pub name: String,
    pub function: String,
    pub seed: Option<u32>,
    pub args: Vec<(String, String)>,
}
impl Call {
    pub fn arg(&self, name: &str) -> Option<&str> { self.args.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str()) }
}

/// The cases whose name starts with `prefix`, in the order of their names.
pub fn cases(prefix: &str) -> Vec<Case> {
    let mut v: Vec<Case> = std::fs::read_dir(root()).expect("tests/golden").filter_map(|e| e.ok())
        .filter(|e| e.path().join("calls.tsv").exists())
        .map(|e| Case { name: e.file_name().to_string_lossy().into_owned(), dir: e.path() })
        .filter(|c| c.name.starts_with(prefix)).collect();
    v.sort_by(|a, b| a.name.cmp(&b.name));
    v
}

impl Case {
    pub fn calls(&self) -> Vec<Call> {
        let t = Table::read(&self.dir.join("calls.tsv")).expect("calls.tsv");
        (0..t.nrow()).map(|i| Call {
            name: t.col("call").unwrap()[i].clone(),
            function: t.col("fn").unwrap()[i].clone(),
            seed: t.col("seed").and_then(|c| c[i].parse().ok()),
            args: t.col("args").map(|c| c[i].split(';').filter(|s| !s.is_empty())
                .map(|kv| { let (k, v) = kv.split_once('=').unwrap_or((kv, "")); (k.to_string(), v.to_string()) }).collect()).unwrap_or_default(),
        }).collect()
    }
    /// The lines of `expected/<call>.txt`.
    pub fn expected(&self, call: &str) -> Vec<String> {
        std::fs::read_to_string(self.dir.join("expected").join(format!("{call}.txt"))).unwrap_or_default().lines().map(|s| s.to_string()).collect()
    }
    pub fn table(&self, file: &str) -> Table { Table::read(&self.dir.join(file)).unwrap_or_else(|e| panic!("{e}")) }
    /// An input table with the types the original saw: the columns listed in
    /// `expected/input.<file>.txt` are numeric.
    pub fn frame(&self, file: &str) -> Frame {
        let doubles: HashSet<String> = std::fs::read_to_string(self.dir.join("expected").join(format!("input.{file}.txt"))).unwrap_or_default()
            .lines().filter_map(|l| l.strip_prefix("input$")).filter_map(|l| l.split(' ').next()).map(|s| s.to_string()).collect();
        self.table(file).typed(&doubles)
    }
}

#[derive(Default)]
pub struct Report {
    pub identical: usize,
    pub different: Vec<String>,
    pub not_ported: Vec<String>,
}

/// Run every call of the cases starting with `prefix` through `port` and compare. `port`
/// returns None for a call it does not implement yet. Set GOLDEN_ONLY to a part of a case
/// name to run only those cases, GOLDEN_VERBOSE=1 to see every differing line.
pub fn run(prefix: &str, port: &dyn Fn(&Case, &Call) -> Option<Outcome>) -> Report {
    run_lines(prefix, &|case, call| port(case, call).map(|o| o.lines(&call.name)))
}

/// The same for a call whose expected file holds more than one value (the LD matrix and,
/// on a second line, its names): `port` returns the lines themselves.
pub fn run_lines(prefix: &str, port: &dyn Fn(&Case, &Call) -> Option<Vec<String>>) -> Report {
    let only = std::env::var("GOLDEN_ONLY").ok();
    let verbose = std::env::var("GOLDEN_VERBOSE").is_ok();
    let mut rep = Report::default();
    for case in cases(prefix) {
        if let Some(o) = &only { if !case.name.contains(o.as_str()) { continue; } }
        for call in case.calls() {
            let id = format!("{}/{}", case.name, call.name);
            let got = match port(&case, &call) { Some(lines) => lines, None => { rep.not_ported.push(id); continue; } };
            let want = case.expected(&call.name);
            if got == want { rep.identical += 1; continue; }
            let mut msg = format!("{id} ({}): {} lines, expected {}", call.function, got.len(), want.len());
            let mut shown = 0;
            for i in 0..got.len().max(want.len()) {
                let (g, w) = (got.get(i).map(|s| s.as_str()).unwrap_or("<no line>"), want.get(i).map(|s| s.as_str()).unwrap_or("<no line>"));
                if g != w && (verbose || shown < 2) {
                    shown += 1;
                    msg.push_str(&format!("\n    line {}:\n      port     {}\n      original {}", i + 1, first_difference(g, w), cut(w)));
                }
            }
            rep.different.push(msg);
        }
    }
    eprintln!("answer key `{prefix}`: {} calls identical, {} different, {} not ported", rep.identical, rep.different.len(), rep.not_ported.len());
    for d in &rep.different { eprintln!("  DIFFERENT {d}"); }
    if !rep.not_ported.is_empty() { eprintln!("  not ported: {}", rep.not_ported.join(" ")); }
    rep
}
fn cut(s: &str) -> String { if s.len() > 300 { format!("{}...", &s[..s.char_indices().nth(300).map(|x| x.0).unwrap_or(s.len())]) } else { s.to_string() } }
/// The port's line, cut around the first field that differs from the original's.
fn first_difference(g: &str, w: &str) -> String {
    let (gf, wf): (Vec<&str>, Vec<&str>) = (g.split(' ').collect(), w.split(' ').collect());
    match gf.iter().zip(&wf).position(|(a, b)| a != b) {
        Some(i) if i > 0 => format!("{} ... field {}: {} (original {})", gf[0], i, gf[i], wf[i]),
        _ => cut(g),
    }
}
