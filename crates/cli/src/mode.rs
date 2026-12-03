// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The two modes of a command, and what the default mode needs on the command line. The exact
//! mode (`--exact`) is the originals as they are: `Fixes::none()`. The default mode is the
//! exact mode with the named changes of `mr_fixes`; `--without` switches some of them off.
//! Two of the changes are made here, and they are no corrections but the way the work is laid
//! out: `seed-per-pair` (every pair has a random stream of its own) and `pair-isolation` (a
//! pair, or an id of the clumping table, on which the original stops does not stop the
//! others). Both rest on one rule: a unit is run as the exact mode runs a table that holds
//! the rows of that unit and nothing else. Follows no original; the interface is
//! docs/INTERFACE.md, and the two changes are described in docs/notes/cli.md.
use crate::args::Args;
use crate::session::{Session, SOME_PAIRS_FAILED};
use crate::tables::{cell, fmt_text, write_cells, Raw};
use fast_base::{Frame, Value};
use mr_fixes::{Fix, Fixes, ALL, PAIR_ISOLATION, SEED_PER_PAIR};
use mr_plink::rnum::as_character;
use std::collections::{HashMap, HashSet};

/// The options every command takes for its mode.
pub const MODE_VALUES: [&str; 1] = ["without"];
pub const MODE_FLAGS: [&str; 1] = ["exact"];

/// The seed of the default mode when `--seed` is not given.
pub const DEFAULT_SEED: i32 = 1;

#[derive(Clone, Copy, Debug)]
pub struct Mode {
    pub exact: bool,
    pub fixes: Fixes,
}

/// Whether a change belongs to a command (`part` of the change names its commands).
/// `pair-isolation` is of every command that has units to keep apart.
fn concerns(fix: &Fix, command: &str) -> bool {
    if fix.part == "all" { return ["harmonise", "mr", "presso", "clump"].contains(&command); }
    fix.part.split(", ").any(|p| p == command)
}

impl Mode {
    /// The mode the options ask for; the log names it and the changes that are on.
    pub fn of(a: &Args, s: &mut Session, command: &str) -> Result<Mode, String> {
        let exact = a.flag("exact", false);
        if exact && a.has("without") { return Err("--without cannot be given with --exact: the exact mode has no change to switch off".into()); }
        let fixes = if exact { Fixes::none() } else { Fixes::all().without_names(a.get("without").unwrap_or(""))? };
        if exact {
            s.note("mode: exact (the originals as they are; no change is on)");
        } else {
            let names = |on: bool| -> String {
                let v: Vec<&str> = ALL.iter().filter(|f| concerns(f, command) && fixes.has(**f) == on).map(|f| f.name).collect();
                if v.is_empty() { "none".to_string() } else { v.join(", ") }
            };
            s.note(&format!("mode: default; changes of {command} that are on: {}; switched off: {}", names(true), names(false)));
        }
        Ok(Mode { exact, fixes })
    }
    pub fn seeded(&self) -> bool { self.fixes.has(SEED_PER_PAIR) }
    pub fn isolated(&self) -> bool { self.fixes.has(PAIR_ISOLATION) }
}

/// `mr_fast changes`: the names of the changes, the commands they belong to, and their line.
pub fn changes_text() -> String {
    let mut out = String::from("The changes of the default mode. --exact switches all of them off, --without NAME[,NAME...] some.\n\n");
    let (w, p) = (ALL.iter().map(|f| f.name.len()).max().unwrap_or(0), ALL.iter().map(|f| f.part.len()).max().unwrap_or(0));
    for f in ALL { out.push_str(&format!("{:w$}  {:p$}  {}\n", f.name, f.part, f.what)); }
    out
}

/// The seed of a pair (`seed-per-pair`): FNV-1a of 64 bits over the bytes of
/// `<seed>\t<id.exposure>\t<id.outcome>` (the seed in decimal, each id as it is written in
/// the file, without the quotes around it), the upper half folded onto the lower with
/// exclusive or, and the lowest 31 bits of that: a whole number from 0 to 2147483647, which
/// `set.seed()` takes. The ids are text, never a value read from the text, so that the seed
/// of a pair is the same in whatever file its rows stand. R treats no seed specially (0 is a
/// seed like any other), so none is left out.
pub fn pair_seed(seed: i32, id_exposure: &str, id_outcome: &str) -> i32 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in format!("{seed}\t{id_exposure}\t{id_outcome}").bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    (((h >> 32) ^ (h & 0xffff_ffff)) & 0x7fff_ffff) as i32
}

/// A value of an id column as `==` and `duplicated` compare it, and as R shows it: text, None
/// for a missing value.
pub fn key_at(v: &Value, i: usize) -> Option<String> {
    match v {
        Value::Str(x, _) => x[i].clone(),
        Value::Int(x, _) => x[i].map(|k| k.to_string()),
        Value::Lgl(x, _) => x[i].map(|b| if b { "TRUE".to_string() } else { "FALSE".to_string() }),
        Value::Dbl(x, _) => if x[i].is_nan() { None } else { Some(as_character(x[i])) },
        _ => None,
    }
}

/// The units of a table: the rows whose fields in the id columns `names` have the same text
/// (the text of the field as it is written, without the quotes around it), in the order of
/// their first row. Text, not the value R would read from it, because the type fread gives a
/// column depends on the other rows of the file, and a unit must not. A table without rows is
/// one unit whose ids are `NA`, so that the call is still made.
pub fn groups(raw: &Raw, names: &[&str]) -> Result<Vec<(Vec<String>, Vec<usize>)>, String> {
    let cols: Vec<&Vec<crate::tables::Cell>> = names.iter().map(|n| raw.col(n).ok_or_else(|| format!("the column {n} is needed"))).collect::<Result<_, _>>()?;
    let mut out: Vec<(Vec<String>, Vec<usize>)> = Vec::new();
    let mut place: HashMap<Vec<&str>, usize> = HashMap::new();
    for i in 0..raw.nrow() {
        let k: Vec<&str> = cols.iter().map(|c| c[i].text.as_str()).collect();
        let p = match place.get(&k) { Some(&p) => p, None => { out.push((k.iter().map(|t| t.to_string()).collect(), Vec::new())); place.insert(k, out.len() - 1); out.len() - 1 } };
        out[p].1.push(i);
    }
    if out.is_empty() { out.push((vec!["NA".to_string(); names.len()], Vec::new())); }
    Ok(out)
}

/// The rows `rows` of a table as text: a table of its own, which is then given its types as
/// if it had been read from a file that holds these rows alone.
pub fn raw_rows(raw: &Raw, rows: &[usize]) -> Raw {
    Raw { names: raw.names.clone(), cols: raw.cols.iter().map(|c| rows.iter().map(|&i| c[i].clone()).collect()).collect() }
}

/// The table of one unit: its rows read as a table of their own, so that every column has
/// the type it would have in a file of these rows alone. A unit without rows is the whole
/// (empty) table.
pub fn unit_table(raw: &Raw, whole: &Frame, rows: &[usize]) -> Frame {
    if rows.is_empty() { return whole.clone(); }
    raw_rows(raw, rows).typed(&crate::tables::DOUBLES)
}

/// An id as a field of the table of messages: its text as the file has it (`NA` without quotes).
pub fn id_field(id: &str) -> String { if id == "NA" { "NA".into() } else { fmt_text(id) } }

/// `work(i)` for every i below `n` on `workers` threads; the results in the order of i.
pub fn each<T: Send>(n: usize, workers: usize, work: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let workers = workers.min(n).max(1);
    if workers == 1 { return (0..n).map(work).collect(); }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut parts: Vec<Vec<(usize, T)>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers).map(|_| scope.spawn(|| {
            let mut mine = Vec::new();
            loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= n { break; }
                mine.push((i, work(i)));
            }
            mine
        })).collect();
        handles.into_iter().map(|h| h.join().expect("a thread of the units")).collect()
    });
    let mut all: Vec<(usize, T)> = parts.drain(..).flatten().collect();
    all.sort_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

/// How many units run side by side, and how many threads each may use itself.
pub fn share(threads: usize, plain: bool, units: usize) -> (usize, usize) {
    if plain { return (1, 1); }
    let workers = threads.min(units).max(1);
    (workers, (threads / workers).max(1))
}

/// The rows of a data frame as fields.
pub fn frame_rows(f: &Frame) -> (Vec<String>, Vec<Vec<String>>) {
    let names: Vec<String> = f.cols.iter().map(|(n, _)| n.clone()).collect();
    let rows = (0..f.nrow()).map(|r| f.cols.iter().map(|(_, v)| cell(v, r)).collect()).collect();
    (names, rows)
}

/// The tables of the units put one under the other. The columns are those of the units in
/// the order in which they first appear; a unit without a column has `NA` there. With
/// `seed-per-pair` a last column `seed` holds the seed of the pair of each row.
#[derive(Default)]
pub struct Stack {
    names: Vec<String>,
    place: HashMap<(String, usize), usize>,
    rows: Vec<Vec<String>>,
    seeds: Vec<Option<i32>>,
}
impl Stack {
    pub fn add(&mut self, names: &[String], rows: Vec<Vec<String>>, seed: Option<i32>) {
        // a name that a table has twice is two columns
        let mut seen: HashMap<&str, usize> = HashMap::new();
        let at: Vec<usize> = names.iter().map(|n| {
            let k = seen.entry(n.as_str()).or_insert(0);
            let key = (n.clone(), *k);
            *k += 1;
            match self.place.get(&key) { Some(&p) => p, None => { self.names.push(n.clone()); self.place.insert(key, self.names.len() - 1); self.names.len() - 1 } }
        }).collect();
        for row in rows {
            let mut full = vec!["NA".to_string(); self.names.len()];
            for (j, field) in row.into_iter().enumerate() { full[at[j]] = field; }
            self.rows.push(full);
            self.seeds.push(seed);
        }
    }
    pub fn nrow(&self) -> usize { self.rows.len() }
    /// A table without columns is an empty file, as in the exact mode.
    pub fn write(&self, s: &mut Session, path: &str, with_seed: bool) -> Result<(), String> {
        let k = self.names.len();
        let mut names = self.names.clone();
        let mut cols: Vec<Vec<String>> = (0..k).map(|j| self.rows.iter().map(|r| r.get(j).cloned().unwrap_or_else(|| "NA".into())).collect()).collect();
        if with_seed && k > 0 {
            names.push("seed".to_string());
            cols.push(self.seeds.iter().map(|x| x.map(|x| x.to_string()).unwrap_or_else(|| "NA".into())).collect());
        }
        write_cells(path, &names, &cols)?;
        s.wrote(path, self.rows.len());
        Ok(())
    }
}

/// What a unit said: a line of `PREFIX.messages.tsv`.
#[derive(Clone, Debug)]
pub struct Line {
    pub analysis: &'static str,
    pub kind: &'static str,
    pub text: String,
}
pub const ERROR: &str = "error";
pub const WARNING: &str = "warning";
pub const CHANGED: &str = "changed";

/// The messages of the units of a run (`pair-isolation`): `PREFIX.messages.tsv` holds one
/// line per message with the ids of its unit, and stderr and the log one line per distinct
/// text with the number of units that have it.
pub struct Messages {
    command: &'static str,
    /// The columns that name a unit, and what a unit is called in a sentence.
    id_names: Vec<&'static str>,
    unit_word: &'static str,
    units: usize,
    rows: Vec<Vec<String>>,
    /// (analysis, kind, text) in the order of first appearance, with the units that have it.
    counts: Vec<((&'static str, &'static str, String), usize, usize)>,
    place: HashMap<(&'static str, &'static str, String), usize>,
    failed: usize,
}
impl Messages {
    pub fn new(command: &'static str, id_names: &[&'static str], unit_word: &'static str) -> Messages {
        Messages { command, id_names: id_names.to_vec(), unit_word, units: 0, rows: Vec::new(), counts: Vec::new(), place: HashMap::new(), failed: 0 }
    }
    /// The lines of one unit, in the order in which they arose. `ids` are fields.
    pub fn unit(&mut self, ids: &[String], lines: &[Line]) {
        let unit = self.units;
        self.units += 1;
        if lines.iter().any(|l| l.kind == ERROR) { self.failed += 1; }
        for l in lines {
            let text = l.text.replace('\n', "\\n");
            let mut row = vec![self.command.to_string(), l.analysis.to_string()];
            row.extend(ids.iter().cloned());
            row.push(l.kind.to_string());
            row.push(fmt_text(&text));
            self.rows.push(row);
            let key = (l.analysis, l.kind, text);
            match self.place.get(&key) {
                // a unit that says the same twice is counted once
                Some(&p) => if self.counts[p].2 != unit { self.counts[p].1 += 1; self.counts[p].2 = unit; },
                None => { self.place.insert(key.clone(), self.counts.len()); self.counts.push((key, 1, unit)); }
            }
        }
    }
    /// Writes the table, says the counts, and raises the exit status when a unit stopped.
    pub fn finish(&self, s: &mut Session, out: &str) -> Result<(), String> {
        let mut names = vec!["command".to_string(), "analysis".to_string()];
        names.extend(self.id_names.iter().map(|n| n.to_string()));
        names.extend(["kind".to_string(), "text".to_string()]);
        let cols: Vec<Vec<String>> = (0..names.len()).map(|j| self.rows.iter().map(|r| r[j].clone()).collect()).collect();
        let path = format!("{out}.messages.tsv");
        write_cells(&path, &names, &cols)?;
        s.wrote(&path, self.rows.len());
        // One line per distinct text. Where a call has more than three texts of one kind (of one
        // change, for the kind `changed`) that differ only in what they name, one line stands for them.
        let group = |analysis: &'static str, kind: &'static str, text: &str| -> (&'static str, &'static str, String) {
            let name = if kind == CHANGED { text.split(':').next().unwrap_or("").to_string() } else { String::new() };
            (analysis, kind, name)
        };
        let mut texts: HashMap<(&'static str, &'static str, String), (usize, usize)> = HashMap::new();
        for ((analysis, kind, text), n, _) in &self.counts {
            let g = texts.entry(group(analysis, kind, text)).or_insert((0, 0));
            g.0 += 1;
            g.1 += n;
        }
        let mut said: HashSet<(&'static str, &'static str, String)> = HashSet::new();
        for ((analysis, kind, text), n, _) in &self.counts {
            let key = group(analysis, kind, text);
            let (distinct, lines) = texts[&key];
            if distinct <= 3 {
                s.say(&format!("{analysis}: {kind} in {n} of {} {}: {text}", self.units, self.unit_word));
            } else if said.insert(key) {
                s.say(&format!("{analysis}: {kind}: {distinct} different texts in {lines} lines of {path} ({} {}); the first: {text}", self.units, self.unit_word));
            }
        }
        if self.failed > 0 {
            s.say(&format!("{} of {} {} stopped in at least one call and have no rows there (see {path})", self.failed, self.units, self.unit_word));
            s.raise(SOME_PAIRS_FAILED);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The rule of the seed, against values computed by hand from the definition of FNV-1a
    /// (docs/INTERFACE.md gives the same examples).
    #[test]
    fn seed_of_a_pair() {
        // FNV-1a 64 of the empty text is its offset basis; of "a" it is af63dc4c8601ec8c
        let fold = |h: u64| (((h >> 32) ^ (h & 0xffff_ffff)) & 0x7fff_ffff) as i32;
        assert_eq!(fold(0xaf63_dc4c_8601_ec8c), ((0xaf63_dc4cu32 ^ 0x8601_ec8cu32) & 0x7fff_ffff) as i32);
        // step by step for the text "1\te\to"
        let mut h: u64 = 14695981039346656037;
        for b in [b'1', b'\t', b'e', b'\t', b'o'] { h = (h ^ b as u64).wrapping_mul(1099511628211); }
        assert_eq!(pair_seed(1, "e", "o"), fold(h));
        assert_eq!(pair_seed(1, "e1", "o1"), SEED_1_E1_O1);
        assert_eq!(pair_seed(42, "ieu-a-2", "ieu-a-7"), SEED_42_IEU);
        // the seed, the order of the ids and the ids themselves all matter
        let seeds = [pair_seed(1, "e1", "o1"), pair_seed(2, "e1", "o1"), pair_seed(1, "o1", "e1"), pair_seed(1, "e1", "o2"), pair_seed(1, "e2", "o1")];
        for i in 0..seeds.len() { for j in 0..i { assert_ne!(seeds[i], seeds[j]); } }
        for s in seeds { assert!(s >= 0); }
    }
    /// Computed outside this program (see docs/notes/cli.md for the few lines of R).
    const SEED_1_E1_O1: i32 = 2053281282;
    const SEED_42_IEU: i32 = 1621193833;

    #[test]
    fn stack_fills_missing_columns() {
        let mut st = Stack::default();
        let n = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        st.add(&n(&["a", "b"]), vec![n(&["1", "2"])], Some(5));
        st.add(&n(&["b", "c"]), vec![n(&["3", "4"])], Some(6));
        st.add(&[], Vec::new(), Some(7));
        assert_eq!(st.names, ["a", "b", "c"]);
        assert_eq!(st.rows[1], ["NA", "3", "4"]);
        assert_eq!(st.rows[0], ["1", "2"]);
        assert_eq!(st.seeds, [Some(5), Some(6)]);
    }

    #[test]
    fn units_run_in_order_on_any_number_of_threads() {
        for workers in [1, 3, 8] { assert_eq!(each(20, workers, &|i| i * i), (0..20).map(|i| i * i).collect::<Vec<_>>()); }
        assert_eq!(share(8, false, 3), (3, 2));
        assert_eq!(share(8, true, 3), (1, 1));
        assert_eq!(share(2, false, 100), (2, 1));
    }
}
