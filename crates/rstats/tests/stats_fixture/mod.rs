// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Reader of the fixtures made by tests/fixtures/stats_lib.R (the format is described there)
//! and the comparison of what the port returns with what R returned. The comparison is of
//! text, and the text holds every bit of every number.
#![allow(dead_code)]
use mr_base::{hex, NA_REAL};
use mr_rstats::linalg::Matrix;
use std::collections::HashMap;
use std::rc::Rc;

/// The double a C99 hexadecimal text stands for (as `sprintf("%a")` of R writes it).
pub fn parse_hex(s: &str) -> f64 {
    match s {
        "NA" => return NA_REAL,
        "NaN" => return f64::NAN,
        "Inf" => return f64::INFINITY,
        "-Inf" => return f64::NEG_INFINITY,
        _ => {}
    }
    let (neg, body) = match s.strip_prefix('-') { Some(b) => (true, b), None => (false, s) };
    let body = body.strip_prefix("0x").unwrap_or_else(|| panic!("not a hexadecimal number: {s}"));
    let (mant, exp) = body.split_once('p').unwrap_or_else(|| panic!("not a hexadecimal number: {s}"));
    let exp: i32 = exp.parse().unwrap();
    let (int, frac) = mant.split_once('.').unwrap_or((mant, ""));
    let m = u64::from_str_radix(&format!("{int}{frac}"), 16).unwrap();
    assert!(m < 1 << 53, "too many digits: {s}");
    let e = exp - 4 * frac.len() as i32;
    let pow2 = |k: i32| f64::from_bits(((1023 + k) as u64) << 52);
    let mut v = m as f64;
    // two exact steps, so that a subnormal result is reached from a normal number
    let e1 = e.clamp(-1000, 960);
    v *= pow2(e1);
    v *= pow2(e - e1);
    if neg { -v } else { v }
}

/// The generator of stats_lib.R (`gen`): identical bits on both sides.
pub fn lehmer(seed: u64, n: usize) -> Vec<f64> {
    let mut s = seed;
    (0..n).map(|_| { s = (16807 * s) % 2147483647; s as f64 }).collect()
}
pub fn gen(kind: &str, seed: u64, n: usize) -> Vec<f64> {
    let m = 2147483647.0f64;
    let u: Vec<f64> = lehmer(seed, n).into_iter().map(|x| x / m).collect();
    let pow2 = |k: f64| f64::from_bits(((1023 + k as i64) as u64) << 52);
    match kind {
        "unif" => u,
        "sym" => u.iter().map(|&x| x - 0.5).collect(),
        "bell" => {
            let v: Vec<f64> = lehmer(seed + 1000003, 3 * n).into_iter().map(|x| x / m).collect();
            (0..n).map(|i| (u[i] + v[3 * i] + v[3 * i + 1] + v[3 * i + 2]) - 2.0).collect()
        }
        "wide" => {
            let k = lehmer(seed + 7919, n);
            (0..n).map(|i| (u[i] - 0.5) * pow2((k[i] / m * 1993.0).floor() - 996.0)).collect()
        }
        "mid" => {
            let k = lehmer(seed + 7919, n);
            (0..n).map(|i| (u[i] - 0.5) * pow2((k[i] / m * 81.0).floor() - 40.0)).collect()
        }
        "ties" => u.iter().map(|&x| (x * 7.0).floor() / 4.0).collect(),
        "pos" => u.iter().map(|&x| x + 0.015625).collect(),
        "wwide" => {
            let k = lehmer(seed + 7919, n);
            (0..n).map(|i| ((u[i] - 0.5) * pow2((k[i] / m * 81.0).floor() - 40.0)).abs() + pow2(-45.0)).collect()
        }
        "wzero" => u.iter().enumerate().map(|(i, &x)| if i % 3 == 0 { 0.0 } else { x + 0.015625 }).collect(),
        _ => panic!("unknown kind {kind}"),
    }
}

pub struct Input { pub dims: Option<Vec<usize>>, pub v: Vec<f64> }
/// One call of a fixture: the function, its arguments, the inputs of its CASE (shared by the
/// calls of that CASE) and the lines R gave.
pub struct Case {
    pub id: String,
    pub func: String,
    pub args: HashMap<String, String>,
    pub inputs: Rc<HashMap<String, Input>>,
    pub expected: Vec<String>,
}
impl Case {
    pub fn arg(&self, k: &str) -> Option<&str> { self.args.get(k).map(|s| s.as_str()) }
    pub fn arg_usize(&self, k: &str) -> Option<usize> { self.arg(k).map(|s| s.parse().unwrap()) }
    pub fn arg_f64(&self, k: &str) -> Option<f64> { self.arg(k).map(parse_hex) }
    pub fn flag(&self, k: &str) -> bool { self.arg(k) == Some("TRUE") }
    pub fn has(&self, k: &str) -> bool { self.inputs.contains_key(k) }
    pub fn vec(&self, k: &str) -> &[f64] { &self.inputs.get(k).unwrap_or_else(|| panic!("case {}: no input {k}", self.id)).v }
    pub fn mat(&self, k: &str) -> Matrix {
        let i = self.inputs.get(k).unwrap_or_else(|| panic!("case {}: no input {k}", self.id));
        match &i.dims { Some(d) => Matrix::new(d[0], d[1], i.v.clone()), None => Matrix::col_vector(&i.v) }
    }
}

/// The lines the port produces for a case, in the form of the fixture.
pub struct Out { pub lines: Vec<String>, limit: usize, stride: usize }
impl Out {
    fn join(&self, cells: Vec<String>, name: &str, dims: Option<&[usize]>) -> String {
        let n = cells.len();
        if n > self.limit {
            let mut keep: Vec<usize> = (0..n).step_by(self.stride).collect();
            if *keep.last().unwrap() != n - 1 { keep.push(n - 1); }
            format!("{name} THIN {n} {}", keep.iter().map(|&i| cells[i].clone()).collect::<Vec<_>>().join(" "))
        } else {
            let d = dims.map(|d| format!(" [{}]", d.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("x"))).unwrap_or_default();
            format!("{name}{d} {}", cells.join(" "))
        }
    }
    pub fn warn(&mut self, m: &str) { self.lines.push(format!("WARNING {}", m.replace('\n', "\\n"))); }
    pub fn warns(&mut self, ms: &[String]) { for m in ms { self.warn(m); } }
    pub fn err(&mut self, m: &str) { self.lines.push(format!("ERROR {}", m.replace('\n', "\\n"))); }
    pub fn dbl(&mut self, name: &str, v: &[f64]) { let l = self.join(v.iter().map(|&x| hex(x)).collect(), name, None); self.lines.push(l); }
    pub fn num(&mut self, name: &str, v: f64) { self.dbl(name, &[v]); }
    pub fn mat(&mut self, name: &str, m: &Matrix) { let l = self.join(m.data.iter().map(|&x| hex(x)).collect(), name, Some(&[m.nrow, m.ncol])); self.lines.push(l); }
    pub fn int(&mut self, name: &str, v: &[i64]) { let l = self.join(v.iter().map(|x| x.to_string()).collect(), name, None); self.lines.push(l); }
    /// integers with NA (None)
    pub fn int_na(&mut self, name: &str, v: &[Option<i64>]) { let l = self.join(v.iter().map(|x| x.map(|i| i.to_string()).unwrap_or_else(|| "NA".into())).collect(), name, None); self.lines.push(l); }
    pub fn lgl(&mut self, name: &str, v: &[bool]) { let l = self.join(v.iter().map(|&x| if x { "TRUE".to_string() } else { "FALSE".to_string() }).collect(), name, None); self.lines.push(l); }
    pub fn raw(&mut self, line: String) { self.lines.push(line); }
}

pub fn load(name: &str) -> (usize, usize, Vec<Case>) {
    let dir = std::env::var("FIXTURE_DIR").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures").to_string());
    let path = format!("{dir}/{name}.txt");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().expect("empty fixture").split(' ').collect();
    assert_eq!(head[0], "THIN");
    let (limit, stride): (usize, usize) = (head[1].parse().unwrap(), head[2].parse().unwrap());
    let mut cases: Vec<Case> = Vec::new();
    // the CASE being read: its id, its inputs, and the number of its calls so far
    let mut id = String::new();
    let mut inputs: HashMap<String, Input> = HashMap::new();
    let mut shared: Option<Rc<HashMap<String, Input>>> = None;
    let mut ncall = 0;
    for line in lines {
        if let Some(rest) = line.strip_prefix("CASE ") {
            id = rest.to_string();
            inputs = HashMap::new();
            shared = None;
            ncall = 0;
        } else if let Some(rest) = line.strip_prefix("IN ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let input = if f[1] == "GEN" {
                Input { dims: None, v: gen(f[2], f[3].parse().unwrap(), f[4].parse().unwrap()) }
            } else {
                let (dims, start) = if f.len() > 2 && f[2].starts_with('[') {
                    (Some(f[2].trim_matches(|c| c == '[' || c == ']').split('x').map(|x| x.parse().unwrap()).collect()), 3)
                } else { (None, 2) };
                Input { dims, v: f[start..].iter().filter(|s| !s.is_empty()).map(|s| parse_hex(s)).collect() }
            };
            inputs.insert(f[0].to_string(), input);
        } else if let Some(rest) = line.strip_prefix("CALL ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let args = f[1..].iter().filter(|s| !s.is_empty()).map(|kv| { let (k, v) = kv.split_once('=').unwrap(); (k.to_string(), v.to_string()) }).collect();
            let sh = shared.get_or_insert_with(|| Rc::new(std::mem::take(&mut inputs))).clone();
            ncall += 1;
            cases.push(Case { id: format!("{id}.{ncall}"), func: f[0].to_string(), args, inputs: sh, expected: Vec::new() });
        } else if let Some(rest) = line.strip_prefix("OUT ") {
            cases.last_mut().unwrap().expected.push(rest.to_string());
        } else if !line.is_empty() {
            panic!("{path}: unexpected line {line}");
        }
    }
    (limit, stride, cases)
}

/// Runs every case of a fixture through `port` (which returns false for a function it does
/// not know) and fails unless all are identical. FIXTURE_VERBOSE=1 shows every differing line.
pub fn run(name: &str, port: &dyn Fn(&Case, &mut Out) -> bool) {
    let (limit, stride, cases) = load(name);
    let verbose = std::env::var("FIXTURE_VERBOSE").is_ok();
    let (mut identical, mut different, mut not_ported) = (0, Vec::new(), Vec::new());
    for c in &cases {
        let mut out = Out { lines: Vec::new(), limit, stride };
        if !port(c, &mut out) { not_ported.push(format!("{} ({})", c.id, c.func)); continue; }
        if out.lines == c.expected { identical += 1; continue; }
        let mut msg = format!("case {} {} {:?}: {} lines, expected {}", c.id, c.func, c.args, out.lines.len(), c.expected.len());
        let mut shown = 0;
        for i in 0..out.lines.len().max(c.expected.len()) {
            let g = out.lines.get(i).map(|s| s.as_str()).unwrap_or("<no line>");
            let w = c.expected.get(i).map(|s| s.as_str()).unwrap_or("<no line>");
            if g != w && (verbose || shown < 2) {
                shown += 1;
                let (gf, wf): (Vec<&str>, Vec<&str>) = (g.split(' ').collect(), w.split(' ').collect());
                let nd = gf.iter().zip(&wf).filter(|(a, b)| a != b).count() + gf.len().abs_diff(wf.len());
                match gf.iter().zip(&wf).position(|(a, b)| a != b) {
                    Some(k) if k > 0 => msg.push_str(&format!("\n    line {}: {} field {} of {}: port {} R {} ({} fields differ)", i + 1, gf[0], k, wf.len() - 1, gf[k], wf[k], nd)),
                    _ => msg.push_str(&format!("\n    line {}:\n      port {}\n      R    {}", i + 1, &g[..g.len().min(300)], &w[..w.len().min(300)])),
                }
            }
        }
        different.push(msg);
    }
    eprintln!("fixture `{name}`: {} calls identical, {} different, {} not ported", identical, different.len(), not_ported.len());
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    if !not_ported.is_empty() { eprintln!("  not ported: {}", not_ported.join(", ")); }
    assert!(different.is_empty() && not_ported.is_empty(), "fixture `{name}`: {} different, {} not ported", different.len(), not_ported.len());
}
