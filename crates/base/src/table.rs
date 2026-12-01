// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Tab-separated tables with a header line. Numbers are parsed to the nearest double.
use crate::value::{Frame, Value, NA_REAL};
use std::collections::HashSet;
use std::path::Path;

/// A table as text: one vector of fields per column.
#[derive(Clone, Debug, Default)]
pub struct Table {
    pub names: Vec<String>,
    pub cols: Vec<Vec<String>>,
}

/// The double nearest to a decimal text; `NA` (and an empty field) is R's missing value.
pub fn parse_f64(s: &str) -> Option<f64> {
    match s {
        "NA" | "" => Some(NA_REAL),
        "Inf" | "inf" => Some(f64::INFINITY),
        "-Inf" | "-inf" => Some(f64::NEG_INFINITY),
        "NaN" | "nan" => Some(f64::NAN),
        _ => s.parse::<f64>().ok(),
    }
}

impl Table {
    pub fn read(path: &Path) -> Result<Table, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Table::parse(&text)
    }
    pub fn parse(text: &str) -> Result<Table, String> {
        let mut lines = text.lines();
        let names: Vec<String> = match lines.next() { Some(h) => h.split('\t').map(|s| s.to_string()).collect(), None => return Ok(Table::default()) };
        let mut cols: Vec<Vec<String>> = vec![Vec::new(); names.len()];
        for (i, line) in lines.enumerate() {
            if line.is_empty() && names.len() > 1 { continue; }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != names.len() { return Err(format!("line {}: {} fields, the header has {}", i + 2, f.len(), names.len())); }
            for (c, v) in cols.iter_mut().zip(f) { c.push(v.to_string()); }
        }
        Ok(Table { names, cols })
    }
    pub fn nrow(&self) -> usize { self.cols.first().map(|c| c.len()).unwrap_or(0) }
    pub fn col(&self, name: &str) -> Option<&Vec<String>> { self.names.iter().position(|n| n == name).map(|i| &self.cols[i]) }

    /// The table as R holds it after `fread`: a column named in `doubles` is numeric; of the
    /// others, one of TRUE/FALSE/NA only is logical, one of whole numbers integer, one of
    /// numbers numeric, anything else character.
    pub fn typed(&self, doubles: &HashSet<String>) -> Frame {
        let mut f = Frame::new();
        for (name, c) in self.names.iter().zip(&self.cols) {
            let na = |s: &String| s == "NA";
            let v = if doubles.contains(name) {
                Value::dbl(c.iter().map(|s| parse_f64(s).unwrap_or(NA_REAL)).collect())
            } else if c.iter().all(|s| na(s) || s == "TRUE" || s == "FALSE") {
                Value::Lgl(c.iter().map(|s| if na(s) { None } else { Some(s == "TRUE") }).collect(), None)
            } else if c.iter().all(|s| na(s) || s.parse::<i32>().is_ok()) {
                Value::Int(c.iter().map(|s| s.parse::<i32>().ok()).collect(), None)
            } else if c.iter().all(|s| !s.is_empty() && parse_f64(s).is_some()) {
                Value::dbl(c.iter().map(|s| parse_f64(s).unwrap()).collect())
            } else {
                Value::Str(c.iter().map(|s| if na(s) { None } else { Some(s.clone()) }).collect(), None)
            };
            f.push(name.clone(), v);
        }
        f
    }
}
