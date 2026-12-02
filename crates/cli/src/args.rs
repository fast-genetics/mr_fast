// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The options of a command, parsed by hand as the sister tools do (susie_fast: src/cli.rs).
//! Follows no original: the originals are R functions, and the options carry the names of
//! their arguments. An unknown option, an option given twice, an option without its value and
//! a word that is not an option are errors, never ignored.
use std::collections::HashMap;

pub struct Args {
    map: HashMap<String, String>,
}

fn bool_of(s: &str) -> Option<bool> {
    match s {
        "true" | "TRUE" | "True" | "T" => Some(true),
        "false" | "FALSE" | "False" | "F" => Some(false),
        _ => None,
    }
}

impl Args {
    /// `values` are the options that take a value, `flags` the on/off options: on when given
    /// alone or with `true`, off with `false`.
    pub fn parse(args: &[String], values: &[&str], flags: &[&str]) -> Result<Args, String> {
        let mut map = HashMap::new();
        let mut i = 0;
        while i < args.len() {
            let a = &args[i];
            let Some(key) = a.strip_prefix("--") else { return Err(format!("unexpected argument '{a}'")); };
            let (is_value, is_flag) = (values.contains(&key), flags.contains(&key));
            if !is_value && !is_flag { return Err(format!("unknown option '--{key}'")); }
            if map.contains_key(key) { return Err(format!("option '--{key}' is given twice")); }
            let next = args.get(i + 1);
            if is_flag {
                match next.and_then(|n| bool_of(n)) {
                    Some(b) => { map.insert(key.to_string(), b.to_string()); i += 2; }
                    None => { map.insert(key.to_string(), "true".to_string()); i += 1; }
                }
            } else {
                // the next word is the value unless it is an option itself ("--5" is not one)
                let is_option = |n: &String| n.strip_prefix("--").map(|r| values.contains(&r) || flags.contains(&r) || r.chars().next().is_some_and(|c| c.is_ascii_alphabetic())).unwrap_or(false);
                match next {
                    Some(n) if !is_option(n) => { map.insert(key.to_string(), n.clone()); i += 2; }
                    _ => return Err(format!("option '--{key}' needs a value")),
                }
            }
        }
        Ok(Args { map })
    }
    pub fn get(&self, k: &str) -> Option<&str> { self.map.get(k).map(|s| s.as_str()) }
    pub fn has(&self, k: &str) -> bool { self.map.contains_key(k) }
    /// A required option.
    pub fn need(&self, k: &str) -> Result<&str, String> { self.get(k).ok_or_else(|| format!("option '--{k}' is required")) }
    /// An on/off option, `default` when it is not given.
    pub fn flag(&self, k: &str, default: bool) -> bool { self.get(k).map(|v| v == "true").unwrap_or(default) }
    /// A number as R reads it from its source: a decimal number, `Inf`, `NaN`, `NA`.
    pub fn f64(&self, k: &str, default: f64) -> Result<f64, String> {
        match self.get(k) {
            None => Ok(default),
            Some("NA") => Ok(fast_base::NA_REAL),
            Some(v) => crate::tables::parse_number(v).ok_or_else(|| format!("--{k}: '{v}' is not a number")),
        }
    }
    pub fn usize(&self, k: &str, default: usize) -> Result<usize, String> {
        match self.get(k) { None => Ok(default), Some(v) => v.parse::<usize>().map_err(|_| format!("--{k}: '{v}' is not a whole number of 0 or more")) }
    }
    /// `--seed`, as `set.seed()` takes it: a whole number of at most 2147483647 in absolute value.
    pub fn seed(&self) -> Result<Option<i32>, String> {
        match self.get("seed") {
            None => Ok(None),
            Some(v) => match v.parse::<i64>() {
                Ok(x) if x.abs() <= i32::MAX as i64 => Ok(Some(x as i32)),
                _ => Err(format!("--seed: '{v}' is not a whole number between -2147483647 and 2147483647")),
            },
        }
    }
    /// `--threads N`: how many threads may be used; by default as many as the process may use.
    /// The result does not depend on it.
    pub fn threads(&self) -> Result<usize, String> {
        match self.get("threads") {
            None => Ok(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)),
            Some(v) => match v.parse::<usize>() {
                Ok(n) if n >= 1 => Ok(n),
                _ => Err(format!("--threads: '{v}' is not a whole number of at least 1")),
            },
        }
    }
    /// `--plain`: the plain path, one thread and none of the shortcuts that keep the result. It
    /// exists so that every shortcut can be tested against it.
    pub fn plain(&self) -> bool { self.flag("plain", false) }
    /// A list separated by commas.
    pub fn list(&self, k: &str) -> Option<Vec<String>> { self.get(k).map(|v| v.split(',').map(|s| s.to_string()).collect()) }
}
