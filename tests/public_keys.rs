// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Discovery shared by the optional public validation tests. Only an unset
//! variable means "skip". Each requested directory must contain evidence.
#![allow(dead_code)] // The individual test binaries use different subsets.
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

pub fn dirs(variable: &str) -> Vec<PathBuf> {
    let Some(value) = std::env::var_os(variable) else {
        eprintln!("{variable} is not set: skipped");
        return Vec::new();
    };
    let dirs: Vec<_> = value.to_str().expect("campaign paths must be UTF-8")
        .split(':').filter(|d| !d.is_empty()).map(PathBuf::from).collect();
    assert!(!dirs.is_empty(), "{variable} names no directories");
    for dir in &dirs {
        assert!(dir.is_dir(), "{variable}: {} is not a directory", dir.display());
    }
    dirs
}

fn files(dir: &Path, suffix: &str) -> BTreeSet<String> {
    let entries = std::fs::read_dir(dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
    entries.map(|e| e.expect("campaign directory entry")).filter_map(|e| {
        let name = e.file_name().into_string().expect("campaign file name");
        let stem = name.strip_suffix(suffix)?;
        let info = e.path().metadata().unwrap_or_else(|err| panic!("{}: {err}", e.path().display()));
        assert!(info.is_file() && info.len() > 0, "{}: expected a nonempty file", e.path().display());
        Some(stem.to_string())
    }).collect()
}

/// Both public generators write one key per input, including explicit
/// NOT_RUN entries. Cross-check the two lists before selecting test cases,
/// so deleting an answer cannot silently reduce the number of comparisons.
pub fn cases(variable: &str, part: &str) -> Vec<(PathBuf, Vec<String>)> {
    let dirs = dirs(variable);
    if dirs.is_empty() { return vec![]; }
    let only = std::env::var("MR_FAST_KEY_ONLY").ok();
    select(dirs, part, only.as_deref())
}

pub fn select(dirs: Vec<PathBuf>, part: &str, only: Option<&str>) -> Vec<(PathBuf, Vec<String>)> {
    let mut selected = Vec::new();
    for dir in dirs {
        let expected = dir.join("expected");
        let pairs = dir.join("pairs");
        let suffix = format!(".{part}.txt");
        let mut names = files(&expected, &suffix);
        assert!(!names.is_empty(), "{}: no *{suffix} files", expected.display());
        let inputs = if part == "harmonise" {
            let exposures = files(&pairs, ".exposure.tsv");
            assert_eq!(exposures, files(&pairs, ".outcome.tsv"), "{}: unpaired inputs", pairs.display());
            exposures
        } else {
            let mut inputs = files(&pairs, ".tsv");
            inputs.retain(|n| !n.ends_with(".exposure") && !n.ends_with(".outcome"));
            inputs
        };
        assert_eq!(names, inputs, "{}: {part} answers and inputs disagree", dir.display());
        if let Some(filter) = only { names.retain(|n| n.contains(filter)); }
        if names.is_empty() { continue; }
        if part == "presso" {
            let skipped = names.iter().filter(|n| {
                let path = expected.join(format!("{n}{suffix}"));
                let text = std::fs::read_to_string(&path).unwrap();
                let mut lines = text.lines();
                let first = lines.next().unwrap();
                if !first.starts_with("presso NOT_RUN") { return false; }
                assert!(lines.next().is_none(), "{}: mixed NOT_RUN and results", path.display());
                true
            }).count();
            assert!(skipped < names.len(), "{}: all selected PRESSO inputs are NOT_RUN", dir.display());
        }
        selected.push((dir, names.into_iter().collect()));
    }
    assert!(!selected.is_empty(), "no {part} cases match MR_FAST_KEY_ONLY={only:?}");
    selected
}

pub fn clump_traits(dir: &Path) -> Vec<String> {
    let names = files(dir, ".in.tsv");
    assert!(!names.is_empty(), "{}: no *.in.tsv files", dir.display());
    assert_eq!(names, files(dir, ".kept.txt"), "{}: clump answers and inputs disagree", dir.display());
    names.into_iter().collect()
}
