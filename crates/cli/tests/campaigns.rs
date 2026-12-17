// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Regression tests for discovering public validation evidence, without
//! downloading any data or changing the environment of parallel tests.
#[path = "../../../tests/public_keys.rs"]
mod public_keys;
use std::fs;
use std::panic::catch_unwind;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("discovery_{name}"));
    if dir.exists() { fs::remove_dir_all(&dir).unwrap(); }
    fs::create_dir_all(dir.join("pairs")).unwrap();
    dir
}

#[test]
fn requested_answers_must_exist_and_cover_the_inputs() {
    let dir = fixture("answers");
    let select = |filter| public_keys::select(vec![dir.clone()], "mr", filter);
    assert!(catch_unwind(|| select(None)).is_err());
    fs::create_dir(dir.join("expected")).unwrap();
    assert!(catch_unwind(|| select(None)).is_err());
    for case in ["one", "two"] {
        fs::write(dir.join(format!("pairs/{case}.tsv")), "SNP\n").unwrap();
    }
    fs::write(dir.join("expected/one.mr.txt"), "mr ERROR example\n").unwrap();
    assert!(catch_unwind(|| select(None)).is_err());
    fs::write(dir.join("expected/two.mr.txt"), "").unwrap();
    assert!(catch_unwind(|| select(None)).is_err());
    fs::write(dir.join("expected/two.mr.txt"), "mr ERROR example\n").unwrap();
    assert_eq!(select(None)[0].1, ["one", "two"]);
    assert_eq!(select(Some("two"))[0].1, ["two"]);
    assert!(catch_unwind(|| select(Some("absent"))).is_err());
}

#[test]
fn intentional_presso_skips_must_leave_a_comparison() {
    let dir = fixture("presso");
    fs::create_dir(dir.join("expected")).unwrap();
    let select = || public_keys::select(vec![dir.clone()], "presso", None);
    for case in ["one", "two"] {
        fs::write(dir.join(format!("pairs/{case}.tsv")), "SNP\n").unwrap();
        fs::write(dir.join(format!("expected/{case}.presso.txt")), "presso NOT_RUN 600 instruments\n").unwrap();
    }
    assert!(catch_unwind(select).is_err());
    fs::write(dir.join("expected/two.presso.txt"), "presso ERROR example\n").unwrap();
    assert_eq!(select()[0].1, ["one", "two"]);
}

#[test]
fn clumping_requires_paired_inputs_and_answers() {
    let dir = fixture("clump");
    let traits = || public_keys::clump_traits(&dir);
    assert!(catch_unwind(traits).is_err());
    fs::write(dir.join("trait.in.tsv"), "rsid\ns1\n").unwrap();
    assert!(catch_unwind(traits).is_err());
    fs::write(dir.join("trait.kept.txt"), "s1\n").unwrap();
    assert_eq!(traits(), ["trait"]);
}
