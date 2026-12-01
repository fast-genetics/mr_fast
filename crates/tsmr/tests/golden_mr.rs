// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr()` against the answer key: the bundled cases (`tests/golden/mr_*`), and the larger
//! keys made from public data when they are there (see `common`).
mod common;
use mr_base::golden;
use mr_rlib::rng::Rng;
use mr_tsmr::mr::mr;

#[test]
fn bundled_answer_key() {
    let rep = golden::run("mr_", &|case, call| {
        if call.function != "mr" { return None; }
        let dat = case.frame("dat.tsv");
        let par = common::parameters(call);
        let methods: Vec<&str> = call.arg("method_list")?.split(',').collect();
        let mut rng = Rng::set_seed(common::seed(case, call));
        Some(mr(&dat, &par, &methods, &mut rng))
    });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 95);
}

/// MR_FAST_MR_KEYS: see `common::public_keys`. The files `<name>.mr.txt`.
#[test]
fn public_answer_key() { common::public_keys("mr"); }
