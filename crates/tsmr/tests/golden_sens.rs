// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The sensitivity analyses and the Steiger tests against the answer key: the bundled cases
//! (`tests/golden/sens_*`), and the larger keys made from public data when they are there
//! (see `common`).
mod common;
use fast_base::golden;

#[test]
fn bundled_answer_key() {
    let rep = golden::run("sens_", &|case, call| if call.function == "mr" { None } else { common::port(case, call) });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 182);
}

/// MR_FAST_MR_KEYS: see `common::public_keys`. The files `<name>.sensitivity.txt`.
#[test]
fn public_answer_key() { common::public_keys("sensitivity"); }

/// MR_FAST_EXTRA_KEYS: see `common::extra_keys`.
#[test]
fn further_cases() { common::extra_keys(); }
