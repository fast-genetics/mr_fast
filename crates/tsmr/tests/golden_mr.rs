// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr()` against the answer key: the bundled cases (`tests/golden/mr_*`), and the larger
//! keys made from public data when they are there (see `common`).
mod common;
use fast_base::golden;

#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn bundled_answer_key() {
    let rep = golden::run("mr_", &|case, call| if call.function == "mr" { common::port(case, call) } else { None });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 95);
}

/// MR_FAST_MR_KEYS: see `common::public_keys`. The files `<name>.mr.txt`.
#[test]
fn public_answer_key() { common::public_keys("mr"); }
