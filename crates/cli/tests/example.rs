// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The example of `examples/`: its four commands write the tables stored in
//! `examples/expected`, byte for byte, and many messages of one kind are one line on stderr.
mod common;
use common::{run_raw, scratch, strs};
use std::path::Path;

#[test]
fn the_example_writes_its_expected_tables() {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let data = |name: &str| ex.join("data").join(name).to_str().unwrap().to_string();
    let dir = scratch("example");
    let out = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let harmonised = out("2_harmonise/platelet.harmonised.tsv");

    let (status, _, err) = run_raw(&strs(&["clump", "--bfile", &data("kg_eur_chr22"), "--in", &data("eqtl_chr22.tsv"),
        "--clump-kb", "10000", "--clump-r2", "0.1", "--clump-p", "1", "--out", &out("1_clump/eqtl")]));
    assert_eq!(status, 0, "{err}");
    assert!(err.contains("mr_fast: ld_clump: warning: 40 different texts in 40 lines of "), "{err}");
    let (status, _, err) = run_raw(&strs(&["harmonise", "--exposure", &out("1_clump/eqtl.clumped.tsv"), "--outcome", &data("outcome.tsv"),
        "--out", &out("2_harmonise/platelet")]));
    assert_eq!(status, 0, "{err}");
    let (status, _, err) = run_raw(&strs(&["mr", "--dat", &harmonised, "--heterogeneity", "--pleiotropy", "--directionality", "--out", &out("3_mr/platelet")]));
    assert_eq!(status, 0, "{err}");
    assert!(err.contains("mr_fast: directionality: changed: 110 different texts in 110 lines of ") && err.contains("the first: steiger-r-from-beta: "), "{err}");
    assert!(err.contains("mr_fast: directionality: warning in 2 of 112 pairs: NaNs produced\n"), "{err}");
    assert!(err.lines().count() < 10, "{err}");
    let (status, _, err) = run_raw(&strs(&["presso", "--dat", &harmonised, "--OUTLIERtest", "--DISTORTIONtest", "--out", &out("4_presso/platelet")]));
    assert_eq!(status, 1, "{err}");

    let mut compared = 0;
    for step in ["1_clump", "2_harmonise", "3_mr", "4_presso"] {
        for entry in std::fs::read_dir(ex.join("expected").join(step)).unwrap() {
            let expected = entry.unwrap().path();
            let name = expected.file_name().unwrap().to_str().unwrap().to_string();
            let got = std::fs::read(dir.join(step).join(&name)).unwrap_or_else(|e| panic!("{step}/{name}: {e}"));
            assert!(got == std::fs::read(&expected).unwrap(), "{step}/{name} differs from examples/expected");
            compared += 1;
        }
    }
    assert_eq!(compared, 13);
}
