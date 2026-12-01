// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The sensitivity analyses and the Steiger tests against the answer key: the bundled cases
//! (`tests/golden/sens_*`), and the larger keys made from public data when they are there
//! (see `common`).
mod common;
use mr_base::golden;
use mr_rlib::rng::Rng;
use mr_tsmr::mr::{default_heterogeneity_methods};
use mr_tsmr::sensitivity::{mr_heterogeneity, mr_leaveoneout, mr_pleiotropy_test, mr_singlesnp};
use mr_tsmr::steiger::{directionality_test, steiger_filtering};

#[test]
fn bundled_answer_key() {
    let rep = golden::run("sens_", &|case, call| {
        let dat = case.frame("dat.tsv");
        let par = common::parameters(call);
        let mut rng = Rng::set_seed(common::seed(case, call));
        let list = |name: &str, default: Vec<&'static str>| -> Vec<String> {
            match call.arg(name) { Some(a) => a.split(',').map(|s| s.to_string()).collect(), None => default.iter().map(|s| s.to_string()).collect() }
        };
        Some(match call.function.as_str() {
            "mr_heterogeneity" => {
                let m = list("method_list", default_heterogeneity_methods());
                mr_heterogeneity(&dat, &par, &m.iter().map(|s| s.as_str()).collect::<Vec<_>>(), &mut rng)
            }
            "mr_pleiotropy_test" => mr_pleiotropy_test(&dat),
            "mr_singlesnp" => {
                let all = list("all_method", vec!["mr_ivw", "mr_egger_regression"]);
                mr_singlesnp(&dat, &par, call.arg("single_method").unwrap_or("mr_wald_ratio"), &all.iter().map(|s| s.as_str()).collect::<Vec<_>>(), &mut rng)
            }
            "mr_leaveoneout" => mr_leaveoneout(&dat, &par, call.arg("method").unwrap_or("mr_ivw"), &mut rng),
            "directionality_test" => directionality_test(&dat),
            "steiger_filtering" => steiger_filtering(&dat),
            _ => return None,
        })
    });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert!(rep.identical > 0);
}

/// MR_FAST_MR_KEYS: see `common::public_keys`. The files `<name>.sensitivity.txt`.
#[test]
fn public_answer_key() { common::public_keys("sensitivity"); }
