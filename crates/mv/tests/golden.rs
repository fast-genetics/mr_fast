// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The multivariable functions against the bundled answer key (`tests/golden/mv_*`). The list
//! `mvdat` is built from `exposures.tsv` and `outcome.tsv` as validation/golden/make_golden.R
//! builds it (`wide`).
use mr_base::golden::{self, Case};
use mr_base::{Frame, Value};
use mr_mv::{mv_basic, mv_ivw, mv_multiple, mv_residual, MvDat};
use mr_rstats::linalg::Matrix;

fn strings(f: &Frame, name: &str) -> Vec<String> {
    match f.get(name) { Some(Value::Str(v, _)) => v.iter().map(|s| s.clone().expect(name)).collect(), _ => panic!("{name}: not text") }
}
fn doubles(f: &Frame, name: &str) -> Vec<f64> {
    match f.get(name) { Some(Value::Dbl(v, _)) => v.clone(), _ => panic!("{name}: not numbers") }
}

fn mvdat(case: &Case) -> MvDat {
    let (e, o) = (case.frame("exposures.tsv"), case.frame("outcome.tsv"));
    let (eid, ename) = (strings(&e, "id.exposure"), strings(&e, "exposure"));
    let mut ids: Vec<String> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for (id, name) in eid.iter().zip(&ename) { if !ids.contains(id) { ids.push(id.clone()); names.push(name.clone()); } }
    let snp = strings(&o, "SNP");
    let wide = |col: &str| {
        let v = doubles(&e, col);
        let mut data = Vec::new();
        for id in &ids { data.extend((0..v.len()).filter(|&r| &eid[r] == id).map(|r| v[r])); }
        Matrix::new(snp.len(), ids.len(), data)
    };
    let mut expname = Frame::new();
    expname.push("id.exposure", Value::str(ids.clone()));
    expname.push("exposure", Value::str(names));
    let mut outname = Frame::new();
    outname.push("id.outcome", Value::str(vec![strings(&o, "id.outcome")[0].clone()]));
    outname.push("outcome", Value::str(vec![strings(&o, "outcome")[0].clone()]));
    MvDat {
        exposure_beta: wide("beta.exposure"), exposure_pval: wide("pval.exposure"), exposure_se: wide("se.exposure"),
        snp: Some(snp), id_exposure: ids,
        outcome_beta: doubles(&o, "beta.outcome"), outcome_pval: doubles(&o, "pval.outcome"), outcome_se: doubles(&o, "se.outcome"),
        expname, outname,
    }
}

#[test]
fn bundled_answer_key() {
    let rep = golden::run("mv_", &|case, call| {
        let d = mvdat(case);
        let flag = |name: &str| call.arg(name).map(|v| v == "TRUE").expect(name);
        let threshold: f64 = call.arg("pval_threshold").expect("pval_threshold").parse().expect("pval_threshold");
        Some(match call.function.as_str() {
            "mv_multiple" => mv_multiple(&d, flag("intercept"), flag("instrument_specific"), threshold),
            "mv_residual" => mv_residual(&d, flag("intercept"), flag("instrument_specific"), threshold),
            "mv_ivw" => mv_ivw(&d, threshold),
            "mv_basic" => mv_basic(&d, threshold),
            _ => return None,
        })
    });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 308);
}
