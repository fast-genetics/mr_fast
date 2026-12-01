// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr_fast selftest`: a few cases of the bundled answer key (tests/golden: inputs, and what
//! the pinned originals returned on them) compiled into the binary, run through the same code
//! as the commands, and compared on the bits (`readback`). It shows that this binary, on this
//! machine, returns what the originals returned on the reference platform.
use crate::readback::{self, Ran};

macro_rules! golden { ($p:literal) => { include_str!(concat!("../../../tests/golden/", $p)) }; }
macro_rules! golden_bytes { ($p:literal) => { include_bytes!(concat!("../../../tests/golden/", $p)) }; }

/// The files of the inputs, written into the directory of the run.
const INPUTS: [(&str, &[u8]); 15] = [
    ("harmonise.exposure.tsv", golden_bytes!("harmonise_several_pairs/exposure.tsv")),
    ("harmonise.outcome.tsv", golden_bytes!("harmonise_several_pairs/outcome.tsv")),
    ("mr.dat.tsv", golden_bytes!("mr_multi_pairs/dat.tsv")),
    ("sens.dat.tsv", golden_bytes!("sens_n010_plain/dat.tsv")),
    ("presso.dat.tsv", golden_bytes!("presso_n006_out1/dat.tsv")),
    ("mv.exposures.tsv", golden_bytes!("mv_k2_n30/exposures.tsv")),
    ("mv.outcome.tsv", golden_bytes!("mv_k2_n30/outcome.tsv")),
    ("mvh.exposures.tsv", golden_bytes!("mvh_k2_n20/exposures.tsv")),
    ("mvh.outcome.tsv", golden_bytes!("mvh_k2_n20/outcome.tsv")),
    ("clump.in.tsv", golden_bytes!("clump_two_variants/in.tsv")),
    ("ld.in.tsv", golden_bytes!("ld_scattered/in.tsv")),
    ("panel.bed", golden_bytes!("clump_panel/panel.bed")),
    ("panel.bim", golden_bytes!("clump_panel/panel.bim")),
    ("panel.fam", golden_bytes!("clump_panel/panel.fam")),
    ("ld.variants.txt", b""), // made from ld.in.tsv: the names without the header line
];

type Check = fn(&str, &[String], &Ran) -> Result<(), String>;

fn frame_at(suffix: &'static str) -> impl Fn(&str, &[String], &Ran) -> Result<(), String> {
    move |tag, lines, ran| readback::frame(tag, lines, &format!("{}.{suffix}", ran.out), ran)
}

struct Step {
    name: &'static str,
    /// The command line; `@` stands for the directory of the run.
    args: &'static str,
    /// The name of the call in the key, and its file.
    tag: &'static str,
    expected: &'static str,
    check: Box<dyn Fn(&str, &[String], &Ran) -> Result<(), String>>,
}

fn steps() -> Vec<Step> {
    let step = |name, args, tag, expected, check: Box<dyn Fn(&str, &[String], &Ran) -> Result<(), String>>| Step { name, args, tag, expected, check };
    let f = |c: Check| -> Box<dyn Fn(&str, &[String], &Ran) -> Result<(), String>> { Box::new(c) };
    vec![
        step("harmonise", "harmonise --exposure @/harmonise.exposure.tsv --outcome @/harmonise.outcome.tsv --action 2,3,1 --out @/harmonise",
             "action2_3_1", golden!("harmonise_several_pairs/expected/action2_3_1.txt"), Box::new(frame_at("harmonised.tsv"))),
        step("mr", "mr --exact --seed 42 --dat @/mr.dat.tsv --nboot 100 --out @/mr",
             "default_list", golden!("mr_multi_pairs/expected/default_list.txt"), Box::new(frame_at("mr.tsv"))),
        step("mr, every method", "mr --exact --seed 42 --dat @/mr.dat.tsv --method-list all --nboot 100 --out @/mr_all",
             "all", golden!("mr_multi_pairs/expected/all.txt"), Box::new(frame_at("mr.tsv"))),
        step("heterogeneity", "mr --exact --mr false --heterogeneity --dat @/sens.dat.tsv --out @/het",
             "het_default", golden!("sens_n010_plain/expected/het_default.txt"), Box::new(frame_at("heterogeneity.tsv"))),
        step("pleiotropy", "mr --exact --mr false --pleiotropy --dat @/sens.dat.tsv --out @/pleiotropy",
             "pleiotropy", golden!("sens_n010_plain/expected/pleiotropy.txt"), Box::new(frame_at("pleiotropy.tsv"))),
        step("single SNP", "mr --exact --mr false --singlesnp --dat @/sens.dat.tsv --out @/single",
             "single_default", golden!("sens_n010_plain/expected/single_default.txt"), Box::new(frame_at("singlesnp.tsv"))),
        step("leave one out", "mr --exact --seed 3 --mr false --leaveoneout --leaveoneout-method mr_weighted_median --nboot 20 --dat @/sens.dat.tsv --out @/loo",
             "loo_median", golden!("sens_n010_plain/expected/loo_median.txt"), Box::new(frame_at("leaveoneout.tsv"))),
        step("directionality", "mr --exact --mr false --directionality --dat @/sens.dat.tsv --out @/steiger",
             "steiger", golden!("sens_n010_plain/expected/steiger.txt"), Box::new(frame_at("directionality.tsv"))),
        step("Steiger filtering", "mr --exact --mr false --steiger-filtering --dat @/sens.dat.tsv --out @/filtering",
             "steiger_filtering", golden!("sens_n010_plain/expected/steiger_filtering.txt"), Box::new(frame_at("steiger_filtering.tsv"))),
        step("presso", "presso --exact --seed 11 --OUTLIERtest --DISTORTIONtest --dat @/presso.dat.tsv --out @/presso",
             "full", golden!("presso_n006_out1/expected/full.txt"), f(readback::presso)),
        step("presso, run_mr_presso", "presso --exact --seed 5 --run-mr-presso --dat @/presso.dat.tsv --out @/presso_wrapper",
             "wrapper", golden!("presso_n006_out1/expected/wrapper.txt"), f(readback::presso_wrapper)),
        step("mv_multiple", "mv --exposures @/mv.exposures.tsv --outcome @/mv.outcome.tsv --intercept --instrument-specific --pval-threshold 1 --out @/mv_multiple",
             "multiple_i1_s1_p1", golden!("mv_k2_n30/expected/multiple_i1_s1_p1.txt"), f(readback::mv)),
        step("mv_basic", "mv --function mv_basic --exposures @/mv.exposures.tsv --outcome @/mv.outcome.tsv --pval-threshold 1 --out @/mv_basic",
             "basic_p1", golden!("mv_k2_n30/expected/basic_p1.txt"), f(readback::mv)),
        step("mv_harmonise_data", "mv --function mv_harmonise_data --harmonise-strictness 2 --exposures @/mvh.exposures.tsv --outcome @/mvh.outcome.tsv --out @/mvh",
             "s2", golden!("mvh_k2_n20/expected/s2.txt"), f(readback::mvdat)),
        step("mv_ivw after mv_harmonise_data", "mv --harmonise --function mv_ivw --exposures @/mvh.exposures.tsv --outcome @/mvh.outcome.tsv --out @/mvh_ivw",
             "s2_ivw_p5e-08", golden!("mvh_k2_n20/expected/s2_ivw_p5e-08.txt"), f(readback::mv)),
        step("clump", "clump --function ld_clump_local --bfile @/panel --in @/clump.in.tsv --clump-p 1 --out @/clump",
             "kb10000_r0.001_p1", golden!("clump_two_variants/expected/kb10000_r0.001_p1.txt"), f(readback::clump)),
        step("ld", "ld --bfile @/panel --variants @/ld.variants.txt --with-alleles true --out @/ld",
             "with_alleles_TRUE", golden!("ld_scattered/expected/with_alleles_TRUE.txt"), f(readback::ld)),
    ]
}

/// Runs the steps in `dir`; returns what differs, one line per step.
pub fn run_in(dir: &str) -> Result<Vec<String>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{dir}: {e}"))?;
    for (name, bytes) in INPUTS {
        let bytes: Vec<u8> = if name == "ld.variants.txt" { golden!("ld_scattered/in.tsv").lines().skip(1).map(|l| format!("{l}\n")).collect::<String>().into_bytes() } else { bytes.to_vec() };
        std::fs::write(format!("{dir}/{name}"), bytes).map_err(|e| format!("{dir}/{name}: {e}"))?;
    }
    let mut failures = Vec::new();
    for step in steps() {
        let args: Vec<String> = step.args.split(' ').map(|a| a.replace('@', dir)).collect();
        let out = args.iter().position(|a| a == "--out").map(|i| args[i + 1].clone()).unwrap_or_default();
        let (status, session) = crate::run(&args, true);
        let ran = Ran { status, messages: session.messages, out };
        let lines: Vec<String> = step.expected.lines().map(|l| l.to_string()).collect();
        if let Err(e) = (step.check)(step.tag, &lines, &ran) { failures.push(format!("{}: {e}", step.name)); }
    }
    Ok(failures)
}

pub fn selftest(argv: &[String]) -> i32 {
    let a = match crate::args::Args::parse(argv, &["keep"], &[]) { Ok(a) => a, Err(e) => { eprintln!("mr_fast selftest: {e}"); return 2; } };
    let dir = match a.get("keep") {
        Some(d) => d.to_string(),
        None => std::env::temp_dir().join(format!("mr_fast_selftest_{}", std::process::id())).to_string_lossy().into_owned(),
    };
    let result = run_in(&dir);
    if !a.has("keep") { let _ = std::fs::remove_dir_all(&dir); }
    match result {
        Err(e) => { eprintln!("mr_fast selftest: {e}"); 2 }
        Ok(f) if f.is_empty() => { println!("selftest: ok ({} calls of the answer key, identical on the bits)", steps().len()); 0 }
        Ok(f) => { for line in &f { println!("selftest: DIFFERENT {line}"); } println!("selftest: {} of {} calls differ", f.len(), steps().len()); 1 }
    }
}
