// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr_fast selftest`: a few cases of the bundled answer key (tests/golden: inputs, and what
//! the pinned originals returned on them) compiled into the binary, run through the same code
//! as the commands, and compared on the bits (`readback`). It shows that this binary, on this
//! machine, returns what the originals returned on the reference platform. The default mode
//! is then checked against the exact mode: each pair as the exact mode gives it alone, and
//! each correction on a small case of its own (`corrected`).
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
        step("harmonise", "harmonise --exact --exposure @/harmonise.exposure.tsv --outcome @/harmonise.outcome.tsv --action 2,3,1 --out @/harmonise",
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
        step("mv_multiple", "mv --exact --exposures @/mv.exposures.tsv --outcome @/mv.outcome.tsv --intercept --instrument-specific --pval-threshold 1 --out @/mv_multiple",
             "multiple_i1_s1_p1", golden!("mv_k2_n30/expected/multiple_i1_s1_p1.txt"), f(readback::mv)),
        step("mv_basic", "mv --exact --function mv_basic --exposures @/mv.exposures.tsv --outcome @/mv.outcome.tsv --pval-threshold 1 --out @/mv_basic",
             "basic_p1", golden!("mv_k2_n30/expected/basic_p1.txt"), f(readback::mv)),
        step("mv_harmonise_data", "mv --exact --function mv_harmonise_data --harmonise-strictness 2 --exposures @/mvh.exposures.tsv --outcome @/mvh.outcome.tsv --out @/mvh",
             "s2", golden!("mvh_k2_n20/expected/s2.txt"), f(readback::mvdat)),
        step("mv_ivw after mv_harmonise_data", "mv --exact --harmonise --function mv_ivw --exposures @/mvh.exposures.tsv --outcome @/mvh.outcome.tsv --out @/mvh_ivw",
             "s2_ivw_p5e-08", golden!("mvh_k2_n20/expected/s2_ivw_p5e-08.txt"), f(readback::mv)),
        step("clump", "clump --exact --function ld_clump_local --bfile @/panel --in @/clump.in.tsv --clump-p 1 --out @/clump",
             "kb10000_r0.001_p1", golden!("clump_two_variants/expected/kb10000_r0.001_p1.txt"), f(readback::clump)),
        step("ld", "ld --exact --bfile @/panel --variants @/ld.variants.txt --with-alleles true --out @/ld",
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

/// The default mode, with the two changes that are made on the command line and no other
/// (`seed-per-pair`, `pair-isolation`): what it writes for a pair is what the exact mode
/// writes for a table of the rows of that pair alone, with the seed the default mode states.
/// Returns the number of units compared, and what differs.
pub fn default_mode(dir: &str) -> Result<(usize, Vec<String>), String> {
    use crate::mode::pair_seed;
    use crate::tables::Raw;
    let others: String = mr_fixes::ALL.iter().map(|f| f.name).filter(|n| *n != "seed-per-pair" && *n != "pair-isolation").collect::<Vec<_>>().join(",");
    let go = |args: &str| -> i32 { crate::run(&args.split(' ').map(|a| a.replace('@', dir).replace('%', &others)).collect::<Vec<String>>(), true).0 };
    let read = |name: &str| -> Option<Raw> { let p = format!("{dir}/{name}"); if std::path::Path::new(&p).exists() { Raw::read(&p).ok() } else { None } };
    // the rule of the seed, pinned to a value computed outside this program
    if pair_seed(42, "e1", "o1") != 980874359 { return Ok((0, vec!["the seed of the pair (e1, o1) under --seed 42 is not 980874359".into()])); }
    let mut failures: Vec<String> = Vec::new();
    let mut units = 0;
    // the rows of a unit in a table of the default mode (without the column seed, which must
    // hold `seed`) against the table of the exact mode for the unit alone
    let same = |what: &str, default: &str, ids: &[(&str, &str)], seed: Option<i32>, exact: Option<Raw>, failures: &mut Vec<String>| {
        let Some(t) = read(default) else { failures.push(format!("{what}: {default} is not written")); return; };
        let mine: Vec<usize> = if t.names.is_empty() { Vec::new() } else { (0..t.nrow()).filter(|&r| ids.iter().all(|(n, v)| t.col(n).map(|c| c[r].text == *v).unwrap_or(false))).collect() };
        let k = t.names.len().saturating_sub(seed.is_some() as usize);
        if let Some(s) = seed { if mine.iter().any(|&r| t.cols[k][r].text != s.to_string()) || (k < t.names.len() && t.names[k] != "seed") { failures.push(format!("{what}: the column seed does not hold {s}")); return; } }
        let rows: Vec<Vec<&crate::tables::Cell>> = mine.iter().map(|&r| t.cols[..k].iter().map(|c| &c[r]).collect()).collect();
        let want: Vec<Vec<&crate::tables::Cell>> = match &exact { Some(e) => (0..e.nrow()).map(|r| e.cols.iter().map(|c| &c[r]).collect()).collect(), None => Vec::new() };
        let names_differ = exact.as_ref().map(|e| !e.names.is_empty() && !rows.is_empty() && e.names[..] != t.names[..k]).unwrap_or(false);
        if rows != want || names_differ { failures.push(format!("{what}: the default mode does not give what the exact mode gives for the unit alone")); }
    };
    // a table as its lines, by the values of some of its columns
    let split = |name: &str, ids: &[&str]| -> Result<(String, Vec<(Vec<String>, Vec<String>)>), String> {
        let text = std::fs::read_to_string(format!("{dir}/{name}")).map_err(|e| format!("{dir}/{name}: {e}"))?;
        let mut lines = text.lines();
        let header = lines.next().unwrap_or_default().to_string();
        let at: Vec<usize> = ids.iter().map(|id| header.split('\t').position(|c| c == *id).ok_or_else(|| format!("{name}: no column {id}"))).collect::<Result<_, _>>()?;
        let mut units: Vec<(Vec<String>, Vec<String>)> = Vec::new();
        for l in lines.filter(|l| !l.is_empty()) {
            let f: Vec<&str> = l.split('\t').collect();
            let key: Vec<String> = at.iter().map(|&j| f[j].to_string()).collect();
            match units.iter_mut().find(|u| u.0 == key) { Some(u) => u.1.push(l.to_string()), None => units.push((key, vec![l.to_string()])) }
        }
        Ok((header, units))
    };
    let write = |name: &str, header: &str, lines: &[String]| std::fs::write(format!("{dir}/{name}"), std::iter::once(header.to_string()).chain(lines.iter().cloned()).map(|l| l + "\n").collect::<String>()).map_err(|e| format!("{dir}/{name}: {e}"));

    // mr and one analysis beside it, on a table of six pairs with methods that draw; in one of
    // the pairs mr_heterogeneity stops
    let status = go("mr --seed 42 --nboot 100 --heterogeneity --without % --dat @/mr.dat.tsv --out @/default_mr");
    if status != 1 { failures.push(format!("mr in the default mode: exit status {status}, expected 1 (a pair stops in mr_heterogeneity)")); }
    let (header, pairs) = split("mr.dat.tsv", &["id.exposure", "id.outcome"])?;
    for (k, (ids, lines)) in pairs.iter().enumerate() {
        write(&format!("default_mr.pair{k}.tsv"), &header, lines)?;
        let s = pair_seed(42, &ids[0], &ids[1]);
        go(&format!("mr --exact --seed {s} --nboot 100 --dat @/default_mr.pair{k}.tsv --out @/default_mr.pair{k}.mr"));
        go(&format!("mr --exact --seed {s} --nboot 100 --mr false --heterogeneity --dat @/default_mr.pair{k}.tsv --out @/default_mr.pair{k}.het"));
        let key = [("id.exposure", ids[0].as_str()), ("id.outcome", ids[1].as_str())];
        same(&format!("mr, pair {} {}", ids[0], ids[1]), "default_mr.mr.tsv", &key, Some(s), read(&format!("default_mr.pair{k}.mr.mr.tsv")), &mut failures);
        same(&format!("mr_heterogeneity, pair {} {}", ids[0], ids[1]), "default_mr.heterogeneity.tsv", &key, Some(s), read(&format!("default_mr.pair{k}.het.heterogeneity.tsv")), &mut failures);
        units += 1;
    }
    match read("default_mr.messages.tsv") { Some(m) if m.nrow() == 1 && m.col("kind").map(|c| c[0].text == "error").unwrap_or(false) => {} _ => failures.push("mr in the default mode: PREFIX.messages.tsv does not hold the one pair that stops".into()) }

    // presso
    go("presso --seed 11 --OUTLIERtest --DISTORTIONtest --without % --dat @/presso.dat.tsv --out @/default_presso");
    let (_, pairs) = split("presso.dat.tsv", &["id.exposure", "id.outcome"])?;
    for (ids, _) in &pairs {
        let s = pair_seed(11, &ids[0], &ids[1]);
        go(&format!("presso --exact --seed {s} --OUTLIERtest --DISTORTIONtest --dat @/presso.dat.tsv --out @/default_presso.exact"));
        let key = [("id.exposure", ids[0].as_str()), ("id.outcome", ids[1].as_str())];
        let global = read("default_presso.exact.presso_global.tsv").map(|mut g| { g.names.pop(); g.cols.pop(); g });
        same("presso", "default_presso.presso.tsv", &key, Some(s), read("default_presso.exact.presso.tsv"), &mut failures);
        same("presso, global test", "default_presso.presso_global.tsv", &key, Some(s), global, &mut failures);
        same("presso, outlier test", "default_presso.presso_outliers.tsv", &key, Some(s), read("default_presso.exact.presso_outliers.tsv"), &mut failures);
        units += 1;
    }
    if pairs.len() != 1 { failures.push("presso: the table of the self-test has one pair".into()); }

    // harmonise: three outcomes; the pairs one by one give the rows of the call on the whole table
    go("harmonise --without % --exposure @/harmonise.exposure.tsv --outcome @/harmonise.outcome.tsv --action 2 --out @/default_harmonise");
    go("harmonise --exact --exposure @/harmonise.exposure.tsv --outcome @/harmonise.outcome.tsv --action 2 --out @/default_harmonise.exact");
    match (read("default_harmonise.harmonised.tsv"), read("default_harmonise.exact.harmonised.tsv")) {
        (Some(a), Some(b)) => {
            let rows = |t: &Raw| { let mut v: Vec<Vec<String>> = (0..t.nrow()).map(|r| t.cols.iter().map(|c| c[r].text.clone()).collect()).collect(); v.sort(); v };
            if a.names != b.names || rows(&a) != rows(&b) || a.nrow() == 0 { failures.push("harmonise: the pairs one by one do not give the rows of harmonise_data() on the whole tables".into()); }
            units += 1;
        }
        _ => failures.push("harmonise in the default mode: no table".into()),
    }

    // clump: every id alone
    go("clump --without % --bfile @/panel --in @/clump.in.tsv --clump-p 1 --out @/default_clump");
    let (header, ids) = split("clump.in.tsv", &["id"])?;
    for (k, (id, lines)) in ids.iter().enumerate() {
        write(&format!("default_clump.id{k}.tsv"), &header, lines)?;
        go(&format!("clump --exact --bfile @/panel --in @/default_clump.id{k}.tsv --clump-p 1 --out @/default_clump.id{k}"));
        same(&format!("clump, id {}", id[0]), "default_clump.clumped.tsv", &[("id", id[0].as_str())], None, read(&format!("default_clump.id{k}.clumped.tsv")), &mut failures);
        units += 1;
    }
    Ok((units, failures))
}

pub fn selftest(argv: &[String]) -> i32 {
    let a = match crate::args::Args::parse(argv, &["keep"], &[]) { Ok(a) => a, Err(e) => { eprintln!("mr_fast selftest: {e}"); return 2; } };
    let dir = match a.get("keep") {
        Some(d) => d.to_string(),
        None => std::env::temp_dir().join(format!("mr_fast_selftest_{}", std::process::id())).to_string_lossy().into_owned(),
    };
    let result = run_in(&dir).and_then(|f| default_mode(&dir).map(|(units, g)| (units, f.into_iter().chain(g).collect::<Vec<String>>())))
        .and_then(|(units, f)| crate::corrected::run_in(&dir).map(|(n, g)| (units, n, f.into_iter().chain(g).collect::<Vec<String>>())));
    if !a.has("keep") { let _ = std::fs::remove_dir_all(&dir); }
    match result {
        Err(e) => { eprintln!("mr_fast selftest: {e}"); 2 }
        Ok((units, corrections, f)) if f.is_empty() => { println!("selftest: ok ({} calls of the answer key in the exact mode, identical on the bits; the default mode on {units} pairs and ids, each as the exact mode gives it alone with its seed; {corrections} small cases of the corrections, each with the right value where the exact mode shows the error)", steps().len()); 0 }
        Ok((_, _, f)) => { for line in &f { println!("selftest: DIFFERENT {line}"); } println!("selftest: {} checks differ", f.len()); 1 }
    }
}
