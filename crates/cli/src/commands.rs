// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The commands: each reads its tables, calls the port of an original and writes what it
//! returned. No number is computed here. The calls are those of TwoSampleMR 0.7.14
//! (`harmonise_data`, `mr`, `mr_heterogeneity`, `mr_pleiotropy_test`, `mr_singlesnp`,
//! `mr_leaveoneout`, `directionality_test`, `steiger_filtering`, `run_mr_presso`, `mv_multiple`,
//! `mv_residual`, `mv_ivw`, `mv_basic`), MRPRESSO 1.0 (`mr_presso`) and ieugwasr 1.2.1
//! (`ld_clump`, `ld_clump_local`, `ld_matrix_local`), with their argument names and defaults
//! (TwoSampleMR: R/harmonise.R, R/mr.R, R/heterogeneity.R, R/singlesnp.R, R/leaveoneout.R,
//! R/steiger.R, R/steiger_filtering.R, R/other_formats.R, R/multivariable_mr.R; MR-PRESSO:
//! R/mr_presso.R; ieugwasr: R/ld_clump.R, R/ld_matrix.R).
use crate::args::Args;
use crate::session::{Session, SOME_PAIRS_FAILED};
use crate::tables::{cell, fmt_f64, fmt_text, read_frame, write_cells, write_frame, Raw, DOUBLES};
use mr_base::{Frame, Outcome, Value};
use mr_mv::MvDat;
use mr_plink::rnum::as_character;
use mr_plink::Panel;
use mr_rlib::rng::Rng;
use mr_rstats::linalg::Matrix;
use mr_tsmr::mr::{default_heterogeneity_methods, default_methods, Parameters, METHOD_LIST};

pub const USAGE: &str = "mr_fast: Mendelian randomisation with the numbers TwoSampleMR, MR-PRESSO and ieugwasr (PLINK 1.9) return

usage: mr_fast <command> [options]

commands:
  harmonise  harmonise_data(): an exposure table and an outcome table -> the harmonised table
  mr         mr() on a harmonised table, and on request the heterogeneity, pleiotropy,
             single-SNP, leave-one-out and Steiger analyses
  presso     mr_presso() on every exposure-outcome pair of a harmonised table
  mv         mv_multiple(), mv_residual(), mv_ivw(), mv_basic(): several exposures at once
  clump      ld_clump(), ld_clump_local(): PLINK 1.9 --clump on a PLINK reference panel
  ld         ld_matrix_local(): the LD matrix of PLINK 1.9 --r square
  selftest   small inputs and what the originals returned on them, run through the commands
  version

Run 'mr_fast <command> --help' for the options of a command.

Tables are tab-separated text with a header line, with the column names of the R packages:
what data.table::fwrite(dat, sep = \"\\t\", na = \"NA\") writes is the input, and an output
read with fread() is the data frame the R function returns. Nothing is read from stdin, there
is no configuration file, and nothing is asked. An unknown option, or an option given twice,
is an error. On/off options are on when given alone or with true, off with false.

On stderr, 'Warning: <message>' and 'Error: <message>' are the warnings and the error of the
original, in their order; they are also in PREFIX.log with the command line.

exit status: 0 done; 1 done, but some pairs have a message (presso); 2 bad arguments,
unreadable input, or something that is not ported; 3 the original would have stopped (its
message is printed, and nothing is written for that call).
";

pub const HARMONISE_HELP: &str = "mr_fast harmonise: TwoSampleMR::harmonise_data(exposure_dat, outcome_dat, action)

required
  --exposure FILE   exposure_dat: SNP, beta.exposure, se.exposure, effect_allele.exposure,
                    other_allele.exposure, eaf.exposure, id.exposure, exposure, ...
  --outcome FILE    outcome_dat: SNP, beta.outcome, se.outcome, effect_allele.outcome,
                    other_allele.outcome, eaf.outcome, id.outcome, outcome, ...
  --out PREFIX      writes PREFIX.harmonised.tsv and PREFIX.log

options
  --action 2        1, 2 or 3, or one per outcome separated by commas (2,3,1). A number is an R
                    double, as in harmonise_data(action = 2); write 2L for an R integer. The
                    type passes into the column 'action' of the result, as in R.
";

pub const MR_HELP: &str = "mr_fast mr: TwoSampleMR::mr(dat, parameters, method_list) and its sensitivity analyses

required
  --dat FILE        a harmonised table (what harmonise_data() returns) with any number of
                    exposure-outcome pairs
  --out PREFIX      writes PREFIX.mr.tsv, one file per analysis asked for, and PREFIX.log
  --exact           reproduce the R calls on the whole table with R's one random stream:
                    set.seed(S); mr(dat, ...). Required for now: the default mode (one stream per
                    pair, pairs in parallel, a failing pair not stopping the others) is not
                    written yet.
  --seed S          as set.seed(S). Required when a method draws random numbers (the medians,
                    the modes, the Egger bootstrap).

how the work is organised (no result, warning, error or file depends on these)
  --threads N       threads to use; default: as many as the process may use. The calls of the
                    methods are laid out on R's one random stream first and then run side by
                    side, each from the place in the stream where R would start it.
  --plain           one thread and none of the shortcuts that keep the result: the code that
                    follows the originals line by line, against which the shortcuts are tested

mr()
  --mr true                 off (--mr false): only the analyses below are run
  --method-list LIST        methods separated by commas, in the order they are run; default
                            mr_wald_ratio,mr_egger_regression,mr_weighted_median,mr_ivw,
                            mr_simple_mode,mr_weighted_mode (R's default). 'all' is every method
                            of mr_method_list() but mr_raps and mr_ivw_radial.
  --nboot 1000  --phi 1  --penk 20  --alpha 0.05
                            entries of default_parameters(); they also go to the analyses below

further analyses, each the R call on the same table, run in this order after mr() and each
continuing the random stream where the call before it left it
  --heterogeneity           mr_heterogeneity(dat, parameters, method_list)  -> PREFIX.heterogeneity.tsv
    --heterogeneity-method-list LIST    default mr_egger_regression,mr_ivw
  --pleiotropy              mr_pleiotropy_test(dat)                         -> PREFIX.pleiotropy.tsv
  --singlesnp               mr_singlesnp(dat, parameters, single_method, all_method) -> PREFIX.singlesnp.tsv
    --single-method M       default mr_wald_ratio
    --all-method LIST       default mr_ivw,mr_egger_regression
  --leaveoneout             mr_leaveoneout(dat, parameters, method)         -> PREFIX.leaveoneout.tsv
    --leaveoneout-method M  default mr_ivw
  --directionality          directionality_test(dat)                        -> PREFIX.directionality.tsv
  --steiger-filtering       steiger_filtering(dat)                          -> PREFIX.steiger_filtering.tsv

A call on which the original stops prints its message, writes no file and gives exit status 3;
the calls after it are still run. A call that returns NULL (directionality_test without sample
sizes) writes no file. A result without columns (no pair has a kept variant) is an empty file.
Not ported, as in R on the reference platform: mr_raps, mr_ivw_radial, mr_meta_fixed,
mr_meta_random.
";

pub const PRESSO_HELP: &str = "mr_fast presso: MRPRESSO::mr_presso() on every exposure-outcome pair of a harmonised table

required
  --dat FILE        a harmonised table: id.exposure, id.outcome, beta.exposure, se.exposure,
                    beta.outcome, se.outcome, mr_keep (and SNP, exposure, outcome if there)
  --out PREFIX      writes PREFIX.presso.tsv, PREFIX.presso_global.tsv,
                    PREFIX.presso_outliers.tsv and PREFIX.log
  --exact           reproduce the R calls. Required for now: the default mode (one random stream
                    per pair derived from the seed and the pair, pairs in parallel) is not
                    written yet.
  --seed S          the argument seed of mr_presso (set.seed(S) at the start of every pair)

For each pair, in the order in which (id.exposure, id.outcome) first appear, the call is
  mr_presso(BetaOutcome = \"beta.outcome\", BetaExposure = \"beta.exposure\", SdOutcome = \"se.outcome\",
            SdExposure = \"se.exposure\", OUTLIERtest, DISTORTIONtest, data = <the rows of the pair
            with mr_keep TRUE>, NbDistribution, SignifThreshold, seed = S)
A pair on which the original stops has its message in the column 'message' of
PREFIX.presso_global.tsv and does not stop the others; the exit status is then 1. On stderr a
line 'mr_fast: pair <its ids, separated by tabs>' stands before the warnings of a pair, and
'mr_fast: stopped: <message>' after them when it stopped.

options (names and defaults of mr_presso)
  --OUTLIERtest false       --DISTORTIONtest false
  --NbDistribution 1000     --SignifThreshold 0.05
  --all-rows                use the rows with mr_keep FALSE too (mr_presso called on the table as
                            it is; the column mr_keep is then not needed)
  --run-mr-presso           instead: set.seed(S); TwoSampleMR::run_mr_presso(dat, NbDistribution,
                            SignifThreshold). One random stream runs through the pairs, both tests
                            are on, the rows of a pair are selected by the columns exposure and
                            outcome, and the first pair that stops stops the call (exit status 3).
  --threads N               how many threads may be used (default: all the process may use). The
                            pairs are computed side by side, and a pair uses the threads that
                            are left for its simulations; with --run-mr-presso the pairs follow
                            one another (they share one random stream) and each uses N threads.
                            The tables, the warnings and their order do not depend on N.
  --plain                   one thread and none of the shortcuts that keep the result: the
                            reference the shortcuts are tested against. Same output, slower.

output
  PREFIX.presso.tsv           two rows per pair (Raw, Outlier-corrected): 'Main MR results'
  PREFIX.presso_global.tsv    one row per pair: the global test (RSSobs, Pvalue), the distortion
                              test (the outliers' places among the rows used, separated by
                              commas, or the text mr_presso gives; coefficient; p-value), message
  PREFIX.presso_outliers.tsv  one row per variant of a pair whose outlier test was run: 'row' is
                              the number of the row in --dat, then SNP, RSSobs, Pvalue
P-values are written as mr_presso returns them: a p-value of 0 is the text '<' and its bound.
";

pub const MV_HELP: &str = "mr_fast mv: TwoSampleMR::mv_multiple(), mv_residual(), mv_ivw(), mv_basic(), mv_harmonise_data()

required
  --exposures FILE  one row per variant and exposure: SNP, id.exposure, exposure,
                    beta.exposure, se.exposure, pval.exposure
  --outcome FILE    one row per variant: SNP, id.outcome, outcome, beta.outcome, se.outcome,
                    pval.outcome
  --out PREFIX      writes PREFIX.mv.tsv (the table 'result'), PREFIX.mv_marginal_outcome.tsv
                    (mv_residual, mv_basic) and PREFIX.mv_plots.tsv (the data and the axis labels
                    of the plots mv_ivw and mv_basic make), and PREFIX.log

Without --harmonise the two tables are taken as harmonised already: every exposure has the
variants of the outcome table, in its order, and all effects are for the same allele. They
become the list mvdat (exposure_beta, exposure_se, exposure_pval: variants by exposures, the
exposures in the order in which they first appear) that mv_harmonise_data() returns.

options (names and defaults of the R functions)
  --function mv_multiple    or mv_residual, mv_ivw, mv_basic, mv_harmonise_data
  --intercept false         mv_multiple, mv_residual
  --instrument-specific false
  --pval-threshold 5e-08
  --harmonise               the tables are exposure_dat (as mv_extract_exposures() gives it, with
                            the allele and frequency columns) and outcome_dat, and
                            mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness)
                            builds mvdat first. Its warnings come first, and when it stops,
                            nothing is written (exit status 3).
    --harmonise-strictness 2

--function mv_harmonise_data stops after that step and writes the list mvdat as tables:
  PREFIX.mvdat_exposures.tsv  the three matrices, one row per variant and exposure, exposure by
                              exposure in the order of their columns
  PREFIX.mvdat_outcome.tsv    outcome_beta, outcome_se, outcome_pval, one row per variant
  PREFIX.mvdat_expname.tsv, PREFIX.mvdat_outname.tsv    the tables expname and outname
The first two are tables that --exposures and --outcome take (without --harmonise), when the
exposure ids are not missing and there is one outcome.
";

pub const CLUMP_HELP: &str = "mr_fast clump: ieugwasr::ld_clump() and ld_clump_local(), that is PLINK 1.9 --clump

required
  --bfile PREFIX    the reference panel, a PLINK 1 binary fileset (PREFIX.bed, .bim, .fam)
  --in FILE         a table with the columns rsid and pval, and id for ld_clump
  --out PREFIX      writes PREFIX.clumped.tsv (the rows of the table that are index variants)
                    and PREFIX.log

options (names and defaults of ld_clump)
  --function ld_clump       one clumping per value of the column id, the panel read once; an id
                            with a single row keeps it without asking PLINK, as in R.
                            ld_clump_local: one clumping of the whole table, whatever its ids.
  --clump-kb 10000  --clump-r2 0.001  --clump-p 0.99
  --plink-files             with ld_clump_local: also PREFIX.clumped, PLINK's own file byte for
                            byte, and PREFIX.plink.log, the lines of PLINK's log that do not
                            depend on the machine ({in} stands for the name of the temporary
                            file ieugwasr gives PLINK)
  --threads N               how many threads may be used (default: all the process may use);
                            the ids, and within one clumping the chromosomes, are worked on
                            side by side. Nothing that is written depends on N.
  --plain                   one thread and none of the shortcuts that keep the result (the
                            path the shortcuts are tested against); slower, the same files

In the message of ld_clump_local when PLINK fails, {log} stands for the end of PLINK's log.
";

pub const LD_HELP: &str = "mr_fast ld: ieugwasr::ld_matrix_local(), that is PLINK 1.9 --r square

required
  --bfile PREFIX    the reference panel, a PLINK 1 binary fileset (PREFIX.bed, .bim, .fam)
  --variants FILE   one variant name per line, no header
  --out PREFIX      writes PREFIX.ld.tsv and PREFIX.log

options
  --with-alleles true       name the variants variant_allele1_allele2 (R's default), or by
                            their name alone (false)
  --plink-files             also PREFIX.ld, PLINK's own file byte for byte (six significant
                            digits), and PREFIX.plink.log
  --threads N               how many threads may be used (default: all the process may use).
                            Nothing that is written depends on N.
  --plain                   one thread and none of the shortcuts that keep the result (the
                            path the shortcuts are tested against); slower, the same files

PREFIX.ld.tsv has the names in its first column and in its header; the variants are those the
panel has, in the order of the panel. The numbers are what R reads from PLINK's file. In the
warning of the original when PLINK writes no file, {tmp} stands for R's temporary file.
";

const NOT_EXACT: &str = "the default mode (one random stream per pair, pairs in parallel, a failing pair not stopping the others) is not written yet: give --exact, which reproduces the R call on the whole table with R's one random stream";

/// The directory of `--out` is made if it is not there.
fn prepare(out: &str, suffixes: &[&str]) -> Result<(), String> {
    if out.is_empty() { return Err("--out: an empty prefix".into()); }
    if let Some(dir) = std::path::Path::new(out).parent() {
        if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?; }
    }
    // what an earlier run left under these names is not the result of this one
    for s in suffixes { let _ = std::fs::remove_file(format!("{out}.{s}")); }
    Ok(())
}

/// One call of an original whose value is a data frame: its messages, and its table.
fn emit(s: &mut Session, call: &str, o: Outcome, path: &str) -> Result<(), String> {
    match s.take(call, o) {
        Some(Value::Frame(f)) => { write_frame(path, &f)?; s.wrote(path, f.nrow()); }
        Some(Value::Null) => s.say(&format!("{call} returned NULL: {path} is not written")),
        Some(_) => return Err(format!("{call} returned a value that is not a table")),
        None => s.say(&format!("{call} stopped: {path} is not written")),
    }
    Ok(())
}

// ---- harmonise ----

/// `--action`: R numbers separated by commas; `2L` is an integer, and one double makes the
/// vector double, as `c()` does.
fn parse_action(text: &str) -> Result<Value, String> {
    let bad = || format!("--action: '{text}' is not a whole number or several separated by commas (2, 2L, 1,2,3)");
    let mut ints: Vec<i32> = Vec::new();
    let mut all_integer = true;
    for part in text.split(',') {
        let (digits, integer) = match part.strip_suffix('L') { Some(d) => (d, true), None => (part, false) };
        ints.push(digits.parse::<i32>().map_err(|_| bad())?);
        all_integer &= integer;
    }
    Ok(if all_integer { Value::int(ints) } else { Value::dbl(ints.iter().map(|&i| i as f64).collect()) })
}

pub fn harmonise(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["exposure", "outcome", "out", "action"], &[])?;
    let (e, o, out) = (a.need("exposure")?, a.need("outcome")?, a.need("out")?);
    let action = parse_action(a.get("action").unwrap_or("2"))?;
    let (e, o) = (read_frame(e)?, read_frame(o)?);
    prepare(out, &["harmonised.tsv"])?;
    let res = mr_tsmr::harmonise::harmonise_data_typed(&e, &o, &action);
    emit(s, "harmonise_data(exposure_dat, outcome_dat, action)", res, &format!("{out}.harmonised.tsv"))?;
    s.write_log(out)
}

// ---- mr ----

/// The methods that draw nothing from the random stream (docs/ORIGINALS.md). Any other
/// method asks for `--seed`.
const NO_DRAWS: [&str; 14] = ["mr_wald_ratio", "mr_two_sample_ml", "mr_egger_regression", "mr_ivw", "mr_ivw_mre", "mr_ivw_fe", "mr_sign",
    "mr_uwr", "mr_grip", "mr_meta_fixed_simple", "mr_meta_fixed", "mr_meta_random", "mr_ivw_radial", "mr_raps"];

fn refs(v: &[String]) -> Vec<&str> { v.iter().map(|s| s.as_str()).collect() }
fn owned(v: Vec<&str>) -> Vec<String> { v.into_iter().map(|s| s.to_string()).collect() }

pub fn mr(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["dat", "out", "seed", "method-list", "nboot", "phi", "penk", "alpha", "heterogeneity-method-list", "single-method", "all-method", "leaveoneout-method", "threads"],
        &["exact", "mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger-filtering", "plain"])?;
    let (dat, out) = (a.need("dat")?, a.need("out")?);
    if !a.flag("exact", false) { return Err(NOT_EXACT.into()); }
    let run = |k: &str| a.flag(k, k == "mr");
    if !["mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger-filtering"].iter().any(|k| run(k)) {
        return Err("--mr false and no analysis asked for: nothing to run".into());
    }
    for (option, of) in [("method-list", "mr"), ("heterogeneity-method-list", "heterogeneity"), ("single-method", "singlesnp"), ("all-method", "singlesnp"), ("leaveoneout-method", "leaveoneout")] {
        if a.has(option) && !run(of) { return Err(format!("--{option} is given, but --{of} is off")); }
    }
    let par = {
        let d = Parameters::default();
        Parameters { nboot: a.usize("nboot", d.nboot)?, phi: a.f64("phi", d.phi)?, penk: a.f64("penk", d.penk)?, alpha: a.f64("alpha", d.alpha)?, ..d }
    };
    let method_list = match a.get("method-list") {
        None => owned(default_methods()),
        Some("all") => owned(METHOD_LIST.iter().map(|m| m.obj).filter(|m| *m != "mr_raps" && *m != "mr_ivw_radial").collect()),
        Some(_) => a.list("method-list").unwrap(),
    };
    let het_list = a.list("heterogeneity-method-list").unwrap_or_else(|| owned(default_heterogeneity_methods()));
    let single = a.get("single-method").unwrap_or("mr_wald_ratio").to_string();
    let all_method = a.list("all-method").unwrap_or_else(|| owned(vec!["mr_ivw", "mr_egger_regression"]));
    let loo = a.get("leaveoneout-method").unwrap_or("mr_ivw").to_string();
    let seed = a.seed()?;
    // how the calls are organised: it changes no result, no message and no file
    let speed = mr_tsmr::mr::Speed::new(a.plain(), a.threads()?);
    if seed.is_none() {
        let mut used: Vec<&str> = Vec::new();
        if run("mr") { used.extend(refs(&method_list)); }
        if run("heterogeneity") { used.extend(refs(&het_list)); }
        if run("singlesnp") { used.push(&single); used.extend(refs(&all_method)); }
        if run("leaveoneout") { used.push(&loo); }
        // a name that is no method stops the original before it draws
        if let Some(m) = used.iter().find(|m| !NO_DRAWS.contains(m) && mr_tsmr::mr::method_fn(m).is_ok()) {
            return Err(format!("--seed is required with --exact: {m} draws random numbers"));
        }
    }
    let dat = read_frame(dat)?;
    prepare(out, &["mr.tsv", "heterogeneity.tsv", "pleiotropy.tsv", "singlesnp.tsv", "leaveoneout.tsv", "directionality.tsv", "steiger_filtering.tsv"])?;
    // set.seed(S); without a seed no call draws
    let mut rng = Rng::set_seed(seed.unwrap_or(0));
    if run("mr") {
        let (o, note) = mr_tsmr::mr::mr_with(&dat, &par, &refs(&method_list), &mut rng, &speed);
        if let Some(n) = note { s.say(&n); }
        emit(s, "mr(dat, parameters, method_list)", o, &format!("{out}.mr.tsv"))?;
    }
    if run("heterogeneity") {
        let (o, note) = mr_tsmr::sensitivity::mr_heterogeneity_with(&dat, &par, &refs(&het_list), &mut rng, &speed);
        if let Some(n) = note { s.say(&n); }
        emit(s, "mr_heterogeneity(dat, parameters, method_list)", o, &format!("{out}.heterogeneity.tsv"))?;
    }
    if run("pleiotropy") {
        emit(s, "mr_pleiotropy_test(dat)", mr_tsmr::sensitivity::mr_pleiotropy_test(&dat), &format!("{out}.pleiotropy.tsv"))?;
    }
    if run("singlesnp") {
        let (o, note) = mr_tsmr::sensitivity::mr_singlesnp_with(&dat, &par, &single, &refs(&all_method), &mut rng, &speed);
        if let Some(n) = note { s.say(&n); }
        emit(s, "mr_singlesnp(dat, parameters, single_method, all_method)", o, &format!("{out}.singlesnp.tsv"))?;
    }
    if run("leaveoneout") {
        let (o, note) = mr_tsmr::sensitivity::mr_leaveoneout_with(&dat, &par, &loo, &mut rng, &speed);
        if let Some(n) = note { s.say(&n); }
        emit(s, "mr_leaveoneout(dat, parameters, method)", o, &format!("{out}.leaveoneout.tsv"))?;
    }
    if run("directionality") {
        emit(s, "directionality_test(dat)", mr_tsmr::steiger::directionality_test(&dat), &format!("{out}.directionality.tsv"))?;
    }
    if run("steiger-filtering") {
        emit(s, "steiger_filtering(dat)", mr_tsmr::steiger::steiger_filtering(&dat), &format!("{out}.steiger_filtering.tsv"))?;
    }
    s.write_log(out)
}

// ---- presso ----

/// A table built row by row from fields that are already formatted.
struct Rows {
    names: Vec<String>,
    rows: Vec<Vec<String>>,
}
impl Rows {
    fn new(names: Vec<String>) -> Rows { Rows { names, rows: Vec::new() } }
    fn write(&self, s: &mut Session, path: &str) -> Result<(), String> {
        let cols: Vec<Vec<String>> = (0..self.names.len()).map(|j| self.rows.iter().map(|r| r[j].clone()).collect()).collect();
        write_cells(path, &self.names, &cols)?;
        s.wrote(path, self.rows.len());
        Ok(())
    }
}

/// An element of a list, or a column of a data frame.
fn item<'a>(v: &'a Value, name: &str) -> Option<&'a Value> {
    match v {
        Value::List(items) => items.iter().find(|(n, _)| n == name).map(|(_, v)| v),
        Value::Frame(f) => f.get(name),
        _ => None,
    }
}
fn first(v: Option<&Value>) -> String { v.filter(|v| !v.is_empty()).map(|v| cell(v, 0)).unwrap_or_else(|| "NA".into()) }

/// A value of an id column as `==` and `duplicated` compare it: text, None for a missing value.
fn key_at(v: &Value, i: usize) -> Option<String> {
    match v {
        Value::Str(x, _) => x[i].clone(),
        Value::Int(x, _) => x[i].map(|k| k.to_string()),
        Value::Lgl(x, _) => x[i].map(|b| if b { "TRUE".to_string() } else { "FALSE".to_string() }),
        Value::Dbl(x, _) => if x[i].is_nan() { None } else { Some(as_character(x[i])) },
        _ => None,
    }
}

const MAIN_COLUMNS: [&str; 6] = ["Exposure", "MR Analysis", "Causal Estimate", "Sd", "T-stat", "P-value"];
const GLOBAL_COLUMNS: [&str; 6] = ["Global Test RSSobs", "Global Test Pvalue", "Distortion Test Outliers Indices", "Distortion Test Distortion Coefficient", "Distortion Test Pvalue", "message"];

struct PressoTables {
    main: Rows,
    global: Rows,
    outliers: Rows,
}
impl PressoTables {
    /// `ids`: the names of the columns of `dat` that say which pair a row belongs to.
    fn new(ids: &[String], with_snp: bool) -> PressoTables {
        let with = |more: &[&str]| ids.iter().cloned().chain(more.iter().map(|s| s.to_string())).collect::<Vec<_>>();
        let out: Vec<&str> = if with_snp { vec!["row", "SNP", "RSSobs", "Pvalue"] } else { vec!["row", "RSSobs", "Pvalue"] };
        PressoTables { main: Rows::new(with(&MAIN_COLUMNS)), global: Rows::new(with(&GLOBAL_COLUMNS)), outliers: Rows::new(with(&out)) }
    }
    /// What `mr_presso` returned for one pair. `ids` are the fields that name the pair, `snp`
    /// gives the name of the variant in a row of `dat` (numbered from 1).
    fn add(&mut self, ids: &[String], v: &Value, snp: Option<&dyn Fn(&str) -> String>) {
        let with = |more: Vec<String>| ids.iter().cloned().chain(more).collect::<Vec<_>>();
        if let Some(Value::Frame(main)) = item(v, "Main MR results") {
            for r in 0..main.nrow() {
                self.main.rows.push(with(MAIN_COLUMNS.iter().map(|c| main.get(c).map(|col| cell(col, r)).unwrap_or_else(|| "NA".into())).collect()));
            }
        }
        let res = item(v, "MR-PRESSO results");
        let global = res.and_then(|r| item(r, "Global Test"));
        let distortion = res.and_then(|r| item(r, "Distortion Test"));
        // the places of the outliers among the rows used: several numbers in one field
        let indices = match distortion.and_then(|d| item(d, "Outliers Indices")) {
            Some(Value::Int(x, _)) => x.iter().map(|k| k.map(|k| k.to_string()).unwrap_or_else(|| "NA".into())).collect::<Vec<_>>().join(","),
            other => first(other),
        };
        self.global.rows.push(with(vec![
            first(global.and_then(|g| item(g, "RSSobs"))), first(global.and_then(|g| item(g, "Pvalue"))), indices,
            first(distortion.and_then(|d| item(d, "Distortion Coefficient"))), first(distortion.and_then(|d| item(d, "Pvalue"))), "NA".into()]));
        if let Some(Value::Frame(f)) = res.and_then(|r| item(r, "Outlier Test")) {
            for r in 0..f.nrow() {
                let row = f.rownames.as_ref().map(|n| n[r].clone()).unwrap_or_else(|| (r + 1).to_string());
                let mut fields = vec![fmt_text(&row)];
                if let Some(snp) = snp { fields.push(snp(&row)); }
                for name in ["RSSobs", "Pvalue"] { fields.push(f.get(name).map(|c| cell(c, r)).unwrap_or_else(|| "NA".into())); }
                self.outliers.rows.push(with(fields));
            }
        }
    }
    /// A pair on which the original stopped.
    fn failed(&mut self, ids: &[String], message: &str) {
        let mut row: Vec<String> = ids.to_vec();
        row.extend(std::iter::repeat_n("NA".to_string(), GLOBAL_COLUMNS.len() - 1));
        row.push(fmt_text(&message.replace('\n', "\\n")));
        self.global.rows.push(row);
    }
    fn write(&self, s: &mut Session, out: &str) -> Result<(), String> {
        self.main.write(s, &format!("{out}.presso.tsv"))?;
        self.global.write(s, &format!("{out}.presso_global.tsv"))?;
        self.outliers.write(s, &format!("{out}.presso_outliers.tsv"))
    }
}

pub fn presso(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["dat", "out", "seed", "NbDistribution", "SignifThreshold", "threads"], &["exact", "OUTLIERtest", "DISTORTIONtest", "all-rows", "run-mr-presso", "plain"])?;
    let (threads, plain) = (a.threads()?, a.plain());
    let (dat, out) = (a.need("dat")?, a.need("out")?);
    if !a.flag("exact", false) { return Err(NOT_EXACT.into()); }
    let Some(seed) = a.seed()? else { return Err("--seed is required with --exact: mr_presso draws random numbers".into()); };
    let (nb, thr) = (a.f64("NbDistribution", 1000.0)?, a.f64("SignifThreshold", 0.05)?);
    let wrapper = a.flag("run-mr-presso", false);
    if wrapper { for k in ["OUTLIERtest", "DISTORTIONtest", "all-rows"] { if a.has(k) { return Err(format!("--{k} cannot be given with --run-mr-presso (run_mr_presso has no such argument)")); } } }
    let dat = read_frame(dat)?;
    let n = dat.nrow();
    let (Some(id_e), Some(id_o)) = (dat.get("id.exposure"), dat.get("id.outcome")) else { return Err("--dat: the columns id.exposure and id.outcome are needed".into()); };
    let all_rows = a.flag("all-rows", false);
    let keep: Vec<bool> = match dat.get("mr_keep") {
        _ if all_rows => vec![true; n],
        Some(Value::Lgl(v, _)) => v.iter().map(|k| *k == Some(true)).collect(),
        Some(_) if !wrapper => return Err("--dat: the column mr_keep is not TRUE/FALSE".into()),
        None if !wrapper => return Err("--dat: the column mr_keep is needed (with --all-rows every row is used)".into()),
        _ => vec![true; n], // run_mr_presso stops by itself
    };
    prepare(out, &["presso.tsv", "presso_global.tsv", "presso_outliers.tsv"])?;
    let id_names: Vec<String> = ["id.exposure", "id.outcome", "exposure", "outcome"].iter().filter(|c| dat.get(c).is_some()).map(|c| c.to_string()).collect();
    let ids_of = |row: usize| -> Vec<String> { id_names.iter().map(|c| cell(dat.get(c).unwrap(), row)).collect() };
    let snp_col = dat.get("SNP");
    let snp_of = |row: &str| -> String { row.parse::<usize>().ok().filter(|&r| r >= 1 && r <= n).and_then(|r| snp_col.map(|c| cell(c, r - 1))).unwrap_or_else(|| "NA".into()) };
    let snp: Option<&dyn Fn(&str) -> String> = if snp_col.is_some() { Some(&snp_of) } else { None };
    let mut tables = PressoTables::new(&id_names, snp_col.is_some());
    // the pairs in the order in which they first appear, and the rows of each
    let mut pairs: Vec<((Option<String>, Option<String>), Vec<usize>)> = Vec::new();
    let mut place: std::collections::HashMap<(Option<String>, Option<String>), usize> = std::collections::HashMap::new();
    for i in 0..n {
        if wrapper && !keep[i] { continue; } // run_mr_presso looks for the pairs among the kept rows
        let k = (key_at(id_e, i), key_at(id_o, i));
        let p = *place.entry(k.clone()).or_insert_with(|| { pairs.push((k, Vec::new())); pairs.len() - 1 });
        pairs[p].1.push(i);
    }
    if wrapper {
        let o = if plain { mr_presso::run_mr_presso(&dat, nb, thr, &mut Rng::set_seed(seed)) }
                else { mr_presso::run_mr_presso_fast(&dat, nb, thr, &mut mr_presso::Stream::set_seed(seed), threads) };
        match s.take("run_mr_presso(dat, NbDistribution, SignifThreshold)", o) {
            Some(Value::List(results)) => {
                for ((_, v), (_, rows)) in results.iter().zip(&pairs) { tables.add(&ids_of(rows[0]), v, snp); }
                tables.write(s, out)?;
            }
            Some(_) => return Err("run_mr_presso returned a value that is not a list".into()),
            None => s.say("run_mr_presso(dat, NbDistribution, SignifThreshold) stopped: nothing is written"),
        }
        return s.write_log(out);
    }
    let (outlier, distortion) = (a.flag("OUTLIERtest", false), a.flag("DISTORTIONtest", false));
    // mr_presso on the rows of one pair. Every pair starts from set.seed(seed) (mr_presso sets
    // the seed itself), so a pair does not depend on the others.
    let one = |rows: &[usize], inner: usize| -> Outcome {
        let used: Vec<usize> = rows.iter().copied().filter(|&i| keep[i]).collect();
        let mut x = Frame::new();
        for name in ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"] {
            if let Some(v) = dat.get(name) { x.push(name, mr_tsmr::frame_ops::take(v, &used)); }
        }
        // subset() keeps the row names of dat: the numbers of its rows
        x.rownames = Some(used.iter().map(|&i| (i + 1).to_string()).collect());
        if plain { mr_presso::mr_presso(&x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], outlier, distortion, thr, nb, Some(seed), &mut Rng::set_seed(seed)) }
        else { mr_presso::mr_presso_fast(&x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], outlier, distortion, thr, nb, Some(seed), &mut mr_presso::Stream::set_seed(seed), inner) }
    };
    // what a pair leaves: its line, its warnings, its rows or its message, in the order of the pairs
    let mut done = |s: &mut Session, rows: &[usize], o: Outcome| {
        let ids = ids_of(rows[0]);
        // which pair the warnings that follow belong to, and which pairs stopped
        if o.warnings.is_empty() && o.value.is_ok() { s.note(&format!("mr_fast: pair {}", ids.join("\t"))); } else { s.say(&format!("pair {}", ids.join("\t"))); }
        for w in &o.warnings { s.warn(w); }
        match &o.value {
            Ok(v) => tables.add(&ids, v, snp),
            Err(m) => { tables.failed(&ids, m); s.raise(SOME_PAIRS_FAILED); s.say(&format!("stopped: {}", m.replace('\n', "\\n"))); }
        }
    };
    let workers = if plain { 1 } else { threads.min(pairs.len()) };
    if workers <= 1 {
        for (_, rows) in &pairs { let o = one(rows, if plain { 1 } else { threads }); done(s, rows, o); }
    } else {
        // The pairs on `workers` threads, each pair with its share of the threads; a pair is
        // taken by the next thread that is free, and what it leaves is written when all
        // pairs before it are written.
        let inner = (threads / workers).max(1);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let (send, receive) = std::sync::mpsc::channel::<(usize, Outcome)>();
        std::thread::scope(|scope| {
            for _ in 0..workers {
                let (send, next, pairs, one) = (send.clone(), &next, &pairs, &one);
                scope.spawn(move || loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    if i >= pairs.len() { break; }
                    if send.send((i, one(&pairs[i].1, inner))).is_err() { break; }
                });
            }
            drop(send);
            let mut waiting: std::collections::BTreeMap<usize, Outcome> = std::collections::BTreeMap::new();
            let mut written = 0;
            for (i, o) in receive {
                waiting.insert(i, o);
                while let Some(o) = waiting.remove(&written) { done(s, &pairs[written].1, o); written += 1; }
            }
        });
    }
    tables.write(s, out)?;
    s.write_log(out)
}

// ---- mv ----

/// The list `mvdat` from two tables that are harmonised already, as
/// validation/golden/make_golden.R builds it: one column per exposure, in the order in which
/// the exposures first appear, the rows of an exposure in the order of the table.
fn mvdat_wide(exposures: &str, outcome: &str) -> Result<MvDat, String> {
    let (er, or) = (Raw::read(exposures)?, Raw::read(outcome)?);
    let (e, o) = (er.typed(&DOUBLES), or.typed(&DOUBLES));
    let text = |raw: &Raw, file: &str, name: &str| -> Result<Vec<String>, String> {
        let col = raw.texts(name).ok_or_else(|| format!("{file}: the column {name} is needed"))?;
        col.into_iter().map(|x| x.ok_or_else(|| format!("{file}: a missing value in the column {name}"))).collect()
    };
    let number = |f: &Frame, file: &str, name: &str| -> Result<Vec<f64>, String> {
        match f.get(name) { Some(Value::Dbl(v, _)) => Ok(v.clone()), _ => Err(format!("{file}: the column {name} is needed")) }
    };
    let (eid, ename, esnp) = (text(&er, exposures, "id.exposure")?, text(&er, exposures, "exposure")?, text(&er, exposures, "SNP")?);
    let (oid, oname, snp) = (text(&or, outcome, "id.outcome")?, text(&or, outcome, "outcome")?, text(&or, outcome, "SNP")?);
    if snp.is_empty() { return Err(format!("{outcome}: no rows")); }
    if oid.iter().any(|x| *x != oid[0]) || oname.iter().any(|x| *x != oname[0]) { return Err(format!("{outcome}: more than one outcome")); }
    let mut ids: Vec<String> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<usize>> = Vec::new();
    for r in 0..eid.len() {
        let k = match ids.iter().position(|i| *i == eid[r]) { Some(k) => k, None => { ids.push(eid[r].clone()); names.push(ename[r].clone()); rows.push(Vec::new()); ids.len() - 1 } };
        if names[k] != ename[r] { return Err(format!("{exposures}: the exposure {} has two names", eid[r])); }
        rows[k].push(r);
    }
    for (id, r) in ids.iter().zip(&rows) {
        if r.len() != snp.len() || r.iter().zip(&snp).any(|(&i, s)| esnp[i] != *s) {
            return Err(format!("{exposures}: the rows of the exposure {id} are not the variants of {outcome} in its order. The tables must be harmonised, with every variant for every exposure (or give --harmonise)"));
        }
    }
    let wide = |name: &str| -> Result<Matrix, String> {
        let v = number(&e, exposures, name)?;
        Ok(Matrix::new(snp.len(), ids.len(), rows.iter().flat_map(|r| r.iter().map(|&i| v[i])).collect()))
    };
    // unique(e[, c("id.exposure", "exposure")]) and the same of the outcome: the columns keep
    // the type they were read with (ids that are whole numbers are integers, as in R)
    let firsts: Vec<usize> = rows.iter().map(|r| r[0]).collect();
    let pick = |f: &Frame, name: &str, at: &[usize]| mr_tsmr::frame_ops::take(f.get(name).unwrap(), at);
    let mut expname = Frame::new();
    expname.push("id.exposure", pick(&e, "id.exposure", &firsts));
    expname.push("exposure", pick(&e, "exposure", &firsts));
    let mut outname = Frame::new();
    outname.push("id.outcome", pick(&o, "id.outcome", &[0]));
    outname.push("outcome", pick(&o, "outcome", &[0]));
    Ok(MvDat {
        exposure_beta: wide("beta.exposure")?, exposure_pval: wide("pval.exposure")?, exposure_se: wide("se.exposure")?,
        snp: Some(snp), id_exposure: ids,
        outcome_beta: number(&o, outcome, "beta.outcome")?, outcome_pval: number(&o, outcome, "pval.outcome")?, outcome_se: number(&o, outcome, "se.outcome")?,
        expname, outname,
    })
}

/// The list `mvdat` as tables: the three matrices as one row per variant and exposure
/// (exposure by exposure, in the order of their columns), the vectors of the outcome as one row
/// per variant, and the two small tables `expname` and `outname` as they are.
fn write_mvdat(s: &mut Session, out: &str, d: &MvDat) -> Result<(), String> {
    let (n, k) = (d.exposure_beta.nrow, d.exposure_beta.ncol);
    let snp = |i: usize| d.snp.as_ref().map(|v| fmt_text(&v[i])).unwrap_or_else(|| "NA".into());
    // the name of an exposure: the row of expname with the id of the column
    let ids = mr_tsmr::frame_ops::as_character(&d.expname.cols[0].1).unwrap_or_default();
    let name_of = |id: &str| ids.iter().position(|v| v.as_deref() == Some(id)).map(|r| cell(&d.expname.cols[1].1, r)).unwrap_or_else(|| "NA".into());
    let mut e = Rows::new(["SNP", "id.exposure", "exposure", "beta.exposure", "se.exposure", "pval.exposure"].iter().map(|s| s.to_string()).collect());
    for j in 0..k {
        for i in 0..n {
            e.rows.push(vec![snp(i), fmt_text(&d.id_exposure[j]), name_of(&d.id_exposure[j]),
                fmt_f64(d.exposure_beta.data[j * n + i]), fmt_f64(d.exposure_se.data[j * n + i]), fmt_f64(d.exposure_pval.data[j * n + i])]);
        }
    }
    e.write(s, &format!("{out}.mvdat_exposures.tsv"))?;
    // a vector the original does not return (an outcome table without p-values) is no column
    let mut names = vec!["SNP".to_string(), "id.outcome".to_string(), "outcome".to_string()];
    let one = d.outname.nrow() == 1;
    let mut cols: Vec<Vec<String>> = vec![(0..n).map(snp).collect(),
        (0..n).map(|_| if one { cell(&d.outname.cols[0].1, 0) } else { "NA".into() }).collect(), (0..n).map(|_| if one { cell(&d.outname.cols[1].1, 0) } else { "NA".into() }).collect()];
    for (name, v) in [("beta.outcome", &d.outcome_beta), ("se.outcome", &d.outcome_se), ("pval.outcome", &d.outcome_pval)] {
        if v.len() == n { names.push(name.to_string()); cols.push(v.iter().map(|&x| fmt_f64(x)).collect()); }
    }
    let path = format!("{out}.mvdat_outcome.tsv");
    write_cells(&path, &names, &cols)?;
    s.wrote(&path, n);
    for (frame, suffix) in [(&d.expname, "mvdat_expname.tsv"), (&d.outname, "mvdat_outname.tsv")] {
        let path = format!("{out}.{suffix}");
        write_frame(&path, frame)?;
        s.wrote(&path, frame.nrow());
    }
    Ok(())
}

pub fn mv(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["exposures", "outcome", "out", "function", "pval-threshold", "harmonise-strictness"], &["intercept", "instrument-specific", "harmonise"])?;
    let (exposures, outcome, out) = (a.need("exposures")?, a.need("outcome")?, a.need("out")?);
    let function = a.get("function").unwrap_or("mv_multiple");
    let two = match function {
        "mv_multiple" | "mv_residual" => true,
        "mv_ivw" | "mv_basic" | "mv_harmonise_data" => false,
        other => return Err(format!("--function: '{other}' is not mv_multiple, mv_residual, mv_ivw, mv_basic or mv_harmonise_data")),
    };
    if !two { for k in ["intercept", "instrument-specific"] { if a.has(k) { return Err(format!("--{k}: {function} has no such argument")); } } }
    let only_harmonise = function == "mv_harmonise_data";
    if only_harmonise && a.has("pval-threshold") { return Err("--pval-threshold: mv_harmonise_data has no such argument".into()); }
    if only_harmonise && a.get("harmonise") == Some("false") { return Err("--function mv_harmonise_data with --harmonise false".into()); }
    let harmonise = only_harmonise || a.flag("harmonise", false);
    let (intercept, specific, threshold) = (a.flag("intercept", false), a.flag("instrument-specific", false), a.f64("pval-threshold", 5e-8)?);
    if a.has("harmonise-strictness") && !harmonise { return Err("--harmonise-strictness is given, but --harmonise is off".into()); }
    const FILES: [&str; 7] = ["mv.tsv", "mv_marginal_outcome.tsv", "mv_plots.tsv", "mvdat_exposures.tsv", "mvdat_outcome.tsv", "mvdat_expname.tsv", "mvdat_outname.tsv"];
    let mvdat = if harmonise {
        let strictness = match a.get("harmonise-strictness").unwrap_or("2").parse::<i32>() { Ok(v) => v, Err(_) => return Err("--harmonise-strictness: not a whole number".into()) };
        let (e, o) = (read_frame(exposures)?, read_frame(outcome)?);
        prepare(out, &FILES)?;
        let (warnings, mvdat) = mr_mv::mv_harmonise_data(&e, &o, strictness);
        s.note("call: mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness)");
        for w in &warnings { s.warn(w); }
        match mvdat {
            Ok(d) => d,
            Err(m) => { s.stop(&m); s.say("mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness) stopped: nothing is written"); return s.write_log(out); }
        }
    } else {
        let d = mvdat_wide(exposures, outcome)?;
        prepare(out, &FILES)?;
        d
    };
    if only_harmonise {
        write_mvdat(s, out, &mvdat)?;
        return s.write_log(out);
    }
    let (call, o) = match function {
        "mv_multiple" => ("mv_multiple(mvdat, intercept, instrument_specific, pval_threshold)", mr_mv::mv_multiple(&mvdat, intercept, specific, threshold)),
        "mv_residual" => ("mv_residual(mvdat, intercept, instrument_specific, pval_threshold)", mr_mv::mv_residual(&mvdat, intercept, specific, threshold)),
        "mv_ivw" => ("mv_ivw(mvdat, pval_threshold)", mr_mv::mv_ivw(&mvdat, threshold)),
        _ => ("mv_basic(mvdat, pval_threshold)", mr_mv::mv_basic(&mvdat, threshold)),
    };
    let Some(v) = s.take(call, o) else {
        s.say(&format!("{call} stopped: nothing is written"));
        return s.write_log(out);
    };
    if let Some(Value::Frame(f)) = item(&v, "result") {
        let path = format!("{out}.mv.tsv");
        write_frame(&path, f)?;
        s.wrote(&path, f.nrow());
    }
    if let Some(Value::Dbl(x, Some(d))) = item(&v, "marginal_outcome") {
        // one row per variant, one column per exposure
        let (n, k) = (d[0], d[1]);
        let with_snp = mvdat.snp.as_ref().map(|s| s.len() == n).unwrap_or(false);
        let mut names: Vec<String> = if with_snp { vec!["SNP".to_string()] } else { Vec::new() };
        let mut cols: Vec<Vec<String>> = if with_snp { vec![mvdat.snp.as_ref().unwrap().iter().map(|s| fmt_text(s)).collect()] } else { Vec::new() };
        for j in 0..k {
            names.push(if k == mvdat.id_exposure.len() { mvdat.id_exposure[j].clone() } else { format!("V{}", j + 1) });
            cols.push((0..n).map(|i| fmt_f64(x[j * n + i])).collect());
        }
        let path = format!("{out}.mv_marginal_outcome.tsv");
        write_cells(&path, &names, &cols)?;
        s.wrote(&path, n);
    }
    if let Some(Value::List(plots)) = item(&v, "plots") {
        let mut t = Rows::new(["plot", "x", "y", "SNP", "outcome", "exposure"].iter().map(|s| s.to_string()).collect());
        for (number, plot) in plots {
            let labels = item(plot, "labels");
            let (x, y) = (first(labels.and_then(|l| item(l, "x"))), first(labels.and_then(|l| item(l, "y"))));
            if let Some(Value::Frame(d)) = item(plot, "data") {
                for r in 0..d.nrow() {
                    let name = d.rownames.as_ref().map(|n| fmt_text(&n[r])).unwrap_or_else(|| "NA".into());
                    t.rows.push(vec![number.clone(), x.clone(), y.clone(), name,
                        d.get("outcome").map(|c| cell(c, r)).unwrap_or_else(|| "NA".into()), d.get("exposure").map(|c| cell(c, r)).unwrap_or_else(|| "NA".into())]);
                }
            }
        }
        t.write(s, &format!("{out}.mv_plots.tsv"))?;
    }
    s.write_log(out)
}

// ---- clump, ld ----

fn open_panel(bfile: &str, run: mr_plink::Run) -> Result<Panel, String> {
    Panel::open_with(bfile, run).map_err(|stop| format!("--bfile {bfile}: PLINK would stop with exit status {}:\n{}", stop.status, stop.log.join("\n")))
}

/// PLINK's own files on request: the file it wrote, and the lines of its log.
fn plink_files(s: &mut Session, out: &str, suffix: &str, file: Option<&[u8]>, status: i32, log: &[String]) -> Result<(), String> {
    s.note(&format!("PLINK exit status: {status}"));
    if let Some(bytes) = file {
        let path = format!("{out}.{suffix}");
        std::fs::write(&path, bytes).map_err(|e| format!("{path}: {e}"))?;
        s.note(&format!("wrote: {path}"));
    }
    let path = format!("{out}.plink.log");
    std::fs::write(&path, log.iter().map(|l| format!("{l}\n")).collect::<String>()).map_err(|e| format!("{path}: {e}"))?;
    s.note(&format!("wrote: {path}"));
    Ok(())
}

pub fn clump(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["bfile", "in", "out", "function", "clump-kb", "clump-r2", "clump-p", "threads"], &["plink-files", "plain"])?;
    let (bfile, input, out) = (a.need("bfile")?, a.need("in")?, a.need("out")?);
    let local = match a.get("function").unwrap_or("ld_clump") {
        "ld_clump" => false,
        "ld_clump_local" => true,
        other => return Err(format!("--function: '{other}' is not ld_clump or ld_clump_local")),
    };
    let with_files = a.flag("plink-files", false);
    if with_files && !local { return Err("--plink-files needs --function ld_clump_local (ld_clump runs PLINK once per id)".into()); }
    let (kb, r2, p) = (a.f64("clump-kb", 10000.0)?, a.f64("clump-r2", 0.001)?, a.f64("clump-p", 0.99)?);
    let run = mr_plink::Run::new(a.threads()?, a.plain());
    // the table and the panel are read side by side; what is said of them keeps its order
    let (dat, panel) = if run.plain || run.threads == 1 { (read_frame(input), None) } else {
        std::thread::scope(|scope| {
            let panel = scope.spawn(|| open_panel(bfile, run));
            (read_frame(input), panel.join().ok())
        })
    };
    let dat = dat?;
    let panel = match panel { Some(p) => p, None => open_panel(bfile, run) }?;
    prepare(out, &["clumped.tsv", "clumped", "plink.log"])?;
    let path = format!("{out}.clumped.tsv");
    if local {
        let (o, plink) = mr_plink::ld_clump_local_run(&dat, kb, r2, p, Ok(&panel), run);
        emit(s, "ld_clump_local(dat, clump_kb, clump_r2, clump_p, bfile)", o, &path)?;
        if let Some(res) = plink.filter(|_| with_files) { plink_files(s, out, "clumped", res.clumped.as_deref(), res.status, &res.log)?; }
    } else {
        emit(s, "ld_clump(dat, clump_kb, clump_r2, clump_p, bfile)", mr_plink::ld_clump_run(&dat, kb, r2, p, &panel, run), &path)?;
    }
    s.write_log(out)
}

pub fn ld(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &["bfile", "variants", "out", "threads"], &["with-alleles", "plink-files", "plain"])?;
    let (bfile, list, out) = (a.need("bfile")?, a.need("variants")?, a.need("out")?);
    let run = mr_plink::Run::new(a.threads()?, a.plain());
    let text = std::fs::read_to_string(list).map_err(|e| format!("{list}: {e}"))?;
    let variants: Vec<&str> = text.lines().map(|l| l.strip_suffix('\r').unwrap_or(l)).filter(|l| !l.is_empty()).collect();
    let panel = open_panel(bfile, run)?;
    prepare(out, &["ld.tsv", "ld", "plink.log"])?;
    let res = mr_plink::ld_matrix_local_run(&variants, a.flag("with-alleles", true), Ok(&panel), run);
    if a.flag("plink-files", false) {
        // the second of ieugwasr's two PLINK runs; when the first one stopped, what PLINK says of the list
        let alone;
        let plink = match &res.plink { Some(p) => p, None => { alone = mr_plink::ld_matrix(&panel, &variants); &alone } };
        plink_files(s, out, "ld", plink.ld.as_deref(), plink.status, &plink.log)?;
    }
    let call = "ld_matrix_local(variants, bfile, with_alleles)";
    let path = format!("{out}.ld.tsv");
    match s.take(call, res.outcome) {
        Some(Value::Dbl(x, Some(d))) if !run.plain => {
            // what write_cells writes for this matrix. A cell and its mirror image hold the
            // same number: it is formatted once (the cells on and above the diagonal, row by
            // row), and the rows are put together side by side.
            let m = d[0];
            let mut bytes = std::iter::once("variant").chain(res.names.iter().map(|n| n.as_str())).map(fmt_text).collect::<Vec<_>>().join("\t").into_bytes();
            bytes.push(b'\n');
            let pieces = run.threads.min(m / 64).max(1);
            fn side_by_side<T: Send>(m: usize, pieces: usize, row: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
                std::thread::scope(|scope| {
                    let handles: Vec<_> = (0..pieces).map(|k| scope.spawn(move || (m * k / pieces..m * (k + 1) / pieces).map(row).collect::<Vec<T>>())).collect();
                    handles.into_iter().flat_map(|h| h.join().expect("a thread of the table")).collect()
                })
            }
            // row i: the texts of the cells (i, i), ..., (i, m - 1) end to end, and where each starts
            let upper: Vec<(String, Vec<u32>)> = side_by_side(m, pieces, &|i| {
                let (mut text, mut at) = (String::new(), Vec::with_capacity(m - i + 1));
                for j in i..m { at.push(text.len() as u32); text.push_str(&fmt_f64(x[j * m + i])); }
                at.push(text.len() as u32);
                (text, at)
            });
            let parts: Vec<Vec<u8>> = side_by_side(m, pieces, &|i| {
                let mut to: Vec<u8> = Vec::with_capacity(upper[i].0.len() * m / (m - i) + 64);
                to.extend_from_slice(fmt_text(&res.names[i]).as_bytes());
                for j in 0..m {
                    to.push(b'\t');
                    let (a, b) = if i <= j { (i, j) } else { (j, i) };
                    if x[j * m + i].to_bits() == x[b * m + a].to_bits() {
                        let (text, at) = &upper[a];
                        to.extend_from_slice(&text.as_bytes()[at[b - a] as usize..at[b - a + 1] as usize]);
                    } else {
                        to.extend_from_slice(fmt_f64(x[j * m + i]).as_bytes());
                    }
                }
                to.push(b'\n');
                to
            });
            for part in parts { bytes.extend_from_slice(&part); }
            std::fs::write(&path, bytes).map_err(|e| format!("{path}: {e}"))?;
            s.wrote(&path, m);
        }
        Some(v) => {
            let (m, at): (usize, Box<dyn Fn(usize) -> String>) = match &v {
                Value::Int(x, Some(d)) => { let x = x.clone(); (d[0], Box::new(move |i| x[i].map(|k| k.to_string()).unwrap_or_else(|| "NA".into()))) }
                Value::Dbl(x, Some(d)) => { let x = x.clone(); (d[0], Box::new(move |i| fmt_f64(x[i]))) }
                _ => return Err(format!("{call} returned a value that is not a matrix")),
            };
            let mut names = vec!["variant".to_string()];
            names.extend(res.names.iter().cloned());
            let mut cols: Vec<Vec<String>> = vec![res.names.iter().map(|n| fmt_text(n)).collect()];
            for j in 0..m { cols.push((0..m).map(|i| at(j * m + i)).collect()); }
            write_cells(&path, &names, &cols)?;
            s.wrote(&path, m);
        }
        None => s.say(&format!("{call} stopped: {path} is not written")),
    }
    s.write_log(out)
}
