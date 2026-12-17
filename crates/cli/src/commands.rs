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
use crate::mode::{each, frame_rows, groups, id_field, key_at, pair_seed, share, unit_table, Line, Messages, Mode, Stack, CHANGED, DEFAULT_SEED, ERROR, MODE_FLAGS, MODE_VALUES, WARNING};
use crate::session::{Message, Session, SOME_PAIRS_FAILED};
use crate::tables::{cell, fmt_f64, fmt_text, read_frame, write_cells, write_frame, Raw, DOUBLES};
use fast_base::{Frame, Outcome, Value};
use mr_fixes::Fixes;
use mr_mv::MvDat;
use mr_plink::Panel;
use fast_rlib::rng::Rng;
use fast_rstats::linalg::Matrix;
use mr_tsmr::frame_ops;
use mr_tsmr::mr::{default_heterogeneity_methods, default_methods, Parameters, Speed, METHOD_LIST};
use std::collections::HashMap;

/// The options of the mode, the same lines in the help of every command.
macro_rules! mode_help { () => { "mode
  --exact           the originals as they are, errors included: every change is off
  --without LIST    default mode only: the changes named are off (names separated by commas;
                    'mr_fast changes' lists them)
" }; }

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
  changes    the changes of the default mode: their names and what each one does
  selftest   small inputs and what the originals returned on them, run through the commands
  version

Run 'mr_fast <command> --help' for the options of a command.

Tables are tab-separated text with a header line, with the column names of the R packages:
what data.table::fwrite(dat, sep = \"\\t\", na = \"NA\") writes is the input, and an output
read with fread() is the data frame the R function returns. Nothing is read from stdin, there
is no configuration file, and nothing is asked. An unknown option, or an option given twice,
is an error. On/off options are on when given alone or with true, off with false.

Two modes. By default the commands give what the originals give, with the changes that
'mr_fast changes' lists: each pair of an exposure and an outcome is computed apart from the
others, with a random stream of its own (the tables state its seed), a pair on which the
original stops does not stop the others, and the errors of the originals are corrected.
--exact gives the originals as they are, bit for bit; --without NAME[,NAME] switches single
changes off.

Messages. With pair-isolation on (the default), mr, presso, harmonise and clump with
ld_clump write PREFIX.messages.tsv for the pairs or ids processed. stderr summarises
their messages. With --exact, 'Warning: <message>' and
'Error: <message>' on stderr are the warnings and the error of the original, in their order.
Both are in PREFIX.log with the command line.

exit status: 0 done; 1 done, but the original stopped on some pairs (or ids), which have no
rows; 2 bad arguments, unreadable input, or something that is not ported; 3 the original
stopped on the call as a whole (its message is printed, and nothing is written for that call).
";

pub const HARMONISE_HELP: &str = concat!("mr_fast harmonise: TwoSampleMR::harmonise_data(exposure_dat, outcome_dat, action)

required
  --exposure FILE   exposure_dat: SNP, beta.exposure, se.exposure, effect_allele.exposure,
                    other_allele.exposure, eaf.exposure, id.exposure, exposure, ...
  --outcome FILE    outcome_dat: SNP, beta.outcome, se.outcome, effect_allele.outcome,
                    other_allele.outcome, eaf.outcome, id.outcome, outcome, ...
  --out PREFIX      writes PREFIX.harmonised.tsv and PREFIX.log

options
  --action 2        1, 2 or 3, or one per outcome separated by commas (2,3,1). A number is an R
                    double, as in harmonise_data(action = 2); write 2L for an R integer. The
                    type passes into the column 'action' of the result, as in R. Several
                    actions go to the outcomes in the order harmonise_data() gives them: that
                    of their first rows after the two tables are merged and sorted by SNP.
  --threads N       threads to use (default: as many as the process may use); the pairs are
                    harmonised side by side. Nothing that is written depends on N.
  --plain           one thread

", mode_help!(), "
In the default mode (pair-isolation) every pair of an exposure and an outcome that share a
variant is harmonise_data() on the rows of that exposure and that outcome alone. The pairs
follow one another by exposure, then by outcome, each in the order of its first row in its
table (the exact mode: as harmonise_data() orders them, by outcome first). A pair on which
the original stops has no rows; its message and the warnings of every pair are in
PREFIX.messages.tsv (command, analysis, id.exposure, id.outcome, kind, text), stderr has one
line per distinct text, and the exit status is 1. What stops the call before any pair
(--action of a wrong length) is exit status 3, as with --exact.
");

pub const MR_HELP: &str = concat!("mr_fast mr: TwoSampleMR::mr(dat, parameters, method_list) and its sensitivity analyses

required
  --dat FILE        a harmonised table (what harmonise_data() returns) with any number of
                    exposure-outcome pairs
  --out PREFIX      writes PREFIX.mr.tsv, one file per analysis asked for, PREFIX.log, and in
                    the default mode PREFIX.messages.tsv

", mode_help!(), "
the default mode
  Every pair of id.exposure and id.outcome is computed apart from the others, as R computes
  a table that holds the rows of that pair alone (the pair is read as a table of its own).
  seed-per-pair: each analysis of a pair is  set.seed(s); f(dat of the pair)  with the seed
  s of the pair, which the last column 'seed' of every table states. s is made from --seed
  and the two ids as the file has them (text: 007 is not 7): FNV-1a (64 bits) of the text
  '<seed><tab><id.exposure><tab><id.outcome>', its upper 32 bits xor its lower 32 bits, and
  of that the lowest 31 bits. You can reorder whole pairs or change the number of threads.
  Keep the variants within each pair in the same order to reproduce the random draws in R.
  pair-isolation: a pair on which the original stops in an analysis has no rows in the table
  of that analysis and a line in PREFIX.messages.tsv (command, analysis, id.exposure,
  id.outcome, kind, text; kind is error, warning or changed), and the exit status is 1. The
  warnings of every pair are in the same table, and a line of the kind changed where a
  correction altered what --exact gives for the pair (the text starts with its name). stderr
  has one line per distinct text with the number of pairs. A table is written for every
  analysis asked for, also when it is empty.
  The pairs follow one another in the order of their first rows, as in mr().
  --seed S          default 1

the exact mode (--exact)
  The R calls on the whole table with R's one random stream: set.seed(S); mr(dat, ...).
  As with fread(), ids 007 and 7 in a numeric column become one id.
  --seed S          as set.seed(S). Required when a method draws random numbers (the medians,
                    the modes, the Egger bootstrap).

how the work is organised (no result, warning, error or file depends on these, in either mode)
  --threads N       threads to use; default: as many as the process may use. Default mode:
                    the pairs side by side. Exact mode: the calls of the methods are laid out
                    on R's one random stream first and then run side by side, each from the
                    place in the stream where R would start it.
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

further analyses, each the R call on the same table, run in this order after mr(). With
--exact each continues the random stream where the call before it left it; in the default
mode each starts from the seed of the pair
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

With --exact, a call on which the original stops prints its message, writes no file and gives
exit status 3; the calls after it are still run. A call that returns NULL (directionality_test
without sample sizes) writes no file. A result without columns (no pair has a kept variant)
is an empty file. In the default mode a pair for which a call returns NULL has no rows.
With --without seed-per-pair the pairs share one random stream in their order, as in R, and
run one after the other; with --without pair-isolation a pair that stops stops its analysis
(exit status 3). With both the R calls are made on the whole table, as with --exact.
Not ported, as in R on the reference platform: mr_raps, mr_ivw_radial, mr_meta_fixed,
mr_meta_random.
");

pub const PRESSO_HELP: &str = concat!("mr_fast presso: MRPRESSO::mr_presso() on every exposure-outcome pair of a harmonised table

required
  --dat FILE        a harmonised table: id.exposure, id.outcome, beta.exposure, se.exposure,
                    beta.outcome, se.outcome, mr_keep (and SNP, exposure, outcome if there)
  --out PREFIX      writes PREFIX.presso.tsv, PREFIX.presso_global.tsv,
                    PREFIX.presso_outliers.tsv, PREFIX.log, and in the default mode
                    PREFIX.messages.tsv
  --seed S          default mode: default 1; the seed s of a pair is made from S and the ids
                    of the pair (see below). With --exact: required, the argument seed of
                    mr_presso (set.seed(S) at the start of every pair).

", mode_help!(), "
For each pair, in the order in which (id.exposure, id.outcome) first appear, the call is
  mr_presso(BetaOutcome = \"beta.outcome\", BetaExposure = \"beta.exposure\", SdOutcome = \"se.outcome\",
            SdExposure = \"se.exposure\", OUTLIERtest, DISTORTIONtest, data = <the rows of the pair
            with mr_keep TRUE>, NbDistribution, SignifThreshold, seed = s)
Default mode. seed-per-pair: s is the seed of the pair, in the last column 'seed' of every
table: FNV-1a (64 bits) of the text '<S><tab><id.exposure><tab><id.outcome>', its upper 32
bits xor its lower 32 bits, and of that the lowest 31 bits. The pair is read as a table of its
own. Preserve the order of variants within a pair to reproduce the simulations in R.
pair-isolation: a pair on which the original stops has no rows, and a line in
PREFIX.messages.tsv (command, analysis, id.exposure, id.outcome, kind, text; kind is error,
warning or changed); the warnings of every pair are in the same table, stderr has one line
per distinct text with the number of pairs, and the exit status is 1.
With --exact (and with --without seed-per-pair) s is S for every pair. With --exact (and with
--without pair-isolation) a pair on which the original stops has its message in the column
'message' of PREFIX.presso_global.tsv and does not stop the others; the exit status is then
1; on stderr a line 'mr_fast: pair <its ids, separated by tabs>' stands before the warnings
of a pair, and 'mr_fast: stopped: <message>' after them when it stopped.

options (names and defaults of mr_presso)
  --OUTLIERtest false       --DISTORTIONtest false
  --NbDistribution 1000     --SignifThreshold 0.05
  --all-rows                use the rows with mr_keep FALSE too (mr_presso called on the table as
                            it is; the column mr_keep is then not needed)
  --run-mr-presso           instead: set.seed(S); TwoSampleMR::run_mr_presso(dat, NbDistribution,
                            SignifThreshold). Both tests are on, and the rows of a pair are
                            selected by the columns exposure and outcome. With --exact one
                            random stream runs through the pairs, and the first pair that stops
                            stops the call (exit status 3). In the default mode the call is made
                            for each pair alone, after set.seed(s).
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
                              commas, or the text mr_presso gives; coefficient; p-value), and
                              message (not in the default mode, where a pair that stopped has
                              no row)
  PREFIX.presso_outliers.tsv  one row per variant of a pair whose outlier test was run: 'row' is
                              the number of the row in --dat, then SNP, RSSobs, Pvalue
P-values are written as mr_presso returns them: a p-value of 0 is the text '<' and its bound.
");

pub const MV_HELP: &str = concat!("mr_fast mv: TwoSampleMR::mv_multiple(), mv_residual(), mv_ivw(), mv_basic(), mv_harmonise_data()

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

", mode_help!(), "
A call of these functions is one outcome with all its exposures: there are no pairs to keep
apart and no random numbers. When the original stops, its message is printed and nothing is
written (exit status 3), in both modes. In the default mode a correction that altered the
result says so on stderr and in the log: mr_fast: <name>: <what was done>.
");

pub const CLUMP_HELP: &str = concat!("mr_fast clump: ieugwasr::ld_clump() and ld_clump_local(), that is PLINK 1.9 --clump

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
  --beta-col beta  --se-col se
                            the columns of effect and standard error, for clump-tiny-p (below).
                            They are read under these names and written as the input has them;
                            without such columns nothing is asked of them.
  --plink-files             with ld_clump_local: also PREFIX.clumped, PLINK's own file byte for
                            byte, and selected PLINK messages in PREFIX.plink.log (counts,
                            warnings, errors and clumping summary). {in} stands for the
                            temporary file ieugwasr gives PLINK.
  --threads N               how many threads may be used (default: all the process may use);
                            the ids, and within one clumping the chromosomes, are worked on
                            side by side. Nothing that is written depends on N.
  --plain                   one thread and none of the shortcuts that keep the result (the
                            path the shortcuts are tested against); slower, the same files

In the message of ld_clump_local when PLINK fails, {log} stands for the end of PLINK's log.

", mode_help!(), "
P-values that a double cannot hold (clump-tiny-p). A p-value below 4.9e-324 reads as 0, so
the strongest variants of a large study are tied and PLINK takes the first in the panel. In
the default mode such p-values are put in the order in which they are written. For that the
table must hold the p-values as the source file has them (3.9E-1243, as text). A table that
went through R holds 0 there, and then only effect and standard error can help: rows
written as 0 are taken by the larger |beta / se| (--beta-col, --se-col).

In the default mode (pair-isolation) every id of ld_clump is clumped as a table of its rows
alone. An id on which the original stops has no rows; its message and the warnings of every
id are in PREFIX.messages.tsv (command, analysis, id, kind, text), stderr has one line per
distinct text with the number of ids, and the exit status is 1. With --exact the first id
that stops stops the call (exit status 3). ld_clump_local is one clumping: when it stops,
the exit status is 3 in both modes. Where a correction (clump-names, clump-single-variant,
clump-tiny-p) altered what --exact gives, the id has a line of the kind changed
(ld_clump_local: a line mr_fast: <name>: ... on stderr). With clump-single-variant an id with
one row is clumped as any other: its row is kept only when PLINK makes it an index variant,
and an impossible p-value stops that id (and no other).
");

pub const LD_HELP: &str = concat!("mr_fast ld: ieugwasr::ld_matrix_local(), that is PLINK 1.9 --r square

required
  --bfile PREFIX    the reference panel, a PLINK 1 binary fileset (PREFIX.bed, .bim, .fam)
  --variants FILE   one variant name per line, no header
  --out PREFIX      writes PREFIX.ld.tsv and PREFIX.log

options
  --with-alleles true       name the variants variant_allele1_allele2 (R's default), or by
                            their name alone (false)
  --plink-files             also PREFIX.ld, PLINK's own file byte for byte (six significant
                            digits), and selected PLINK messages in PREFIX.plink.log
                            (counts, warnings, errors and LD calculation summary)
  --threads N               how many threads may be used (default: all the process may use).
                            Nothing that is written depends on N.
  --plain                   one thread and none of the shortcuts that keep the result (the
                            path the shortcuts are tested against); slower, the same files

PREFIX.ld.tsv has the names in its first column and in its header; the variants are those the
panel has, in the order of the panel. The numbers are what R reads from PLINK's file. In the
warning of the original when PLINK writes no file, {tmp} stands for R's temporary file.

", mode_help!(), "
No change concerns the LD matrix: the two modes write the same files.
");

/// The directory of `--out` is made if it is not there.
fn prepare(out: &str, suffixes: &[&str]) -> Result<(), String> {
    if out.is_empty() { return Err("--out: an empty prefix".into()); }
    if let Some(dir) = std::path::Path::new(out).parent() {
        if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?; }
    }
    // what an earlier run left under these names is not the result of this one
    for s in suffixes { let _ = std::fs::remove_file(format!("{out}.{s}")); }
    let _ = std::fs::remove_file(format!("{out}.messages.tsv"));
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

/// What one call of the library gave: the outcome of the original's function, a line of the
/// tool itself (step 6: the layout of the random stream did not check), and the lines
/// `mr_fast: <name>: <what was done>` of the changes that altered what the exact mode would
/// have given for this call.
struct Called {
    outcome: Outcome,
    note: Option<String>,
    changed: Vec<String>,
}
impl Called {
    fn of(outcome: Outcome) -> Called { Called { outcome, note: None, changed: Vec::new() } }
    fn corrected(c: mr_tsmr::mr::Corrected) -> Called { Called { outcome: c.outcome, note: c.layout, changed: c.notes } }
}

/// A line of a change as the library returns it, without the name of the tool in front.
fn changed_text(line: &str) -> &str { line.strip_prefix("mr_fast: ").unwrap_or(line) }

/// What a call said beside the original's messages, when the units are not kept apart: on
/// stderr and in the log.
fn say_beside(s: &mut Session, c: &Called) {
    if let Some(n) = &c.note { s.say(n); }
    for line in &c.changed { s.say(changed_text(line)); }
}

/// The lines of one call of a unit for `PREFIX.messages.tsv`: the changes, the warnings in
/// their order, and the error.
fn lines_of(analysis: &'static str, c: &Called, lines: &mut Vec<Line>) {
    for t in &c.changed { lines.push(Line { analysis, kind: CHANGED, text: changed_text(t).to_string() }); }
    for w in &c.outcome.warnings { lines.push(Line { analysis, kind: WARNING, text: w.clone() }); }
    if let Err(m) = &c.outcome.value { lines.push(Line { analysis, kind: ERROR, text: m.clone() }); }
}

/// `--seed` in the default mode: 1 when it is not given, and the log says which.
fn default_seed(a: &Args, s: &mut Session, mode: &Mode) -> Result<i32, String> {
    let given = a.seed()?;
    let seed = given.unwrap_or(DEFAULT_SEED);
    let how = if mode.seeded() { "every pair starts from a seed of its own, made from this one and the ids of the pair (column seed of the tables)" } else { "seed-per-pair is off" };
    s.note(&format!("seed: {seed}{}; {how}", if given.is_none() { " (the default: --seed is not given)" } else { "" }));
    Ok(seed)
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

const HARMONISE_CALL: &str = "harmonise_data(exposure_dat, outcome_dat, action)";

fn harmonise_call(e: &Frame, o: &Frame, action: &Value, fixes: Fixes) -> Called {
    // harmonise-column-names, harmonise-text-alleles
    Called::corrected(mr_tsmr::harmonise::harmonise_data_fixes(e, o, action, fixes))
}

pub fn harmonise(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &[&["exposure", "outcome", "out", "action", "threads"][..], &MODE_VALUES[..]].concat(), &[&["plain"][..], &MODE_FLAGS[..]].concat())?;
    let (e, o, out) = (a.need("exposure")?, a.need("outcome")?, a.need("out")?);
    let action = parse_action(a.get("action").unwrap_or("2"))?;
    let (threads, plain) = (a.threads()?, a.plain());
    let mode = Mode::of(&a, s, "harmonise")?;
    let (eraw, oraw) = (Raw::read(e)?, Raw::read(o)?);
    let (e, o) = (eraw.typed(&DOUBLES), oraw.typed(&DOUBLES));
    prepare(out, &["harmonised.tsv"])?;
    let path = format!("{out}.harmonised.tsv");
    if !mode.isolated() {
        let c = harmonise_call(&e, &o, &action, mode.fixes);
        say_beside(s, &c);
        emit(s, HARMONISE_CALL, c.outcome, &path)?;
        return s.write_log(out);
    }
    // pair-isolation: every pair of an exposure and an outcome that share a variant is
    // harmonise_data() on the rows of that exposure and of that outcome alone.
    let units = match harmonise_units(&eraw, &oraw, &e, &o, &action) {
        Ok(u) => u,
        // what stops the call before it looks at a pair: said as the exact mode says it
        Err(HarmoniseStop::Original(m)) => { s.note(&format!("call: {HARMONISE_CALL}")); s.stop(&m); s.say(&format!("{HARMONISE_CALL} stopped: {path} is not written")); return s.write_log(out); }
    };
    s.note(&format!("call: {HARMONISE_CALL} for each of {} pairs of an exposure and an outcome", units.len()));
    let (workers, _) = share(threads, plain, units.len());
    let results: Vec<Called> = each(units.len(), workers, &|u| {
        let unit = &units[u];
        let (eu, ou) = match (&unit.exposure_rows, &unit.outcome_rows) {
            (Some(er), Some(or)) => (unit_table(&eraw, &e, er), unit_table(&oraw, &o, or)),
            _ => (e.clone(), o.clone()),
        };
        harmonise_call(&eu, &ou, &unit.action, mode.fixes)
    });
    let mut stack = Stack::default();
    let mut messages = Messages::new("harmonise", &["id.exposure", "id.outcome"], "pairs");
    for (unit, c) in units.iter().zip(&results) {
        if let Some(n) = &c.note { s.say(n); }
        let mut lines = Vec::new();
        lines_of("harmonise_data", c, &mut lines);
        messages.unit(&[id_field(&unit.ids.0), id_field(&unit.ids.1)], &lines);
        match &c.outcome.value {
            Ok(Value::Frame(f)) => { let (names, rows) = frame_rows(f); stack.add(&names, rows, None); }
            Ok(_) => return Err(format!("{HARMONISE_CALL} returned a value that is not a table")),
            Err(_) => {}
        }
    }
    stack.write(s, &path, false)?;
    messages.finish(s, out)?;
    s.write_log(out)
}

struct HarmoniseUnit {
    /// The two ids as the files have them.
    ids: (String, String),
    /// None: the two tables as they are (when they cannot be taken apart by id).
    exposure_rows: Option<Vec<usize>>,
    outcome_rows: Option<Vec<usize>>,
    action: Value,
}
enum HarmoniseStop { Original(String) }

/// The pairs of the default mode of `harmonise`: every exposure (in the order of its first
/// row in the exposure table) with every outcome (in the order of its first row in the
/// outcome table) that has a variant of it. Ids and variant names are compared as the text
/// the files have, so that the pairs do not depend on how the tables are split. An action
/// per outcome goes to the outcomes in the order the original gives them: that of their
/// first rows in the two tables merged by variant.
fn harmonise_units(eraw: &Raw, oraw: &Raw, e: &Frame, o: &Frame, action: &Value) -> Result<Vec<HarmoniseUnit>, HarmoniseStop> {
    let whole = |action: &Value| vec![HarmoniseUnit { ids: ("NA".into(), "NA".into()), exposure_rows: None, outcome_rows: None, action: action.clone() }];
    // a table that lacks a column the pairs are made from is one unit: the original says what is missing
    let (Some(esnp), Some(osnp), Some(eid), Some(oid)) = (eraw.col("SNP"), oraw.col("SNP"), eraw.col("id.exposure"), oraw.col("id.outcome")) else { return Ok(whole(action)); };
    let (ne, no) = (eraw.nrow(), oraw.nrow());
    // the exposures and the outcomes in the order of their first rows
    let by_id = |col: &Vec<crate::tables::Cell>, n: usize| -> (Vec<(String, Vec<usize>)>, Vec<usize>) {
        let mut ids: Vec<(String, Vec<usize>)> = Vec::new();
        let mut place: HashMap<&str, usize> = HashMap::new();
        let mut of_row = Vec::with_capacity(n);
        for i in 0..n {
            let k = col[i].text.as_str();
            let p = *place.entry(k).or_insert_with(|| { ids.push((k.to_string(), Vec::new())); ids.len() - 1 });
            ids[p].1.push(i);
            of_row.push(p);
        }
        (ids, of_row)
    };
    let (exposures, e_of_row) = by_id(eid, ne);
    let (outcomes, o_of_row) = by_id(oid, no);
    // one action for all, or one per outcome as the original deals them out
    let action_of: Vec<Value> = if action.len() == 1 { vec![action.clone(); outcomes.len()] } else {
        let (Some(osnp), Some(esnp), Some(oid)) = (o.get("SNP"), e.get("SNP"), o.get("id.outcome")) else { return Ok(whole(action)); };
        let mut small_o = Frame::new();
        small_o.push("SNP", osnp.clone());
        small_o.push("id.outcome", oid.clone());
        let mut small_e = Frame::new();
        small_e.push("SNP", esnp.clone());
        let merged = frame_ops::merge(&small_o, &small_e, "SNP", &mut Vec::new()).map_err(HarmoniseStop::Original)?;
        let mut order: Vec<Option<String>> = Vec::new();
        if let Some(v) = merged.get("id.outcome") { for i in 0..v.len() { let k = key_at(v, i); if !order.contains(&k) { order.push(k); } } }
        if action.len() != order.len() {
            return Err(HarmoniseStop::Original("Action argument must be of length 1 (where the same action will be used for all outcomes), or number of unique id.outcome values (where each outcome will use a different action value)".to_string()));
        }
        // an outcome is found in that order by its first row, as R compares the ids; one
        // without a variant of any exposure is in no pair and gets the first action
        outcomes.iter().map(|(_, rows)| frame_ops::take(action, &[order.iter().position(|k| *k == key_at(oid, rows[0])).unwrap_or(0)])).collect()
    };
    // which outcomes have a variant of which exposure
    let mut exposures_of: HashMap<&str, Vec<usize>> = HashMap::new();
    for i in 0..ne { let v = exposures_of.entry(esnp[i].text.as_str()).or_default(); if !v.contains(&e_of_row[i]) { v.push(e_of_row[i]); } }
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut seen: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    for j in 0..no {
        if let Some(es) = exposures_of.get(osnp[j].text.as_str()) { for &x in es { if seen.insert((x, o_of_row[j])) { pairs.push((x, o_of_row[j])); } } }
    }
    pairs.sort();
    if pairs.is_empty() { return Ok(whole(action)); }
    Ok(pairs.into_iter().map(|(x, y)| HarmoniseUnit {
        ids: (exposures[x].0.clone(), outcomes[y].0.clone()),
        exposure_rows: Some(exposures[x].1.clone()), outcome_rows: Some(outcomes[y].1.clone()), action: action_of[y].clone(),
    }).collect())
}

// ---- mr ----

/// The methods that draw nothing from the random stream (docs/ORIGINALS.md). Any other
/// method asks for `--seed`.
const NO_DRAWS: [&str; 14] = ["mr_wald_ratio", "mr_two_sample_ml", "mr_egger_regression", "mr_ivw", "mr_ivw_mre", "mr_ivw_fe", "mr_sign",
    "mr_uwr", "mr_grip", "mr_meta_fixed_simple", "mr_meta_fixed", "mr_meta_random", "mr_ivw_radial", "mr_raps"];

fn refs(v: &[String]) -> Vec<&str> { v.iter().map(|s| s.as_str()).collect() }
fn owned(v: Vec<&str>) -> Vec<String> { v.into_iter().map(|s| s.to_string()).collect() }

/// The analyses of `mr_fast mr`, in the order in which they are run.
#[derive(Clone, Copy, PartialEq)]
enum Analysis { Mr, Heterogeneity, Pleiotropy, SingleSnp, LeaveOneOut, Directionality, SteigerFiltering }
struct AnalysisInfo {
    which: Analysis,
    option: &'static str,
    /// The name in `PREFIX.messages.tsv`, and the file `PREFIX.<name>.tsv`.
    name: &'static str,
    call: &'static str,
}
const ANALYSES: [AnalysisInfo; 7] = [
    AnalysisInfo { which: Analysis::Mr, option: "mr", name: "mr", call: "mr(dat, parameters, method_list)" },
    AnalysisInfo { which: Analysis::Heterogeneity, option: "heterogeneity", name: "heterogeneity", call: "mr_heterogeneity(dat, parameters, method_list)" },
    AnalysisInfo { which: Analysis::Pleiotropy, option: "pleiotropy", name: "pleiotropy", call: "mr_pleiotropy_test(dat)" },
    AnalysisInfo { which: Analysis::SingleSnp, option: "singlesnp", name: "singlesnp", call: "mr_singlesnp(dat, parameters, single_method, all_method)" },
    AnalysisInfo { which: Analysis::LeaveOneOut, option: "leaveoneout", name: "leaveoneout", call: "mr_leaveoneout(dat, parameters, method)" },
    AnalysisInfo { which: Analysis::Directionality, option: "directionality", name: "directionality", call: "directionality_test(dat)" },
    AnalysisInfo { which: Analysis::SteigerFiltering, option: "steiger-filtering", name: "steiger_filtering", call: "steiger_filtering(dat)" },
];

/// The arguments of the R calls.
struct MrArgs {
    par: Parameters,
    method_list: Vec<String>,
    het_list: Vec<String>,
    single: String,
    all_method: Vec<String>,
    loo: String,
}

/// One R call on one table: the one place where each function of the library is called for
/// `mr_fast mr`, in both modes.
fn mr_call(which: Analysis, dat: &Frame, p: &MrArgs, rng: &mut Rng, speed: &Speed, fixes: Fixes) -> Called {
    match which {
        // no change of the list reaches mr(), mr_heterogeneity(), mr_singlesnp() and
        // mr_leaveoneout() today; they take the set all the same
        Analysis::Mr => Called::corrected(mr_tsmr::mr::mr_fixes(dat, &p.par, &refs(&p.method_list), rng, speed, fixes)),
        Analysis::Heterogeneity => Called::corrected(mr_tsmr::sensitivity::mr_heterogeneity_fixes(dat, &p.par, &refs(&p.het_list), rng, speed, fixes)),
        // mr_pleiotropy_test() and steiger_filtering(): no change reaches them
        Analysis::Pleiotropy => Called::of(mr_tsmr::sensitivity::mr_pleiotropy_test(dat)),
        Analysis::SingleSnp => Called::corrected(mr_tsmr::sensitivity::mr_singlesnp_fixes(dat, &p.par, &p.single, &refs(&p.all_method), rng, speed, fixes)),
        Analysis::LeaveOneOut => Called::corrected(mr_tsmr::sensitivity::mr_leaveoneout_fixes(dat, &p.par, &p.loo, rng, speed, fixes)),
        // steiger-outcome-r, steiger-p-zero, steiger-alignment
        Analysis::Directionality => Called::corrected(mr_tsmr::steiger::directionality_test_fixes(dat, fixes)),
        Analysis::SteigerFiltering => Called::of(mr_tsmr::steiger::steiger_filtering(dat)),
    }
}

pub fn mr(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &[&["dat", "out", "seed", "method-list", "nboot", "phi", "penk", "alpha", "heterogeneity-method-list", "single-method", "all-method", "leaveoneout-method", "threads"][..], &MODE_VALUES[..]].concat(),
        &[&["mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger-filtering", "plain"][..], &MODE_FLAGS[..]].concat())?;
    let (dat, out) = (a.need("dat")?, a.need("out")?);
    let run = |k: &str| a.flag(k, k == "mr");
    let asked: Vec<&AnalysisInfo> = ANALYSES.iter().filter(|x| run(x.option)).collect();
    if asked.is_empty() { return Err("--mr false and no analysis asked for: nothing to run".into()); }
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
    let p = MrArgs {
        par, method_list,
        het_list: a.list("heterogeneity-method-list").unwrap_or_else(|| owned(default_heterogeneity_methods())),
        single: a.get("single-method").unwrap_or("mr_wald_ratio").to_string(),
        all_method: a.list("all-method").unwrap_or_else(|| owned(vec!["mr_ivw", "mr_egger_regression"])),
        loo: a.get("leaveoneout-method").unwrap_or("mr_ivw").to_string(),
    };
    let (threads, plain) = (a.threads()?, a.plain());
    let mode = Mode::of(&a, s, "mr")?;
    let seed = if mode.exact {
        let seed = a.seed()?;
        if seed.is_none() {
            let mut used: Vec<&str> = Vec::new();
            if run("mr") { used.extend(refs(&p.method_list)); }
            if run("heterogeneity") { used.extend(refs(&p.het_list)); }
            if run("singlesnp") { used.push(&p.single); used.extend(refs(&p.all_method)); }
            if run("leaveoneout") { used.push(&p.loo); }
            // a name that is no method stops the original before it draws
            if let Some(m) = used.iter().find(|m| !NO_DRAWS.contains(m) && mr_tsmr::mr::method_fn(m).is_ok()) {
                return Err(format!("--seed is required with --exact: {m} draws random numbers"));
            }
        }
        // without a seed no call draws
        seed.unwrap_or(0)
    } else { default_seed(&a, s, &mode)? };
    let raw = Raw::read(dat)?;
    let dat = raw.typed(&DOUBLES);
    let suffixes: Vec<String> = ANALYSES.iter().map(|x| format!("{}.tsv", x.name)).collect();
    prepare(out, &refs(&suffixes))?;
    let path = |x: &AnalysisInfo| format!("{out}.{}.tsv", x.name);
    if !mode.seeded() && !mode.isolated() {
        // The R calls on the whole table, one after the other on R's one random stream:
        // set.seed(S); mr(dat); mr_heterogeneity(dat); ...
        // how the calls are organised changes no result, no message and no file
        let speed = Speed::new(plain, threads);
        let mut rng = Rng::set_seed(seed);
        for x in &asked {
            let c = mr_call(x.which, &dat, &p, &mut rng, &speed, mode.fixes);
            say_beside(s, &c);
            emit(s, x.call, c.outcome, &path(x))?;
        }
        return s.write_log(out);
    }
    // The pairs one by one: a pair is the R calls on a table that holds its rows alone.
    let units = groups(&raw, &["id.exposure", "id.outcome"]).map_err(|e| format!("--dat: {e}"))?;
    let seed_of = |u: usize| pair_seed(seed, &units[u].0[0], &units[u].0[1]);
    let table_of = |u: usize| unit_table(&raw, &dat, &units[u].1);
    if mode.isolated() { for x in &asked { s.note(&format!("call: {} for each of {} pairs", x.call, units.len())); } }
    let results: Vec<Vec<Called>> = if mode.seeded() {
        // seed-per-pair: every analysis of a pair is set.seed(s); f(dat of the pair). The
        // pairs do not share a stream, so they run side by side.
        let (workers, inner) = share(threads, plain, units.len());
        let speed = Speed::new(plain, inner);
        each(units.len(), workers, &|u| {
            let table = table_of(u);
            asked.iter().map(|x| mr_call(x.which, &table, &p, &mut Rng::set_seed(seed_of(u)), &speed, mode.fixes)).collect()
        })
    } else {
        // one stream as in the exact mode: through the pairs in their order within a call,
        // and from call to call. A pair that stops leaves the stream where it stopped.
        let speed = Speed::new(plain, threads);
        let tables: Vec<Frame> = (0..units.len()).map(table_of).collect();
        let mut rng = Rng::set_seed(seed);
        let mut by_unit: Vec<Vec<Called>> = (0..units.len()).map(|_| Vec::new()).collect();
        for x in &asked { for u in 0..units.len() { by_unit[u].push(mr_call(x.which, &tables[u], &p, &mut rng, &speed, mode.fixes)); } }
        by_unit
    };
    let seeds: Vec<Option<i32>> = (0..units.len()).map(|u| if mode.seeded() { Some(seed_of(u)) } else { None }).collect();
    let rows_of = |c: &Called, call: &str| -> Result<Option<(Vec<String>, Vec<Vec<String>>)>, String> {
        match &c.outcome.value {
            Ok(Value::Frame(f)) => Ok(Some(frame_rows(f))),
            Ok(Value::Null) | Err(_) => Ok(None),
            Ok(_) => Err(format!("{call} returned a value that is not a table")),
        }
    };
    if mode.isolated() {
        // pair-isolation: a pair that stops in an analysis has no rows there and a line in
        // PREFIX.messages.tsv; so have the warnings of each pair.
        let mut stacks: Vec<Stack> = asked.iter().map(|_| Stack::default()).collect();
        let mut messages = Messages::new("mr", &["id.exposure", "id.outcome"], "pairs");
        for (u, calls) in results.iter().enumerate() {
            let mut lines = Vec::new();
            for (k, c) in calls.iter().enumerate() {
                if let Some(n) = &c.note { s.say(n); }
                lines_of(asked[k].name, c, &mut lines);
                if let Some((names, rows)) = rows_of(c, asked[k].call)? { stacks[k].add(&names, rows, seeds[u]); }
            }
            messages.unit(&[id_field(&units[u].0[0]), id_field(&units[u].0[1])], &lines);
        }
        for (k, x) in asked.iter().enumerate() { stacks[k].write(s, &path(x), mode.seeded())?; }
        messages.finish(s, out)?;
    } else {
        // seed-per-pair without pair-isolation: an analysis in which a pair stops stops there,
        // as the R call on the whole table does, and writes no file.
        for (k, x) in asked.iter().enumerate() {
            let mut stack = Stack::default();
            let (mut stopped, mut tables) = (false, 0);
            s.note(&format!("call: {}", x.call));
            for (u, calls) in results.iter().enumerate() {
                let c = &calls[k];
                say_beside(s, c);
                for w in &c.outcome.warnings { s.warn(w); }
                if let Err(m) = &c.outcome.value { s.stop(m); stopped = true; break; }
                if let Some((names, rows)) = rows_of(c, x.call)? { stack.add(&names, rows, seeds[u]); tables += 1; }
            }
            if stopped { s.say(&format!("{} stopped: {} is not written", x.call, path(x))); }
            else if tables == 0 { s.say(&format!("{} returned NULL: {} is not written", x.call, path(x))); }
            else { stack.write(s, &path(x), true)?; }
        }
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

const MAIN_COLUMNS: [&str; 6] = ["Exposure", "MR Analysis", "Causal Estimate", "Sd", "T-stat", "P-value"];
const GLOBAL_COLUMNS: [&str; 6] = ["Global Test RSSobs", "Global Test Pvalue", "Distortion Test Outliers Indices", "Distortion Test Distortion Coefficient", "Distortion Test Pvalue", "message"];

struct PressoTables {
    main: Rows,
    global: Rows,
    outliers: Rows,
    /// How many columns in front name the pair.
    ids: usize,
    /// The messages of the pairs on which the original stopped.
    stopped: Vec<String>,
}
impl PressoTables {
    /// `ids`: the names of the columns of `dat` that say which pair a row belongs to.
    fn new(ids: &[String], with_snp: bool) -> PressoTables {
        let with = |more: &[&str]| ids.iter().cloned().chain(more.iter().map(|s| s.to_string())).collect::<Vec<_>>();
        let out: Vec<&str> = if with_snp { vec!["row", "SNP", "RSSobs", "Pvalue"] } else { vec!["row", "RSSobs", "Pvalue"] };
        PressoTables { main: Rows::new(with(&MAIN_COLUMNS)), global: Rows::new(with(&GLOBAL_COLUMNS)), outliers: Rows::new(with(&out)), ids: ids.len(), stopped: Vec::new() }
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
        self.stopped.push(message.to_string());
    }
    fn write(&self, s: &mut Session, out: &str) -> Result<(), String> {
        self.main.write(s, &format!("{out}.presso.tsv"))?;
        self.global.write(s, &format!("{out}.presso_global.tsv"))?;
        self.outliers.write(s, &format!("{out}.presso_outliers.tsv"))
    }
}

/// The options of `mr_fast presso` that are arguments of the R calls.
struct PressoArgs {
    nb: f64,
    thr: f64,
    wrapper: bool,
    outlier: bool,
    distortion: bool,
    all_rows: bool,
}

/// The random stream of `run_mr_presso` when it runs through several tables one after the
/// other (pair-isolation without seed-per-pair): R's generator on the plain path, the same
/// stream in the form of the fast path otherwise.
enum SharedStream { Plain(Rng), Fast(mr_presso::Stream) }

const WRAPPER_CALL: &str = "run_mr_presso(dat, NbDistribution, SignifThreshold)";

/// What the exact mode does with one table: `mr_presso(..., seed = seed)` on every pair of it
/// (or `set.seed(seed); run_mr_presso(dat)`), the messages to `s`, the results as tables.
/// None when `run_mr_presso` stopped.
fn presso_table(dat: &Frame, p: &PressoArgs, seed: i32, threads: usize, plain: bool, fixes: Fixes, s: &mut Session, shared: Option<&mut SharedStream>) -> Result<(Option<PressoTables>, Vec<String>), String> {
    // the lines `mr_fast: <name>: ...` of the changes, in the order of the pairs
    let mut changed: Vec<String> = Vec::new();
    let n = dat.nrow();
    let (Some(id_e), Some(id_o)) = (dat.get("id.exposure"), dat.get("id.outcome")) else { return Err("--dat: the columns id.exposure and id.outcome are needed".into()); };
    let keep: Vec<bool> = match dat.get("mr_keep") {
        _ if p.all_rows => vec![true; n],
        Some(Value::Lgl(v, _)) => v.iter().map(|k| *k == Some(true)).collect(),
        Some(_) if !p.wrapper => return Err("--dat: the column mr_keep is not TRUE/FALSE".into()),
        None if !p.wrapper => return Err("--dat: the column mr_keep is needed (with --all-rows every row is used)".into()),
        _ => vec![true; n], // run_mr_presso stops by itself
    };
    let id_names: Vec<String> = ["id.exposure", "id.outcome", "exposure", "outcome"].iter().filter(|c| dat.get(c).is_some()).map(|c| c.to_string()).collect();
    let ids_of = |row: usize| -> Vec<String> { id_names.iter().map(|c| cell(dat.get(c).unwrap(), row)).collect() };
    let snp_col = dat.get("SNP");
    let snp_of = |row: &str| -> String { row.parse::<usize>().ok().filter(|&r| r >= 1 && r <= n).and_then(|r| snp_col.map(|c| cell(c, r - 1))).unwrap_or_else(|| "NA".into()) };
    let snp: Option<&dyn Fn(&str) -> String> = if snp_col.is_some() { Some(&snp_of) } else { None };
    let mut tables = PressoTables::new(&id_names, snp_col.is_some());
    // the pairs in the order in which they first appear, and the rows of each
    let mut pairs: Vec<((Option<String>, Option<String>), Vec<usize>)> = Vec::new();
    let mut place: HashMap<(Option<String>, Option<String>), usize> = HashMap::new();
    for i in 0..n {
        if p.wrapper && !keep[i] { continue; } // run_mr_presso looks for the pairs among the kept rows
        let k = (key_at(id_e, i), key_at(id_o, i));
        let at = *place.entry(k.clone()).or_insert_with(|| { pairs.push((k, Vec::new())); pairs.len() - 1 });
        pairs[at].1.push(i);
    }
    let (nb, thr) = (p.nb, p.thr);
    if p.wrapper {
        // presso-sample-one, presso-corrected-estimate
        let (o, notes) = match shared {
            // one stream through the tables of several calls
            Some(SharedStream::Plain(rng)) => mr_presso::run_mr_presso_fixes(dat, nb, thr, rng, fixes),
            Some(SharedStream::Fast(stream)) => mr_presso::run_mr_presso_fast_fixes(dat, nb, thr, stream, threads, fixes),
            None if plain => mr_presso::run_mr_presso_fixes(dat, nb, thr, &mut Rng::set_seed(seed), fixes),
            None => mr_presso::run_mr_presso_fast_fixes(dat, nb, thr, &mut mr_presso::Stream::set_seed(seed), threads, fixes),
        };
        for n in &notes { s.say(changed_text(n)); }
        return match s.take(WRAPPER_CALL, o) {
            Some(Value::List(results)) => {
                for ((_, v), (_, rows)) in results.iter().zip(&pairs) { tables.add(&ids_of(rows[0]), v, snp); }
                Ok((Some(tables), notes))
            }
            Some(_) => Err("run_mr_presso returned a value that is not a list".into()),
            None => Ok((None, notes)),
        };
    }
    let (outlier, distortion) = (p.outlier, p.distortion);
    // mr_presso on the rows of one pair. Every pair starts from set.seed(seed) (mr_presso sets
    // the seed itself), so a pair does not depend on the others.
    let one = |rows: &[usize], inner: usize| -> (Outcome, Vec<String>) {
        let used: Vec<usize> = rows.iter().copied().filter(|&i| keep[i]).collect();
        let mut x = Frame::new();
        for name in ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"] {
            if let Some(v) = dat.get(name) { x.push(name, mr_tsmr::frame_ops::take(v, &used)); }
        }
        // subset() keeps the row names of dat: the numbers of its rows
        x.rownames = Some(used.iter().map(|&i| (i + 1).to_string()).collect());
        // presso-sample-one, presso-corrected-estimate
        if plain { mr_presso::mr_presso_fixes(&x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], outlier, distortion, thr, nb, Some(seed), &mut Rng::set_seed(seed), fixes) }
        else { mr_presso::mr_presso_fast_fixes(&x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], outlier, distortion, thr, nb, Some(seed), &mut mr_presso::Stream::set_seed(seed), inner, fixes) }
    };
    // what a pair leaves: its line, its warnings, its rows or its message, in the order of the pairs
    let mut done = |s: &mut Session, rows: &[usize], (o, notes): (Outcome, Vec<String>)| {
        let ids = ids_of(rows[0]);
        // which pair the warnings that follow belong to, and which pairs stopped
        if o.warnings.is_empty() && o.value.is_ok() && notes.is_empty() { s.note(&format!("mr_fast: pair {}", ids.join("\t"))); } else { s.say(&format!("pair {}", ids.join("\t"))); }
        for n in &notes { s.say(changed_text(n)); }
        changed.extend(notes);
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
        let (send, receive) = std::sync::mpsc::channel::<(usize, (Outcome, Vec<String>))>();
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
            let mut waiting: std::collections::BTreeMap<usize, (Outcome, Vec<String>)> = std::collections::BTreeMap::new();
            let mut written = 0;
            for (i, o) in receive {
                waiting.insert(i, o);
                while let Some(o) = waiting.remove(&written) { done(s, &pairs[written].1, o); written += 1; }
            }
        });
    }
    Ok((Some(tables), changed))
}

pub fn presso(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &[&["dat", "out", "seed", "NbDistribution", "SignifThreshold", "threads"][..], &MODE_VALUES[..]].concat(),
        &[&["OUTLIERtest", "DISTORTIONtest", "all-rows", "run-mr-presso", "plain"][..], &MODE_FLAGS[..]].concat())?;
    let (threads, plain) = (a.threads()?, a.plain());
    let (dat, out) = (a.need("dat")?, a.need("out")?);
    let mode = Mode::of(&a, s, "presso")?;
    let seed = if mode.exact {
        match a.seed()? { Some(seed) => seed, None => return Err("--seed is required with --exact: mr_presso draws random numbers".into()) }
    } else { default_seed(&a, s, &mode)? };
    let wrapper = a.flag("run-mr-presso", false);
    if wrapper { for k in ["OUTLIERtest", "DISTORTIONtest", "all-rows"] { if a.has(k) { return Err(format!("--{k} cannot be given with --run-mr-presso (run_mr_presso has no such argument)")); } } }
    let p = PressoArgs { nb: a.f64("NbDistribution", 1000.0)?, thr: a.f64("SignifThreshold", 0.05)?, wrapper,
        outlier: a.flag("OUTLIERtest", false), distortion: a.flag("DISTORTIONtest", false), all_rows: a.flag("all-rows", false) };
    let raw = Raw::read(dat)?;
    let dat = raw.typed(&DOUBLES);
    presso_checks(&dat, &p)?;
    prepare(out, &["presso.tsv", "presso_global.tsv", "presso_outliers.tsv"])?;
    if !mode.seeded() && !mode.isolated() {
        // the table as a whole, as the exact mode takes it
        match presso_table(&dat, &p, seed, threads, plain, mode.fixes, s, None)?.0 {
            Some(tables) => tables.write(s, out)?,
            None => s.say(&format!("{WRAPPER_CALL} stopped: nothing is written")),
        }
        return s.write_log(out);
    }
    // The pairs one by one: a pair is what the exact mode gives for a table of its rows alone,
    // with the seed of the pair.
    let units = groups(&raw, &["id.exposure", "id.outcome"]).map_err(|e| format!("--dat: {e}"))?;
    let seed_of = |u: usize| if mode.seeded() { pair_seed(seed, &units[u].0[0], &units[u].0[1]) } else { seed };
    let table_of = |u: usize| unit_table(&raw, &dat, &units[u].1);
    let analysis = if wrapper { "run_mr_presso" } else { "mr_presso" };
    s.note(&format!("call: {analysis} for each of {} pairs", units.len()));
    // the rows of a pair are numbered within the table: `row` of the outlier table is put
    // back to the number of the row in --dat
    let renumber = |tables: &mut PressoTables, u: usize| {
        let at = tables.ids;
        for r in tables.outliers.rows.iter_mut() {
            if let Some(k) = r[at].parse::<usize>().ok().filter(|&k| k >= 1 && k <= units[u].1.len()) { r[at] = (units[u].1[k - 1] + 1).to_string(); }
        }
    };
    let (mut main, mut global, mut outliers) = (Stack::default(), Stack::default(), Stack::default());
    let seeds = |u: usize| if mode.seeded() { Some(seed_of(u)) } else { None };
    if mode.isolated() {
        let (workers, inner) = share(threads, plain, units.len());
        let results: Vec<Result<((Option<PressoTables>, Vec<String>), Vec<Message>), String>> = if wrapper && !mode.seeded() {
            // run_mr_presso without seed-per-pair: one stream through the pairs in their
            // order, as in the exact mode; a pair that stops leaves it where it stopped
            let mut shared = if plain { SharedStream::Plain(Rng::set_seed(seed)) } else { SharedStream::Fast(mr_presso::Stream::set_seed(seed)) };
            (0..units.len()).map(|u| {
                let mut quiet = Session::new(true, &[]);
                let tables = presso_table(&table_of(u), &p, seed, threads, plain, mode.fixes, &mut quiet, Some(&mut shared))?;
                Ok((tables, quiet.messages))
            }).collect()
        } else {
            each(units.len(), workers, &|u| {
                let mut quiet = Session::new(true, &[]);
                let tables = presso_table(&table_of(u), &p, seed_of(u), inner, plain, mode.fixes, &mut quiet, None)?;
                Ok((tables, quiet.messages))
            })
        };
        let mut messages = Messages::new("presso", &["id.exposure", "id.outcome"], "pairs");
        for (u, r) in results.into_iter().enumerate() {
            let ((tables, changed), said) = r?;
            let mut lines: Vec<Line> = changed.iter().map(|t| Line { analysis, kind: CHANGED, text: changed_text(t).to_string() }).collect();
            for m in &said { if let Message::Warning(w) = m { lines.push(Line { analysis, kind: WARNING, text: w.clone() }); } }
            for m in &said { if let Message::Error(e) = m { lines.push(Line { analysis, kind: ERROR, text: e.clone() }); } }
            if let Some(mut tables) = tables {
                for m in &tables.stopped { lines.push(Line { analysis, kind: ERROR, text: m.clone() }); }
                renumber(&mut tables, u);
                // a pair that stopped has no row; the column `message` is not written
                let message = tables.global.names.len() - 1;
                let rows: Vec<Vec<String>> = tables.global.rows.into_iter().filter(|r| r[message] == "NA").map(|mut r| { r.truncate(message); r }).collect();
                global.add(&tables.global.names[..message], rows, seeds(u));
                main.add(&tables.main.names, tables.main.rows, seeds(u));
                outliers.add(&tables.outliers.names, tables.outliers.rows, seeds(u));
            }
            messages.unit(&[id_field(&units[u].0[0]), id_field(&units[u].0[1])], &lines);
        }
        main.write(s, &format!("{out}.presso.tsv"), mode.seeded())?;
        global.write(s, &format!("{out}.presso_global.tsv"), mode.seeded())?;
        outliers.write(s, &format!("{out}.presso_outliers.tsv"), mode.seeded())?;
        messages.finish(s, out)?;
    } else {
        // seed-per-pair without pair-isolation: the layout and the messages of the exact mode
        // (a pair that stops has its message in the column `message`; run_mr_presso stops
        // the run at the first pair that stops)
        let mut stopped = false;
        for u in 0..units.len() {
            match presso_table(&table_of(u), &p, seed_of(u), threads, plain, mode.fixes, s, None)?.0 {
                Some(mut tables) => {
                    renumber(&mut tables, u);
                    main.add(&tables.main.names, tables.main.rows, seeds(u));
                    global.add(&tables.global.names, tables.global.rows, seeds(u));
                    outliers.add(&tables.outliers.names, tables.outliers.rows, seeds(u));
                }
                None => { stopped = true; break; }
            }
        }
        if stopped { s.say(&format!("{WRAPPER_CALL} stopped: nothing is written")); } else {
            main.write(s, &format!("{out}.presso.tsv"), true)?;
            global.write(s, &format!("{out}.presso_global.tsv"), true)?;
            outliers.write(s, &format!("{out}.presso_outliers.tsv"), true)?;
        }
    }
    s.write_log(out)
}

/// What `mr_fast presso` asks of its table before anything is run.
fn presso_checks(dat: &Frame, p: &PressoArgs) -> Result<(), String> {
    if dat.get("id.exposure").is_none() || dat.get("id.outcome").is_none() { return Err("--dat: the columns id.exposure and id.outcome are needed".into()); }
    match dat.get("mr_keep") {
        _ if p.all_rows || p.wrapper => Ok(()),
        Some(Value::Lgl(..)) => Ok(()),
        Some(_) => Err("--dat: the column mr_keep is not TRUE/FALSE".into()),
        None => Err("--dat: the column mr_keep is needed (with --all-rows every row is used)".into()),
    }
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
    let a = Args::parse(argv, &[&["exposures", "outcome", "out", "function", "pval-threshold", "harmonise-strictness"][..], &MODE_VALUES[..]].concat(), &[&["intercept", "instrument-specific", "harmonise"][..], &MODE_FLAGS[..]].concat())?;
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
    // the multivariable functions take one outcome and all its exposures at once: there are no
    // units to keep apart, and no random numbers
    let mode = Mode::of(&a, s, "mv")?;
    let fixes = mode.fixes;
    const FILES: [&str; 7] = ["mv.tsv", "mv_marginal_outcome.tsv", "mv_plots.tsv", "mvdat_exposures.tsv", "mvdat_outcome.tsv", "mvdat_expname.tsv", "mvdat_outname.tsv"];
    let mvdat = if harmonise {
        let strictness = match a.get("harmonise-strictness").unwrap_or("2").parse::<i32>() { Ok(v) => v, Err(_) => return Err("--harmonise-strictness: not a whole number".into()) };
        let (e, o) = (read_frame(exposures)?, read_frame(outcome)?);
        prepare(out, &FILES)?;
        // no change reaches mv_harmonise_data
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
    // mv-aliased, mv-residual-alignment, mv-plot-missing-effect: what they changed is said
    // on stderr and in the log, before the messages of the original
    let (call, c) = match function {
        "mv_multiple" => ("mv_multiple(mvdat, intercept, instrument_specific, pval_threshold)", mr_mv::mv_multiple_fixes(&mvdat, intercept, specific, threshold, fixes)),
        "mv_residual" => ("mv_residual(mvdat, intercept, instrument_specific, pval_threshold)", mr_mv::mv_residual_fixes(&mvdat, intercept, specific, threshold, fixes)),
        "mv_ivw" => ("mv_ivw(mvdat, pval_threshold)", mr_mv::mv_ivw_fixes(&mvdat, threshold, fixes)),
        _ => ("mv_basic(mvdat, pval_threshold)", mr_mv::mv_basic_fixes(&mvdat, threshold, fixes)),
    };
    for line in &c.changes { s.say(changed_text(line)); }
    let o = c.outcome;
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
    let a = Args::parse(argv, &[&["bfile", "in", "out", "function", "clump-kb", "clump-r2", "clump-p", "beta-col", "se-col", "threads"][..], &MODE_VALUES[..]].concat(), &[&["plink-files", "plain"][..], &MODE_FLAGS[..]].concat())?;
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
    let mode = Mode::of(&a, s, "clump")?;
    // the table and the panel are read side by side; what is said of them keeps its order
    let (raw, panel) = if run.plain || run.threads == 1 { (Raw::read(input), None) } else {
        std::thread::scope(|scope| {
            let panel = scope.spawn(|| open_panel(bfile, run));
            (Raw::read(input), panel.join().ok())
        })
    };
    let raw = raw?;
    let dat = raw.typed(&DOUBLES);
    // --beta-col, --se-col: the columns that clump-tiny-p reads as effect and standard error.
    // The library looks for columns named beta and se; columns of other names are shown to
    // it under these names, and the table that comes back has the names of the input again.
    let mut renames: Vec<(String, String)> = Vec::new();
    for (option, name) in [("beta-col", "beta"), ("se-col", "se")] {
        let Some(given) = a.get(option).filter(|g| *g != name) else { continue };
        if !raw.names.iter().any(|n| n == given) { return Err(format!("--{option}: --in has no column {given}")); }
        if ["rsid", "pval", "p", "id"].contains(&given) { return Err(format!("--{option}: {given} is not a column of effects or standard errors")); }
        // a column that has the library's name already is put aside under a name of its own
        if raw.names.iter().any(|n| n == name) {
            let mut aside = format!("{name}.of.the.input");
            while raw.names.iter().any(|n| *n == aside) { aside.push('.'); }
            renames.push((name.to_string(), aside));
        }
        renames.push((given.to_string(), name.to_string()));
    }
    if a.get("beta-col").is_some() && a.get("beta-col") == a.get("se-col") { return Err("--beta-col and --se-col name the same column".into()); }
    let shown = |mut f: Frame| -> Frame { for (from, to) in &renames { for (n, _) in f.cols.iter_mut() { if n == from { *n = to.clone(); break; } } } f };
    let back = |mut o: Outcome| -> Outcome {
        if let Ok(Value::Frame(f)) = &mut o.value { for (from, to) in renames.iter().rev() { for (n, _) in f.cols.iter_mut() { if n == to { *n = from.clone(); break; } } } }
        o
    };
    // clump-tiny-p: the p-value of every row as the file writes it (the column pval, or p
    // when there is no pval); a field without a value is no text
    let p_text: Option<Vec<Option<String>>> = raw.col("pval").or_else(|| raw.col("p")).map(|c| c.iter().map(|x| if x.text.is_empty() || (x.text == "NA" && !x.quoted) { None } else { Some(x.text.clone()) }).collect());
    let texts_of = |rows: Option<&[usize]>| -> Option<Vec<Option<String>>> { p_text.as_ref().map(|t| match rows { Some(r) if !r.is_empty() => r.iter().map(|&i| t[i].clone()).collect(), _ => t.clone() }) };
    let panel = match panel { Some(p) => p, None => open_panel(bfile, run) }?;
    prepare(out, &["clumped.tsv", "clumped", "plink.log"])?;
    let path = format!("{out}.clumped.tsv");
    // ld_clump on one table: the one place where the library is called for it
    let ld_clump_call = |dat: Frame, rows: Option<&[usize]>, run: mr_plink::Run| -> Called {
        // clump-names, clump-single-variant, clump-tiny-p
        let (outcome, changed) = mr_plink::ld_clump_fixes_texts(&shown(dat), kb, r2, p, &panel, run, mode.fixes, texts_of(rows).as_deref());
        Called { outcome: back(outcome), note: None, changed }
    };
    const CALL: &str = "ld_clump(dat, clump_kb, clump_r2, clump_p, bfile)";
    if local {
        // one clumping of the whole table: there are no units to keep apart
        // clump-names, clump-tiny-p: what they changed is said on stderr and in the log
        let (o, plink, changed) = mr_plink::ld_clump_local_fixes_texts(&shown(dat.clone()), kb, r2, p, Ok(&panel), run, mode.fixes, texts_of(None).as_deref());
        for line in &changed { s.say(changed_text(line)); }
        emit(s, "ld_clump_local(dat, clump_kb, clump_r2, clump_p, bfile)", back(o), &path)?;
        if let Some(res) = plink.filter(|_| with_files) { plink_files(s, out, "clumped", res.clumped.as_deref(), res.status, &res.log)?; }
    } else if !mode.isolated() || dat.get("id").is_none() {
        // (without a column id the original stops, or the port refuses: said as in the exact mode)
        let c = ld_clump_call(dat.clone(), None, run);
        say_beside(s, &c);
        emit(s, CALL, c.outcome, &path)?;
    } else {
        // pair-isolation: every id is ld_clump() on a table of its rows alone
        let units = groups(&raw, &["id"]).map_err(|e| format!("--in: {e}"))?;
        s.note(&format!("call: {CALL} for each of {} ids", units.len()));
        let (workers, inner) = share(run.threads, run.plain, units.len());
        let results: Vec<Called> = each(units.len(), workers, &|u| {
            ld_clump_call(unit_table(&raw, &dat, &units[u].1), Some(&units[u].1), mr_plink::Run::new(inner, run.plain))
        });
        let mut stack = Stack::default();
        let mut messages = Messages::new("clump", &["id"], "ids");
        for (unit, c) in units.iter().zip(&results) {
            let mut lines = Vec::new();
            lines_of("ld_clump", c, &mut lines);
            messages.unit(&[id_field(&unit.0[0])], &lines);
            match &c.outcome.value {
                Ok(Value::Frame(f)) => { let (names, rows) = frame_rows(f); stack.add(&names, rows, None); }
                Ok(_) => return Err(format!("{CALL} returned a value that is not a table")),
                Err(_) => {}
            }
        }
        stack.write(s, &path, false)?;
        messages.finish(s, out)?;
    }
    s.write_log(out)
}

pub fn ld(argv: &[String], s: &mut Session) -> Result<(), String> {
    let a = Args::parse(argv, &[&["bfile", "variants", "out", "threads"][..], &MODE_VALUES[..]].concat(), &[&["with-alleles", "plink-files", "plain"][..], &MODE_FLAGS[..]].concat())?;
    let (bfile, list, out) = (a.need("bfile")?, a.need("variants")?, a.need("out")?);
    let run = mr_plink::Run::new(a.threads()?, a.plain());
    // no change concerns the LD matrix; the mode is taken and named in the log all the same
    let mode = Mode::of(&a, s, "ld")?;
    let _ = mode;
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
