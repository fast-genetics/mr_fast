// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The fast path against the plain path, which follows the originals (plink_data.c,
//! plink_ld.c, ieugwasr's R/ld_clump.R and R/ld_matrix.R): the same panel from `.bim` files
//! of every kind (ordinary ones, and those PLINK passes over lines of, warns of or stops at),
//! and the same bytes, log lines, statuses, values and warnings from clumping and from the LD
//! matrix on synthetic panels with missing calls, nonfounders, variants without variation and
//! several chromosomes, with one and with several threads. The data are made here from a
//! fixed sequence of numbers; nothing of the originals is needed.
use fast_base::{Frame, Value};
use mr_plink::{ld_clump, ld_clump_local_run, ld_clump_local_with, ld_clump_run, ld_matrix_local_run, ld_matrix_local_with, plink_clump, plink_clump_with, plink_r_square, plink_r_square_with, Panel, Run, Stop};
use std::path::PathBuf;

const FAST: [Run; 3] = [Run { threads: 1, plain: false }, Run { threads: 3, plain: false }, Run { threads: 8, plain: false }];

/// A fixed sequence of numbers (a linear congruential generator; only its spread matters).
struct Seq(u64);
impl Seq {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 { self.next() % n }
    fn chance(&mut self, percent: u64) -> bool { self.below(100) < percent }
}

fn dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A `.fam` file of `n` samples, some of them with parents, and a `.bed` file of `m` variants
/// whose genotypes follow those of the variant before them, with missing calls.
fn fam_and_bed(prefix: &str, n: usize, m: usize, seq: &mut Seq) {
    let mut fam = String::new();
    for i in 0..n {
        let child = i >= 2 && seq.chance(8);
        fam.push_str(&format!("f{i} s{i} {} {} {} -9\n", if child { "s0" } else { "0" }, if child { "s1" } else { "0" }, 1 + seq.below(2)));
    }
    std::fs::write(format!("{prefix}.fam"), fam).unwrap();
    let per = n.div_ceil(4);
    let mut bed = vec![0x6c, 0x1b, 0x01];
    let mut g: Vec<u8> = (0..n).map(|_| [0u8, 2, 3][seq.below(3) as usize]).collect();
    for _ in 0..m {
        let kind = seq.below(40);
        for x in g.iter_mut() {
            if kind == 0 { *x = 3; }                                   // no variation
            else if kind == 1 || seq.chance(12) { *x = [0u8, 2, 3, 3, 2, 1][seq.below(if kind == 2 { 6 } else { 5 }) as usize]; }
        }
        let mut bytes = vec![0u8; per];
        for (s, &x) in g.iter().enumerate() { bytes[s / 4] |= x << (2 * (s % 4)); }
        bed.extend_from_slice(&bytes);
    }
    std::fs::write(format!("{prefix}.bed"), bed).unwrap();
}

/// The lines of a `.bim` file: `m` variants on the chromosomes `chroms`, positions increasing.
fn bim_lines(m: usize, chroms: &[&str], seq: &mut Seq) -> Vec<String> {
    let mut lines = Vec::with_capacity(m);
    let mut pos = 0u64;
    for i in 0..m {
        let c = i * chroms.len() / m;
        if i > 0 && (i - 1) * chroms.len() / m != c { pos = 0; }
        pos += 1 + seq.below(400);
        lines.push(format!("{}\trs{}\t0\t{}\t{}\t{}", chroms[c], 100 + i * 7, pos, ["A", "C", "G", "T", "AT"][seq.below(5) as usize], ["A", "C", "G", "T", "<DEL>"][seq.below(5) as usize]));
    }
    lines
}

fn geno_of(p: &Panel, i: usize) -> Option<(Vec<u64>, Vec<u64>, Vec<u64>)> { p.geno(i).ok().map(|g| (g.hom1, g.het, g.hom2)) }

/// Everything a panel answers, compared.
fn same_panel(what: &str, a: &Panel, b: &Panel) {
    assert_eq!((a.len(), a.n_lines(), a.n_samples(), a.founder_ct(), a.sex_counts(), a.unsorted_bp(), a.not_ported(), a.plink_maxsnp(), a.first_duplicate()),
               (b.len(), b.n_lines(), b.n_samples(), b.founder_ct(), b.sex_counts(), b.unsorted_bp(), b.not_ported(), b.plink_maxsnp(), b.first_duplicate()), "{what}");
    assert_eq!(a.positions(), b.positions(), "{what}");
    let step = (a.len() / 3000).max(1);
    for i in 0..a.len() {
        assert_eq!((a.id(i), a.allele1(i), a.allele2(i), a.chrom(i), a.pos(i)), (b.id(i), b.allele1(i), b.allele2(i), b.chrom(i), b.pos(i)), "{what}: variant {i}");
        let (x, y) = (a.block(i), b.block(i));
        assert_eq!((x.chrom, x.start, x.end), (y.chrom, y.start, y.end), "{what}: variant {i}");
        assert_eq!((a.find(a.id(i)), a.same_name(i)), (b.find(a.id(i)), b.same_name(i)), "{what}: variant {i}");
        if i % step == 0 && a.not_ported().is_none() { assert_eq!(geno_of(a, i), geno_of(b, i), "{what}: variant {i}"); }
    }
    for absent in ["", "rs", "rs99", "nothing", "RS100", "rs100 "] { assert_eq!(a.find(absent.as_bytes()), b.find(absent.as_bytes()), "{what}: {absent}"); }
}

fn opened(prefix: &str, run: Run) -> Result<Panel, Stop> { Panel::open_with(prefix, run) }

/// The plain panel and the fast ones of a fileset: the same panel, or the same stop.
fn compare_open(what: &str, prefix: &str) -> Option<Panel> {
    let plain = Panel::open(prefix);
    for run in FAST {
        match (&plain, opened(prefix, run)) {
            (Ok(a), Ok(b)) => same_panel(&format!("{what} ({run:?})"), a, &b),
            (Err(a), Err(b)) => assert_eq!(*a, b, "{what} ({run:?})"),
            (a, b) => panic!("{what} ({run:?}): plain {:?}, fast {:?}", a.as_ref().map(|_| "a panel"), b.as_ref().map(|_| "a panel")),
        }
    }
    plain.ok()
}

#[test]
fn bim_files_of_every_kind() {
    let d = dir("fast_bim");
    let mut seq = Seq(11);
    let base = bim_lines(40, &["1", "2", "22"], &mut seq);
    let text = |lines: &[String], end: &str| lines.iter().map(|l| format!("{l}{end}")).collect::<String>();
    let with = |at: usize, line: &str| { let mut v = base.clone(); v[at] = line.to_string(); v };
    let insert = |at: usize, line: &str| { let mut v = base.clone(); v.insert(at, line.to_string()); v };
    let five: Vec<String> = base.iter().map(|l| { let t: Vec<&str> = l.split('\t').collect(); format!("{} {} {} {} {}", t[0], t[1], t[3], t[4], t[5]) }).collect();
    let mut cases: Vec<(&str, String)> = vec![
        ("ordinary", text(&base, "\n")),
        ("crlf", text(&base, "\r\n")),
        ("no last newline", text(&base, "\n").trim_end().to_string()),
        ("five columns", text(&five, "\n")),
        ("spaces", text(&base.iter().map(|l| format!("  {} ", l.replace('\t', " \t "))).collect::<Vec<_>>(), "\n")),
        ("seven columns", text(&base.iter().map(|l| format!("{l}\textra")).collect::<Vec<_>>(), "\n")),
        ("chr prefix", text(&base.iter().map(|l| format!("chr{l}")).collect::<Vec<_>>(), "\n")),
        ("empty line inside", text(&insert(7, ""), "\n")),
        ("blank line inside", text(&insert(7, " \t "), "\n")),
        ("empty lines at the end", text(&base, "\n") + "\n\n"),
        ("comment line", text(&insert(3, "# a comment"), "\n")),
        ("header line", text(&insert(0, "#CHROM\tID\tCM\tPOS\tA1\tA2"), "\n")),
        ("control character line", text(&insert(5, "\x01 1 2 3"), "\n")),
        ("chromosome X", text(&with(39, "X\trsX\t0\t5\tA\tC"), "\n")),
        ("chromosome 0", text(&insert(0, "0\trs0\t0\t5\tA\tC"), "\n")),
        ("chromosome 27", text(&with(20, "27\trsX\t0\t5\tA\tC"), "\n")),
        ("chromosome name", text(&with(20, "GL000191.1\trsX\t0\t5\tA\tC"), "\n")),
        ("one token", text(&with(20, "1"), "\n")),
        ("four tokens", text(&with(20, "2\trsX\t0\t5"), "\n")),
        ("four tokens first", text(&with(0, "1\trsX\t0\t5"), "\n")),
        ("five tokens among six", text(&with(20, "2 rsX 5 A C"), "\n")),
        ("negative position", text(&with(9, "1\trsneg\t0\t-5\tA\tC"), "\n")),
        ("position with letters", text(&with(9, "1\trsX\t0\t12x\tA\tC"), "\n")),
        ("position not a number", text(&with(9, "1\trsX\t0\tabc\tA\tC"), "\n")),
        ("position too large", text(&with(9, "1\trsX\t0\t2147483647\tA\tC"), "\n")),
        ("position with a sign", text(&with(0, "1\trsX\t0\t+1\tA\tC"), "\n")),
        ("split chromosome", text(&with(39, "1\trsX\t0\t999999\tA\tC"), "\n")),
        ("positions not sorted", text(&with(5, "1\trsX\t0\t1\tA\tC"), "\n")),
        ("names twice", text(&with(30, &base[2].replace("1\t", "22\t")), "\n")),
        ("names three times", text(&with(30, &base[31]).iter().enumerate().map(|(i, l)| if i == 33 { base[31].clone() } else { l.clone() }).collect::<Vec<_>>(), "\n")),
        ("long allele", text(&with(4, &format!("1\trsL\t0\t40\t{}\tC", "ACGT".repeat(20000))), "\n")),
        ("long name", text(&with(4, &format!("1\t{}\t0\t40\tA\tC", "n".repeat(70))), "\n")),
        ("very long name", text(&with(4, &format!("1\t{}\t0\t40\tA\tC", "n".repeat(70000))), "\n")),
        ("empty", String::new()),
        ("only empty lines", "\n\n \n".to_string()),
        ("one line", "7 rs1 0 5 A C\n".to_string()),
    ];
    // a missing position line that is too short after an error line: the first error is kept
    cases.push(("two errors", text(&with(20, "2 rsX 0 abc A C").iter().enumerate().map(|(i, l)| if i == 25 { "2 rsY".to_string() } else { l.clone() }).collect::<Vec<_>>(), "\n")));
    for (name, bim) in &cases {
        let prefix = d.join(name.replace(' ', "_")).to_str().unwrap().to_string();
        let lines = bim.lines().filter(|l| !l.trim_matches([' ', '\t']).is_empty() && !l.trim_start_matches([' ', '\t']).starts_with('#') && !l.starts_with('\x01')).count();
        fam_and_bed(&prefix, 21, lines, &mut Seq(5));
        std::fs::write(format!("{prefix}.bim"), bim).unwrap();
        // the fast loader takes the files in which every line is an ordinary one, and no other
        let ordinary = ["ordinary", "crlf", "no last newline", "five columns", "spaces", "seven columns", "chr prefix", "chromosome 0", "position with letters", "position with a sign",
                        "positions not sorted", "names twice", "names three times", "long allele", "long name", "one line"].contains(name);
        assert_eq!(opened(&prefix, FAST[1]).map(|p| p.loaded_fast()).unwrap_or(false), ordinary, "{name}");
        if let Some(plain) = compare_open(name, &prefix) {
            // and what PLINK says of such a panel when it is asked to clump
            let input = b"SNP P\nrs100 1e-9\nrs107 1e-8\nrs310 1e-9\nrsX 1e-10\nrs0 0.5\n";
            let want = plink_clump(Ok(&plain), input, "{in}", "{in}", "250", "1", "0.2");
            for run in FAST {
                let fast = opened(&prefix, run).unwrap();
                assert_eq!(plink_clump_with(Ok(&fast), input, "{in}", "{in}", "250", "1", "0.2", run, None), want, "{name} ({run:?})");
            }
        }
    }
    // missing and wrong files of the fileset
    let prefix = d.join("files").to_str().unwrap().to_string();
    let write = |bim: bool, fam: bool, bed: Option<&[u8]>| {
        for ext in ["bim", "fam", "bed"] { let _ = std::fs::remove_file(format!("{prefix}.{ext}")); }
        fam_and_bed(&prefix, 21, 40, &mut Seq(5));
        std::fs::write(format!("{prefix}.bim"), text(&base, "\n")).unwrap();
        if !bim { std::fs::remove_file(format!("{prefix}.bim")).unwrap(); }
        if !fam { std::fs::remove_file(format!("{prefix}.fam")).unwrap(); }
        match bed { Some(b) if b.is_empty() => std::fs::remove_file(format!("{prefix}.bed")).unwrap(), Some(b) => std::fs::write(format!("{prefix}.bed"), b).unwrap(), None => {} }
    };
    let good = { write(true, true, None); std::fs::read(format!("{prefix}.bed")).unwrap() };
    let mut sample_major = good.clone();
    sample_major[2] = 0;
    for (name, bim, fam, bed) in [("no bim", false, true, None), ("no fam", true, false, None), ("no bed", true, true, Some(&[][..])), ("short bed", true, true, Some(&good[..good.len() - 1])),
                                  ("bed without its first bytes", true, true, Some(&good[3..])), ("sample-major bed", true, true, Some(&sample_major[..])), ("bed of three bytes", true, true, Some(&good[..3]))] {
        write(bim, fam, bed);
        if let Some(plain) = compare_open(name, &prefix) {
            let want = plink_clump(Ok(&plain), b"SNP P\nrs100 1e-9\n", "{in}", "{in}", "250", "1", "0.2");
            let want_r = plink_r_square(Ok(&plain), b"rs100\nrs107\n", "{in}");
            for run in FAST {
                let fast = opened(&prefix, run).unwrap();
                assert_eq!(plink_clump_with(Ok(&fast), b"SNP P\nrs100 1e-9\n", "{in}", "{in}", "250", "1", "0.2", run, None), want, "{name} ({run:?})");
                assert_eq!(plink_r_square_with(Ok(&fast), b"rs100\nrs107\n", "{in}", run).0, want_r, "{name} ({run:?})");
            }
        }
    }
    // a .fam file PLINK stops at
    write(true, true, None);
    std::fs::write(format!("{prefix}.fam"), "f s 0 0 1\n").unwrap();
    assert!(compare_open("short fam", &prefix).is_none());
}

/// A file for `--clump` on the variants of `panel`: names of the panel and others, p-values
/// of every size, lines without a p-value, names on several lines.
fn clump_input(panel: &Panel, rows: usize, seq: &mut Seq, odd: bool) -> Vec<u8> {
    let mut out = b"SNP P\n".to_vec();
    let start = seq.below(panel.len() as u64) as usize;
    for _ in 0..rows {
        let i = if seq.chance(70) { (start + seq.below(rows as u64 * 2) as usize) % panel.len() } else { seq.below(panel.len() as u64) as usize };
        let name = if seq.chance(3) { format!("absent{}", seq.below(50)) } else { String::from_utf8_lossy(panel.id(i)).into_owned() };
        let p = match seq.below(if odd { 30 } else { 20 }) {
            0 => "1".to_string(), 1 => "0.05".to_string(), 2 => "0.01".to_string(), 3 => "0.0001".to_string(), 4 => "5e-08".to_string(), 5 => "0.03".to_string(),
            6..=12 => format!("{}e-{}", 1 + seq.below(9), 1 + seq.below(30)),
            13..=19 => format!("0.{:04}", seq.below(10000)),
            20 => "NA".to_string(), 21 => "0".to_string(), 22 => "1e-400".to_string(), 23 => String::new(), 24 => "0.5x".to_string(), 25 if seq.chance(10) => "1.5".to_string(), 26 if seq.chance(10) => "-0.1".to_string(), 27 => "-0".to_string(),
            _ => format!("{}e-{}", 1 + seq.below(9), 5 + seq.below(300)),
        };
        out.extend_from_slice(format!("{name} {p}\n").as_bytes());
    }
    out
}

#[test]
fn clumping_and_the_matrix_on_synthetic_panels() {
    let d = dir("fast_runs");
    let mut seq = Seq(2024);
    // a small panel on one chromosome, one on four, and one whose .bim file is read in pieces
    for (name, n, m, chroms, runs) in [("one", 37, 300, &["5"][..], 60), ("four", 130, 2500, &["1", "2", "9", "22"][..], 60), ("large", 67, 320000, &["1", "3", "4", "8", "12", "21"][..], 12)] {
        let prefix = d.join(name).to_str().unwrap().to_string();
        std::fs::write(format!("{prefix}.bim"), bim_lines(m, chroms, &mut seq).join("\n") + "\n").unwrap();
        fam_and_bed(&prefix, n, m, &mut seq);
        let plain = compare_open(name, &prefix).unwrap();
        let fast: Vec<(Run, Panel)> = FAST.iter().map(|&run| (run, opened(&prefix, run).unwrap())).collect();
        assert!(fast.iter().all(|(_, p)| p.loaded_fast()));
        let (mut with_members, mut stopped, mut several) = (0, 0, 0);
        for k in 0..runs {
            let rows = [5, 40, 400, 3000][k % 4].min(m * 2);
            let input = clump_input(&plain, rows, &mut seq, k % 5 == 4);
            let kb = ["1", "30", "250", "10000"][seq.below(4) as usize];
            let p1 = ["5e-08", "0.001", "0.06", "1"][seq.below(4) as usize];
            let r2 = ["0.001", "0.1", "0.5", "0.9"][seq.below(4) as usize];
            let want = plink_clump(Ok(&plain), &input, "in.txt", "out", kb, p1, r2);
            if want.status != 0 { stopped += 1; }
            if want.clumped.as_ref().is_some_and(|c| c.windows(3).any(|w| w == b"(1)")) { with_members += 1; }
            if want.kept.len() > 3 { several += 1; }
            for (run, panel) in &fast {
                assert_eq!(plink_clump_with(Ok(panel), &input, "in.txt", "out", kb, p1, r2, *run, None), want, "{name}, run {k} ({run:?}): --clump-kb {kb} --clump-p1 {p1} --clump-r2 {r2}");
            }
            // the same rows as a table, in one clumping and one per id
            let fields: Vec<(String, String)> = String::from_utf8_lossy(&input).lines().skip(1).filter_map(|l| l.split_once(' ').map(|(a, b)| (a.to_string(), b.to_string()))).collect();
            let mut dat = Frame::new();
            dat.push("rsid", Value::str(fields.iter().map(|f| f.0.clone()).collect::<Vec<_>>()));
            dat.push("pval", Value::dbl(fields.iter().map(|f| f.1.parse::<f64>().unwrap_or(fast_base::NA_REAL)).collect()));
            let ids = 1 + seq.below(12);
            dat.push("id", Value::Str(fields.iter().map(|_| if seq.chance(1) { None } else { Some(format!("gene{}", seq.below(ids))) }).collect(), None));
            let (kbn, p1n, r2n): (f64, f64, f64) = (kb.parse().unwrap(), p1.parse().unwrap(), r2.parse().unwrap());
            let want_local = ld_clump_local_with(&dat, kbn, r2n, p1n, Ok(&plain));
            let want_ids = ld_clump(&dat, kbn, r2n, p1n, &plain);
            for (run, panel) in &fast {
                let got = ld_clump_local_run(&dat, kbn, r2n, p1n, Ok(panel), *run);
                assert_eq!((got.0.lines("x"), got.1), (want_local.0.lines("x"), want_local.1.clone()), "{name}, run {k} ({run:?}): ld_clump_local");
                assert_eq!(ld_clump_run(&dat, kbn, r2n, p1n, panel, *run).lines("x"), want_ids.lines("x"), "{name}, run {k} ({run:?}): ld_clump");
            }
            // the matrix of some of the variants
            let variants: Vec<String> = fields.iter().take([1, 2, 30, 250][k % 4]).map(|f| f.0.clone()).collect();
            let variants: Vec<&str> = variants.iter().map(|s| s.as_str()).collect();
            let list: Vec<u8> = variants.iter().flat_map(|v| format!("{v}\n").into_bytes()).collect();
            let want_r = plink_r_square(Ok(&plain), &list, "out");
            let want_m = ld_matrix_local_with(&variants, k % 2 == 0, Ok(&plain));
            for (run, panel) in &fast {
                assert_eq!(plink_r_square_with(Ok(panel), &list, "out", *run).0, want_r, "{name}, run {k} ({run:?}): --r square");
                let got = ld_matrix_local_run(&variants, k % 2 == 0, Ok(panel), *run);
                assert_eq!((got.outcome.lines("x"), got.names, got.plink), (want_m.outcome.lines("x"), want_m.names.clone(), want_m.plink.clone()), "{name}, run {k} ({run:?}): ld_matrix_local");
            }
        }
        // the runs are of every kind: clumps with members, many clumps, and PLINK stopping
        assert!(with_members * 4 >= runs && several * 4 >= runs && (stopped >= 1 || runs < 60), "{name}: {with_members} runs with members, {several} with several clumps, {stopped} stopped, of {runs}");
    }
}

/// Tables that `ld_clump` warns of or stops at: the same on both paths.
#[test]
fn tables_ld_clump_stops_at() {
    let d = dir("fast_tables");
    let prefix = d.join("p").to_str().unwrap().to_string();
    let mut seq = Seq(77);
    std::fs::write(format!("{prefix}.bim"), bim_lines(200, &["3", "4"], &mut seq).join("\n") + "\n").unwrap();
    fam_and_bed(&prefix, 50, 200, &mut seq);
    let plain = Panel::open(&prefix).unwrap();
    let names: Vec<String> = (0..60).map(|i| String::from_utf8_lossy(plain.id(i * 3)).into_owned()).collect();
    let p: Vec<f64> = (0..60).map(|i| [1e-9, 1e-9, 3e-4, 0.2][i % 4]).collect();
    let ids: Vec<String> = (0..60).map(|i| format!("g{}", i % 7)).collect();
    let col = |name: &str, v: Value| (name.to_string(), v);
    let tables: Vec<(&str, Vec<(String, Value)>)> = vec![
        ("ordinary", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("no rsid", vec![col("pval", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("no pval", vec![col("rsid", Value::str(names.clone())), col("id", Value::str(ids.clone()))]),
        ("p for pval", vec![col("rsid", Value::str(names.clone())), col("p", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("no id", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone()))]),
        ("no rows", vec![col("rsid", Value::str(Vec::<String>::new())), col("pval", Value::dbl(Vec::new())), col("id", Value::str(Vec::<String>::new()))]),
        ("no rows, no pval", vec![col("rsid", Value::str(Vec::<String>::new())), col("id", Value::str(Vec::<String>::new()))]),
        ("integer ids", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone())), col("id", Value::Int((0..60).map(|i| if i == 5 { None } else { Some(i % 4) }).collect(), None))]),
        ("double ids", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone())), col("id", Value::dbl((0..60).map(|i| [0.0, -0.0, 1.5, f64::NAN][i % 4]).collect()))]),
        ("logical ids", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone())), col("id", Value::Lgl((0..60).map(|i| [Some(true), Some(false), None][i % 3]).collect(), None))]),
        ("missing ids", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone())), col("id", Value::Str((0..60).map(|i| if i % 5 == 0 { None } else { Some(format!("g{}", i % 3)) }).collect(), None))]),
        ("integer pval", vec![col("rsid", Value::str(names.clone())), col("pval", Value::Int((0..60).map(|i| Some((i % 2) as i32)).collect(), None)), col("id", Value::str(ids.clone()))]),
        ("text pval", vec![col("rsid", Value::str(names.clone())), col("pval", Value::str(vec!["0.1"; 60])), col("id", Value::str(ids.clone()))]),
        ("logical pval", vec![col("rsid", Value::str(names.clone())), col("pval", Value::lgl(vec![true; 60])), col("id", Value::str(ids.clone()))]),
        ("integer rsid", vec![col("rsid", Value::int((0..60).collect())), col("pval", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("double rsid", vec![col("rsid", Value::dbl((0..60).map(|i| i as f64).collect())), col("pval", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("missing rsid", vec![col("rsid", Value::Str(names.iter().enumerate().map(|(i, n)| if i % 9 == 0 { None } else { Some(n.clone()) }).collect(), None)), col("pval", Value::dbl(p.clone())), col("id", Value::str(ids.clone()))]),
        ("a p-value above 1 in one id", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.iter().enumerate().map(|(i, &x)| if i == 23 { 1.5 } else { x }).collect())), col("id", Value::str(ids.clone()))]),
        ("names of the .clumped file that read as numbers", vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(vec![0.5; 60])), col("id", Value::str(vec!["one"; 60]))]),
    ];
    for (name, cols) in tables {
        let dat = Frame { cols, rownames: None };
        for (kb, r2, p1) in [(10000.0, 0.001, 1.0), (250.0, 0.5, 5e-8), (10.0, 0.1, 0.99), (10000.0, 1.0, 1.0), (10000.0, 0.1, 2.0)] {
            let want = ld_clump(&dat, kb, r2, p1, &plain);
            let want_local = ld_clump_local_with(&dat, kb, r2, p1, Ok(&plain));
            for run in FAST {
                let panel = opened(&prefix, run).unwrap();
                assert_eq!(ld_clump_run(&dat, kb, r2, p1, &panel, run).lines("x"), want.lines("x"), "{name} ({run:?}), {kb} {r2} {p1}");
                let got = ld_clump_local_run(&dat, kb, r2, p1, Ok(&panel), run);
                assert_eq!((got.0.lines("x"), got.1), (want_local.0.lines("x"), want_local.1.clone()), "{name} ({run:?}), {kb} {r2} {p1}: ld_clump_local");
            }
        }
    }
    // a fileset that cannot be loaded
    let stop = Panel::open(d.join("absent").to_str().unwrap()).err().unwrap();
    let dat = Frame { cols: vec![col("rsid", Value::str(names.clone())), col("pval", Value::dbl(p.clone()))], rownames: None };
    let want = ld_clump_local_with(&dat, 10000.0, 0.001, 1.0, Err(&stop));
    let want_m = ld_matrix_local_with(&["a", "b"], true, Err(&stop));
    for run in FAST {
        let got = ld_clump_local_run(&dat, 10000.0, 0.001, 1.0, Err(&stop), run);
        assert_eq!((got.0.lines("x"), got.1), (want.0.lines("x"), want.1.clone()));
        let got = ld_matrix_local_run(&["a", "b"], true, Err(&stop), run);
        assert_eq!((got.outcome.lines("x"), got.names, got.plink), (want_m.outcome.lines("x"), want_m.names.clone(), want_m.plink.clone()));
    }
}
