// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Reading tables: every input table of the bundled answer key gets the column types and the
//! numbers the originals ran on (`Case::frame`, which takes the numeric columns from
//! `expected/input.<file>.txt`, and those files themselves, which hold the bits R had); and a
//! table written by the tool reads back to the same values.
use fast_base::golden;
use fast_base::{Frame, Value, NA_REAL};
use mr_fast_cli::tables::{read_frame, write_frame};

#[test]
fn golden_inputs_as_the_originals_saw_them() {
    let (mut files, mut columns) = (0, 0);
    for case in golden::cases("") {
        for name in ["dat.tsv", "exposure.tsv", "outcome.tsv", "exposures.tsv", "in.tsv"] {
            let path = case.dir.join(name);
            if !path.exists() { continue; }
            let got = read_frame(path.to_str().unwrap()).unwrap();
            let want = case.frame(name);
            assert_eq!(got.cols.len(), want.cols.len(), "{}/{name}", case.name);
            for ((gn, gv), (wn, wv)) in got.cols.iter().zip(&want.cols) {
                assert_eq!(gn, wn);
                let same = match (gv, wv) {
                    (Value::Dbl(a, _), Value::Dbl(b, _)) => a.iter().map(|x| x.to_bits()).eq(b.iter().map(|x| x.to_bits())),
                    (a, b) => a == b,
                };
                assert!(same, "{}/{name}: column {gn}: {:?} against {:?}", case.name, gv, wv);
                columns += 1;
            }
            // the numbers R had, with their bits
            let key = std::fs::read_to_string(case.dir.join("expected").join(format!("input.{name}.txt"))).unwrap_or_default();
            for line in key.lines() {
                let mut f = line.split(' ');
                let col = f.next().unwrap().strip_prefix("input$").unwrap();
                let bits: Vec<&str> = f.filter(|s| !s.is_empty()).collect();
                let Some(Value::Dbl(v, _)) = got.get(col) else { panic!("{}/{name}: {col} is not a column of numbers", case.name) };
                assert_eq!(v.iter().map(|&x| fast_base::hex(x)).collect::<Vec<_>>(), bits, "{}/{name}: {col}", case.name);
            }
            files += 1;
        }
    }
    eprintln!("{files} input tables of the answer key, {columns} columns: types and numbers as the originals saw them");
    assert!(files >= 130);
}

#[test]
fn a_written_table_reads_back() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("tables_round_trip");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("t.tsv");
    let mut f = Frame::new();
    let numbers = vec![0.1, -2.5e-300, 1e15, 1e16, 5e-324, f64::INFINITY, f64::NEG_INFINITY, f64::NAN, NA_REAL, 1.0 / 3.0];
    f.push("x", Value::dbl(numbers.clone()));
    f.push("n", Value::Int(vec![Some(1), None, Some(-7), Some(0), Some(2147483647), Some(5), Some(6), Some(7), Some(8), Some(9)], None));
    f.push("keep", Value::Lgl(vec![Some(true), Some(false), None, Some(true), Some(true), Some(true), Some(true), Some(true), Some(true), Some(true)], None));
    f.push("a name", Value::Str(vec![Some("a b".into()), Some(String::new()), None, Some("tab\there".into()), Some("<0.001".into()), Some(" x ".into()), Some("T".into()), Some("rs1".into()), Some("rs2".into()), Some("rs3".into())], None));
    write_frame(path.to_str().unwrap(), &f).unwrap();
    let back = read_frame(path.to_str().unwrap()).unwrap();
    let Some(Value::Dbl(x, _)) = back.get("x") else { panic!("x") };
    assert_eq!(x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), numbers.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
    for name in ["n", "keep", "a name"] { assert_eq!(back.get(name), f.get(name), "{name}"); }
}
