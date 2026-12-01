// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Tables in and out. Reading gives a column the type that `data.table::fread` (1.14.10, the
//! version of the pinned platform) gives it, so that the functions see the data frame they
//! would have seen in R; the rules were taken from fread's behaviour on that platform
//! (data.table: src/fread.c, the parsers `parse_bool_*`, `StrtoI32`, `parse_double_regular`,
//! `parse_double_extended`, and how `Field` treats quotes and blanks). Numbers are the doubles
//! nearest to their text, which fread itself does not always return (docs/ORIGINALS.md).
//! Writing follows `data.table::fwrite(sep = "\t", na = "NA")` for what is quoted, and writes
//! every double as the shortest decimal text that reads back to the same bits.
use mr_base::{is_na, Frame, Value, NA_REAL};
use std::path::Path;

/// One field of a table: its text without the quotes, and whether it stood in quotes.
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    pub text: String,
    pub quoted: bool,
}

/// A table as text.
#[derive(Clone, Debug, Default)]
pub struct Raw {
    pub names: Vec<String>,
    pub cols: Vec<Vec<Cell>>,
}

/// The columns that are numbers by their meaning and are read as doubles whatever their text
/// looks like (a sample size of whole numbers is an integer column for fread): `NUM` of
/// validation/public/02_run_originals.R, and the p-values of the clumping table.
pub const DOUBLES: [&str; 11] = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome",
    "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome", "pval"];

/// The fields of one line. A field that starts with a double quote runs to the next quote
/// that is followed by a tab or the end of the line; the quotes inside are kept as they are
/// (fread does not turn `""` into `"`). Blanks around a field that is not quoted are dropped.
fn split_line(line: &str) -> Vec<Cell> {
    let b = line.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        let mut done = false;
        if i < b.len() && b[i] == b'"' {
            let mut j = i + 1;
            while j < b.len() {
                if b[j] == b'"' && (j + 1 == b.len() || b[j + 1] == b'\t') { break; }
                j += 1;
            }
            if j < b.len() {
                out.push(Cell { text: line[i + 1..j].to_string(), quoted: true });
                i = j + 1;
                done = true;
            }
        }
        if !done {
            let j = b[i..].iter().position(|&c| c == b'\t').map(|p| i + p).unwrap_or(b.len());
            out.push(Cell { text: line[i..j].trim_matches(' ').to_string(), quoted: false });
            i = j;
        }
        if i >= b.len() { break; }
        i += 1; // the tab
        if i == b.len() { out.push(Cell { text: String::new(), quoted: false }); break; }
    }
    out
}

impl Raw {
    pub fn read(path: &str) -> Result<Raw, String> {
        let bytes = std::fs::read(Path::new(path)).map_err(|e| format!("{path}: {e}"))?;
        if bytes.starts_with(&[0x1f, 0x8b]) { return Err(format!("{path}: the file is compressed; mr_fast reads plain text tables")); }
        let text = String::from_utf8(bytes).map_err(|_| format!("{path}: the file is not UTF-8 text"))?;
        Raw::parse(&text).map_err(|e| format!("{path}: {e}"))
    }
    pub fn parse(text: &str) -> Result<Raw, String> {
        let mut lines = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l));
        let Some(header) = lines.next() else { return Ok(Raw::default()); };
        if header.is_empty() { return Ok(Raw::default()); }
        let names: Vec<String> = split_line(header).into_iter().map(|c| c.text).collect();
        let mut cols: Vec<Vec<Cell>> = vec![Vec::new(); names.len()];
        let rest: Vec<&str> = lines.collect();
        // empty lines at the end are not rows
        let end = rest.iter().rposition(|l| !l.is_empty()).map(|p| p + 1).unwrap_or(0);
        for (i, line) in rest[..end].iter().enumerate() {
            if line.is_empty() && names.len() > 1 { return Err(format!("line {}: an empty line inside the table", i + 2)); }
            let f = split_line(line);
            if f.len() != names.len() { return Err(format!("line {}: {} fields, the header has {}", i + 2, f.len(), names.len())); }
            for (c, v) in cols.iter_mut().zip(f) { c.push(v); }
        }
        Ok(Raw { names, cols })
    }
    pub fn nrow(&self) -> usize { self.cols.first().map(|c| c.len()).unwrap_or(0) }
    pub fn col(&self, name: &str) -> Option<&Vec<Cell>> { self.names.iter().position(|n| n == name).map(|i| &self.cols[i]) }
    /// The texts of a column; a field `NA` that is not quoted is None.
    pub fn texts(&self, name: &str) -> Option<Vec<Option<String>>> {
        self.col(name).map(|c| c.iter().map(|x| if !x.quoted && x.text == "NA" { None } else { Some(x.text.clone()) }).collect())
    }

    /// The table as R holds it after `fread`, with the columns of `doubles` as numbers.
    pub fn typed(&self, doubles: &[&str]) -> Frame {
        let mut f = Frame::new();
        for (name, c) in self.names.iter().zip(&self.cols) {
            f.push(name.clone(), if doubles.contains(&name.as_str()) { forced_double(c) } else { fread_column(c) });
        }
        f
    }
}

/// A table of a file with the types of `fread` and the columns of `DOUBLES` as numbers.
pub fn read_frame(path: &str) -> Result<Frame, String> { Ok(Raw::read(path)?.typed(&DOUBLES)) }

/// `Inf`, `NaN` and their other spellings that fread reads as numbers.
fn special(s: &str) -> Option<f64> {
    let (neg, t) = match s.as_bytes().first() { Some(b'-') => (true, &s[1..]), Some(b'+') => (false, &s[1..]), _ => (false, s) };
    let v = match t {
        "inf" | "Inf" | "INF" | "infinity" | "Infinity" | "INFINITY" => f64::INFINITY,
        "nan" | "NaN" | "NAN" => return Some(f64::NAN),
        _ => return None,
    };
    Some(if neg { -v } else { v })
}

/// Whether a text is a decimal number: digits with at most one point, at least one digit, and
/// an optional exponent. Returns the power of ten of its last significant digit as fread
/// counts it (it takes 18 digits), which decides whether fread reads the field as a number.
fn decimal(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') { i += 1; }
    let (mut digits, mut taken, mut e, mut seen_point, mut started) = (0usize, 0usize, 0i64, false, false);
    while i < b.len() {
        match b[i] {
            b'0'..=b'9' => {
                digits += 1;
                if b[i] != b'0' { started = true; }
                if started && taken < 18 { taken += 1; if seen_point { e -= 1; } }
                else if started { if !seen_point { e += 1; } }
                else if seen_point { e -= 1; }
            }
            b'.' if !seen_point => seen_point = true,
            _ => break,
        }
        i += 1;
    }
    if digits == 0 { return None; }
    if i < b.len() {
        if b[i] != b'e' && b[i] != b'E' { return None; }
        i += 1;
        let neg = match b.get(i) { Some(b'-') => { i += 1; true } Some(b'+') => { i += 1; false } _ => false };
        if i == b.len() || !b[i..].iter().all(|c| c.is_ascii_digit()) { return None; }
        let x: i64 = s[i..].parse().unwrap_or(100_000);
        e += if neg { -x } else { x };
    }
    Some(e)
}

/// The double nearest to a text that R or fread take for a number; None for any other text.
pub fn parse_number(s: &str) -> Option<f64> {
    if let Some(v) = special(s) { return Some(v); }
    decimal(s)?;
    s.strip_prefix('+').unwrap_or(s).parse::<f64>().ok()
}

/// A whole number that fits R's integer.
fn integer(s: &str) -> Option<i32> {
    let t = s.strip_prefix('+').unwrap_or(s);
    let d = t.strip_prefix('-').unwrap_or(t);
    if d.is_empty() || !d.bytes().all(|c| c.is_ascii_digit()) { return None; }
    t.parse::<i32>().ok().filter(|&v| v != i32::MIN)
}
fn whole(s: &str) -> bool {
    let d = s.strip_prefix(['+', '-']).unwrap_or(s);
    !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit())
}

/// A column named in `DOUBLES`: every field is the double nearest to its text, and a field
/// that is no number is missing.
fn forced_double(c: &[Cell]) -> Value {
    Value::dbl(c.iter().map(|x| if x.text.is_empty() || x.text == "NA" { NA_REAL } else { parse_number(&x.text).unwrap_or(NA_REAL) }).collect())
}

/// The type fread gives a column, and its values.
///
/// * A field `NA` without quotes, or an empty field, is missing. (In a column of text an empty
///   field is the empty string, and `"NA"` in quotes is the text NA and makes the column text.)
/// * All fields missing: logical. All `TRUE`/`FALSE`, or all `True`/`False`, or all
///   `true`/`false`: logical. `T` and `F` are text.
/// * Whole numbers within R's integers: integer (`007` is 7). Larger whole numbers are
///   `integer64` for fread; here they are doubles (see the README of the tool).
/// * Decimal numbers, `Inf`, `NaN` and their spellings: double. A number whose exponent fread
///   does not take (beyond 350 either way) makes the column text.
fn fread_column(c: &[Cell]) -> Value {
    let missing = |x: &Cell| x.text.is_empty() || (!x.quoted && x.text == "NA");
    let present: Vec<&Cell> = c.iter().filter(|x| !missing(x)).collect();
    let quoted_na = c.iter().any(|x| x.quoted && x.text == "NA");
    if !quoted_na {
        if present.is_empty() { return Value::Lgl(vec![None; c.len()], None); }
        for (t, f) in [("TRUE", "FALSE"), ("True", "False"), ("true", "false")] {
            if present.iter().all(|x| x.text == t || x.text == f) {
                return Value::Lgl(c.iter().map(|x| if missing(x) { None } else { Some(x.text == t) }).collect(), None);
            }
        }
        if present.iter().all(|x| integer(&x.text).is_some()) {
            return Value::Int(c.iter().map(|x| if missing(x) { None } else { integer(&x.text) }).collect(), None);
        }
        let number = |x: &Cell| whole(&x.text) || special(&x.text).is_some() || decimal(&x.text).map(|e| (-350..=350).contains(&e)).unwrap_or(false);
        if present.iter().all(|x| number(x)) {
            return Value::dbl(c.iter().map(|x| if missing(x) { NA_REAL } else { parse_number(&x.text).unwrap_or(NA_REAL) }).collect());
        }
    }
    Value::Str(c.iter().map(|x| if !x.quoted && x.text == "NA" { None } else { Some(x.text.clone()) }).collect(), None)
}

/// A double as text: the shortest decimal that reads back to the same bits, in scientific
/// notation when the exponent is below -5 or above 15.
pub fn fmt_f64(x: f64) -> String {
    if x.is_nan() { return if is_na(x) { "NA".into() } else { "NaN".into() }; }
    if x.is_infinite() { return if x > 0.0 { "Inf".into() } else { "-Inf".into() }; }
    let sci = format!("{x:e}");
    let exp: i32 = sci.rsplit('e').next().and_then(|e| e.parse().ok()).unwrap_or(0);
    if !(-5..=15).contains(&exp) { sci } else { format!("{x}") }
}

/// A text field as fwrite writes it: in quotes when it is empty, is the text NA, or holds a
/// tab, a line end or a quote, or starts or ends with a blank; a quote inside is doubled.
pub fn fmt_text(s: &str) -> String {
    let needs = s.is_empty() || s == "NA" || s.contains(['\t', '\n', '\r', '"']) || s.starts_with(' ') || s.ends_with(' ');
    if needs { format!("\"{}\"", s.replace('"', "\"\"")) } else { s.to_string() }
}

/// One value of a column as the field of a table.
pub fn cell(v: &Value, i: usize) -> String {
    match v {
        Value::Dbl(x, _) => fmt_f64(x[i]),
        Value::Int(x, _) => x[i].map(|k| k.to_string()).unwrap_or_else(|| "NA".into()),
        Value::Lgl(x, _) => match x[i] { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() },
        Value::Str(x, _) => x[i].as_deref().map(fmt_text).unwrap_or_else(|| "NA".into()),
        _ => "NA".into(),
    }
}

/// A table of fields that are already formatted, written with a header line. A table without
/// columns is an empty file.
pub fn write_cells(path: &str, names: &[String], cols: &[Vec<String>]) -> Result<(), String> {
    let mut out = String::new();
    if !names.is_empty() {
        out.push_str(&names.iter().map(|n| fmt_text(n)).collect::<Vec<_>>().join("\t"));
        out.push('\n');
        let n = cols.first().map(|c| c.len()).unwrap_or(0);
        for i in 0..n {
            for (j, c) in cols.iter().enumerate() {
                if j > 0 { out.push('\t'); }
                out.push_str(&c[i]);
            }
            out.push('\n');
        }
    }
    std::fs::write(path, out).map_err(|e| format!("{path}: {e}"))
}

/// A data frame as a table. Row names are not written: the callers that have any put them
/// into a column.
pub fn write_frame(path: &str, f: &Frame) -> Result<(), String> {
    let names: Vec<String> = f.cols.iter().map(|(n, _)| n.clone()).collect();
    let cols: Vec<Vec<String>> = f.cols.iter().map(|(_, v)| (0..v.len()).map(|i| cell(v, i)).collect()).collect();
    write_cells(path, &names, &cols)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn doubles_read_back() {
        for x in [0.1, 1.0, -0.0, 1e15, 1e16, 123456.7, 1e-5, 9.999e-6, 5e-324, 1.7976931348623157e308, 0.30000000000000004, 2.5e-300] {
            let s = fmt_f64(x);
            assert_eq!(parse_number(&s).unwrap().to_bits(), x.to_bits(), "{s}");
        }
        assert_eq!(fmt_f64(1e15), "1000000000000000");
        assert_eq!(fmt_f64(1e16), "1e16");
        assert_eq!(fmt_f64(1e-5), "0.00001");
        assert_eq!(fmt_f64(9.999e-6), "9.999e-6");
        assert_eq!(fmt_f64(NA_REAL), "NA");
        assert_eq!(fmt_f64(f64::NAN), "NaN");
    }
    #[test]
    fn types_of_fread() {
        let col = |v: &[&str]| fread_column(&v.iter().map(|s| match s.strip_prefix('"') { Some(t) => Cell { text: t.trim_end_matches('"').to_string(), quoted: true }, None => Cell { text: s.to_string(), quoted: false } }).collect::<Vec<_>>());
        assert!(matches!(col(&["T", "F"]), Value::Str(..)));
        assert!(matches!(col(&["TRUE", "FALSE", "NA"]), Value::Lgl(..)));
        assert!(matches!(col(&["true", "false"]), Value::Lgl(..)));
        assert!(matches!(col(&["TRUE", "true"]), Value::Str(..)));
        assert!(matches!(col(&["TRUE", ""]), Value::Lgl(..)));
        assert!(matches!(col(&["NA", ""]), Value::Lgl(..)));
        assert_eq!(col(&["1", "-2", "+3", "NA", "007"]), Value::Int(vec![Some(1), Some(-2), Some(3), None, Some(7)], None));
        assert!(matches!(col(&["2147483647", "1"]), Value::Int(..)));
        assert!(matches!(col(&["2147483648", "1"]), Value::Dbl(..)));
        assert!(matches!(col(&["-2147483648", "1"]), Value::Dbl(..)));
        assert_eq!(col(&["1.", "-.5", "+1e5", "1E-3"]), Value::dbl(vec![1.0, -0.5, 1e5, 1e-3]));
        assert!(matches!(col(&["Inf", "-Inf", "NaN", "1"]), Value::Dbl(..)));
        assert!(matches!(col(&["0x1p3", "1"]), Value::Str(..)));
        assert!(matches!(col(&["1e400", "1"]), Value::Str(..)));
        assert!(matches!(col(&["1e-400", "1"]), Value::Str(..)));
        assert!(matches!(col(&["5e-324", "1"]), Value::Dbl(..)));
        assert!(matches!(col(&["\"1\"", "\"2\""]), Value::Int(..)));
        assert_eq!(col(&["\"NA\"", "1.5"]), Value::str(vec!["NA", "1.5"]));
        assert_eq!(col(&["", "c", "NA"]), Value::Str(vec![Some(String::new()), Some("c".into()), None], None));
        assert!(matches!(col(&["1L", "2"]), Value::Str(..)));
    }
    #[test]
    fn lines() {
        let t = Raw::parse("\"a\"\tb c\tn\n\"x\ty\"\t z \t1\n\"\"\tNA\t\n").unwrap();
        assert_eq!(t.names, ["a", "b c", "n"]);
        assert_eq!(t.cols[0][0], Cell { text: "x\ty".into(), quoted: true });
        assert_eq!(t.cols[1][0].text, "z");
        assert_eq!(t.cols[2][1].text, "");
        assert_eq!(t.nrow(), 2);
    }
}
