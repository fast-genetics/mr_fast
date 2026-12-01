// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Values as R holds them, and `dump_lines` of validation/golden/lib.R.

/// R's NA_real_: a NaN whose low word is 1954.
pub const NA_REAL: f64 = f64::from_bits(0x7FF0_0000_0000_07A2);
/// R's ISNA(): a NaN whose low word is 1954 (a NaN that is not NA prints as NaN).
pub fn is_na(x: f64) -> bool { x.is_nan() && (x.to_bits() & 0xFFFF_FFFF) == 1954 }

/// A vector or array (dims given) of one type, a list, a data frame, or NULL.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Dbl(Vec<f64>, Option<Vec<usize>>),
    Int(Vec<Option<i32>>, Option<Vec<usize>>),
    Lgl(Vec<Option<bool>>, Option<Vec<usize>>),
    Str(Vec<Option<String>>, Option<Vec<usize>>),
    /// A list. An unnamed list has the names "1", "2", ...
    List(Vec<(String, Value)>),
    Frame(Frame),
}
impl Value {
    pub fn dbl(v: Vec<f64>) -> Value { Value::Dbl(v, None) }
    pub fn int(v: Vec<i32>) -> Value { Value::Int(v.into_iter().map(Some).collect(), None) }
    pub fn lgl(v: Vec<bool>) -> Value { Value::Lgl(v.into_iter().map(Some).collect(), None) }
    pub fn str<S: Into<String>>(v: Vec<S>) -> Value { Value::Str(v.into_iter().map(|s| Some(s.into())).collect(), None) }
    pub fn len(&self) -> usize {
        match self {
            Value::Null => 0,
            Value::Dbl(v, _) => v.len(),
            Value::Int(v, _) => v.len(),
            Value::Lgl(v, _) => v.len(),
            Value::Str(v, _) => v.len(),
            Value::List(v) => v.len(),
            Value::Frame(f) => f.cols.len(),
        }
    }
    pub fn is_empty(&self) -> bool { self.len() == 0 }
}

/// A data frame: named columns of equal length. `rownames` is set only when R holds character
/// row names (automatic row names 1..n are not written to the answer key).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Frame {
    pub cols: Vec<(String, Value)>,
    pub rownames: Option<Vec<String>>,
}
impl Frame {
    pub fn new() -> Frame { Frame::default() }
    pub fn push<S: Into<String>>(&mut self, name: S, v: Value) { self.cols.push((name.into(), v)); }
    pub fn get(&self, name: &str) -> Option<&Value> { self.cols.iter().find(|(n, _)| n == name).map(|(_, v)| v) }
    pub fn nrow(&self) -> usize { self.cols.first().map(|(_, v)| v.len()).unwrap_or(0) }
}

/// sprintf("%a", x) as R gives it on glibc: all the bits of a double.
pub fn hex(x: f64) -> String {
    if x.is_nan() { return if is_na(x) { "NA".into() } else { "NaN".into() }; }
    if x.is_infinite() { return if x > 0.0 { "Inf".into() } else { "-Inf".into() }; }
    let bits = x.to_bits();
    let sign = if bits >> 63 == 1 { "-" } else { "" };
    let e = ((bits >> 52) & 0x7FF) as i64;
    let m = bits & 0x000F_FFFF_FFFF_FFFF;
    if e == 0 && m == 0 { return format!("{sign}0x0p+0"); }
    let (lead, exp) = if e == 0 { (0, -1022) } else { (1, e - 1023) };
    let mut frac = format!("{m:013x}");
    while frac.ends_with('0') { frac.pop(); }
    let dot = if frac.is_empty() { "" } else { "." };
    let es = if exp < 0 { "-" } else { "+" };
    format!("{sign}0x{lead}{dot}{frac}p{es}{}", exp.abs())
}

fn dims(d: &Option<Vec<usize>>) -> String {
    match d { Some(d) => format!(" [{}]", d.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("x")), None => String::new() }
}

/// `dump_lines(tag, x)` of validation/golden/lib.R.
pub fn dump_lines(tag: &str, x: &Value) -> Vec<String> {
    let atom = |d: &Option<Vec<usize>>, cells: Vec<String>| vec![format!("{tag}{} {}", dims(d), cells.join(" "))];
    match x {
        Value::Null => vec![format!("{tag} NULL")],
        Value::Dbl(v, d) => atom(d, v.iter().map(|&x| hex(x)).collect()),
        Value::Int(v, d) => atom(d, v.iter().map(|x| x.map(|i| i.to_string()).unwrap_or_else(|| "NA".into())).collect()),
        Value::Lgl(v, d) => atom(d, v.iter().map(|x| match x { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() }).collect()),
        Value::Str(v, d) => atom(d, v.iter().map(|x| x.clone().unwrap_or_else(|| "NA".into())).collect()),
        Value::List(items) => {
            if items.is_empty() { return vec![format!("{tag} EMPTY")]; }
            items.iter().flat_map(|(n, v)| dump_lines(&format!("{tag}${n}"), v)).collect()
        }
        Value::Frame(f) => {
            if f.cols.is_empty() { return vec![format!("{tag} EMPTY")]; }
            let mut out = Vec::new();
            if let Some(rn) = &f.rownames { out.push(format!("{tag}$.rownames {}", rn.join(" "))); }
            out.extend(f.cols.iter().flat_map(|(n, v)| dump_lines(&format!("{tag}${n}"), v)));
            out
        }
    }
}

/// What a call of an original gave: its warnings in order, and its value or the message it
/// stopped with. `lines` is `run_original` of validation/golden/lib.R.
#[derive(Clone, Debug, PartialEq)]
pub struct Outcome {
    pub warnings: Vec<String>,
    pub value: Result<Value, String>,
}
impl Outcome {
    pub fn ok(v: Value) -> Outcome { Outcome { warnings: Vec::new(), value: Ok(v) } }
    pub fn err<S: Into<String>>(m: S) -> Outcome { Outcome { warnings: Vec::new(), value: Err(m.into()) } }
    pub fn lines(&self, tag: &str) -> Vec<String> {
        let one = |s: &str| s.replace('\n', "\\n");
        let mut out: Vec<String> = self.warnings.iter().map(|w| format!("{tag} WARNING {}", one(w))).collect();
        match &self.value {
            Err(m) => out.push(format!("{tag} ERROR {}", one(m))),
            Ok(v) => out.extend(dump_lines(tag, v)),
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hex_like_glibc() {
        assert_eq!(hex(3.0), "0x1.8p+1");
        assert_eq!(hex(1.0), "0x1p+0");
        assert_eq!(hex(0.0), "0x0p+0");
        assert_eq!(hex(-0.0), "-0x0p+0");
        assert_eq!(hex(0.1), "0x1.999999999999ap-4");
        assert_eq!(hex(5e-324), "0x0.0000000000001p-1022");
        assert_eq!(hex(f64::NAN), "NaN");
        assert_eq!(hex(NA_REAL), "NA");
        assert_eq!(hex(f64::NEG_INFINITY), "-Inf");
    }
}
