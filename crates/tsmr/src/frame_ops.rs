// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! What R does to data frames around `harmonise_data`, on `fast_base::Frame`. Follows
//! R 4.3.3: `merge.data.frame` (src/library/base/R/merge.R) with `do_merge` and
//! `isort_with_index` (src/main/util.c), `sort.list` and `order` for the order of the
//! merged rows, `$` on a data frame (partial matching of names), `$<-.data.frame`,
//! `as.numeric` on character vectors (`R_strtod5` in src/main/util.c, `String2Real` in
//! src/main/coerce.c), and the binding of data frames by rows with missing columns filled
//! (`data.table::rbindlist(fill = TRUE)`, to the extent `harmonise_data` uses it).
//!
//! The reference platform runs R in the C locale: strings are ordered by their bytes.
use fast_base::f80::F80;
use fast_base::{is_na, Frame, Value, NA_REAL};
use std::collections::HashMap;

/// The message of an error for something R would do and this port does not.
pub fn not_ported(what: &str) -> String { format!("mr_fast: not ported: {what}") }

/// One value of a column, as `match()` and `==` compare it: NA is a value of its own, the two
/// zeros of a double are the same, every NaN that is not NA is the same.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Key { Na, I(i32), D(u64), S(String) }

/// The place of a type in R's order of coercion: logical, integer, double, character.
pub fn rank(v: &Value) -> Result<u8, String> {
    match v {
        Value::Lgl(..) => Ok(0),
        Value::Int(..) => Ok(1),
        Value::Dbl(..) => Ok(2),
        Value::Str(..) => Ok(3),
        _ => Err(not_ported("a column that is not a logical, integer, numeric or character vector")),
    }
}

/// The values of a column coerced to the type of rank `to` (at least its own).
pub fn keys(v: &Value, to: u8) -> Result<Vec<Key>, String> {
    let dbl = |x: f64| if is_na(x) { Key::Na } else if x.is_nan() { Key::D(f64::NAN.to_bits()) } else if x == 0.0 { Key::D(0) } else { Key::D(x.to_bits()) };
    Ok(match v {
        Value::Str(s, _) => s.iter().map(|x| x.clone().map(Key::S).unwrap_or(Key::Na)).collect(),
        Value::Int(s, _) => s.iter().map(|x| match x {
            None => Key::Na,
            Some(i) => match to { 3 => Key::S(i.to_string()), 2 => dbl(*i as f64), _ => Key::I(*i) },
        }).collect(),
        Value::Lgl(s, _) => s.iter().map(|x| match x {
            None => Key::Na,
            Some(b) => match to { 3 => Key::S(if *b { "TRUE" } else { "FALSE" }.to_string()), 2 => dbl(*b as i32 as f64), _ => Key::I(*b as i32) },
        }).collect(),
        Value::Dbl(s, _) => {
            if to == 3 && s.iter().any(|x| !is_na(*x)) { return Err(not_ported("numbers compared with character strings (as.character of a double)")); }
            s.iter().map(|x| dbl(*x)).collect()
        }
        _ => return Err(not_ported("a column that is not a logical, integer, numeric or character vector")),
    })
}
/// The values of a column in its own type.
pub fn own_keys(v: &Value) -> Result<Vec<Key>, String> { keys(v, rank(v)?) }

/// `match(a, b, 0L)`: for each of `a` the 1-based place of its first equal in `b`, or 0.
pub fn match_first(a: &[Key], b: &[Key]) -> Vec<usize> {
    let mut first: HashMap<&Key, usize> = HashMap::new();
    for (i, k) in b.iter().enumerate() { first.entry(k).or_insert(i + 1); }
    a.iter().map(|k| first.get(k).copied().unwrap_or(0)).collect()
}

pub fn na_at(v: &Value, i: usize) -> bool {
    match v {
        Value::Dbl(x, _) => x[i].is_nan(),
        Value::Int(x, _) => x[i].is_none(),
        Value::Lgl(x, _) => x[i].is_none(),
        Value::Str(x, _) => x[i].is_none(),
        _ => false,
    }
}

/// `v[idx]` with 0-based places.
pub fn take(v: &Value, idx: &[usize]) -> Value {
    match v {
        Value::Dbl(x, _) => Value::Dbl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Int(x, _) => Value::Int(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Lgl(x, _) => Value::Lgl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Str(x, _) => Value::Str(idx.iter().map(|&i| x[i].clone()).collect(), None),
        other => other.clone(),
    }
}
/// The rows `idx` of a data frame, with automatic row names.
pub fn take_rows(f: &Frame, idx: &[usize]) -> Frame {
    Frame { cols: f.cols.iter().map(|(n, v)| (n.clone(), take(v, idx))).collect(), rownames: None }
}

/// `f$name`: the column of that name, or the only column whose name starts with it.
pub fn dollar<'a>(f: &'a Frame, name: &str) -> Option<&'a Value> {
    if let Some(v) = f.get(name) { return Some(v); }
    let mut part = f.cols.iter().filter(|(n, _)| n.starts_with(name));
    match (part.next(), part.next()) { (Some((_, v)), None) => Some(v), _ => None }
}

/// `f$name <- v` (`$<-.data.frame`): replaces the column of exactly that name where it stands,
/// or adds it as the last one. A value of another length than the rows is R's error.
pub fn set_col(f: &mut Frame, name: &str, v: Value) -> Result<(), String> {
    let n = f.nrow();
    if !f.cols.is_empty() && v.len() != n {
        return Err(format!("replacement has {} {}, data has {}", v.len(), if v.len() == 1 { "row" } else { "rows" }, n));
    }
    match f.cols.iter_mut().find(|(c, _)| c == name) {
        Some(c) => c.1 = v,
        None => f.cols.push((name.to_string(), v)),
    }
    Ok(())
}
pub fn drop_col(f: &mut Frame, name: &str) { f.cols.retain(|(c, _)| c != name); }

/// `sort.list(v)` / `order(v)` with NA last: the 0-based places in increasing order, equal
/// values in their order of appearance (the radix sort is stable, and the shell sort of
/// `order` breaks ties by place). Strings by bytes (C locale).
pub fn order(v: &Value) -> Result<Vec<usize>, String> {
    use std::cmp::Ordering;
    fn opt<T, F: Fn(&T, &T) -> Ordering>(a: &Option<T>, b: &Option<T>, f: F) -> Ordering {
        match (a, b) { (None, None) => Ordering::Equal, (None, _) => Ordering::Greater, (_, None) => Ordering::Less, (Some(a), Some(b)) => f(a, b) }
    }
    let mut idx: Vec<usize> = (0..v.len()).collect();
    match v {
        Value::Str(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.as_bytes().cmp(q.as_bytes()))),
        Value::Int(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.cmp(q))),
        Value::Lgl(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.cmp(q))),
        Value::Dbl(x, _) => idx.sort_by(|&a, &b| {
            let o = |i: usize| if x[i].is_nan() { None } else { Some(x[i]) };
            opt(&o(a), &o(b), |p, q| p.partial_cmp(q).unwrap())
        }),
        _ => return Err(not_ported("ordering by a column that is not a vector")),
    }
    Ok(idx)
}

/// `isort_with_index` of src/main/util.c: a shell sort of `x` that carries `indx` along. It is
/// not stable, and the order it leaves equal values in decides the order of merged rows.
fn isort_with_index(x: &mut [i32], indx: &mut [i32]) {
    let n = x.len();
    let mut h = 1usize;
    while h <= n / 9 { h = 3 * h + 1; }
    while h > 0 {
        for i in h..n {
            let v = x[i]; let iv = indx[i];
            let mut j = i;
            while j >= h && x[j - h] > v { x[j] = x[j - h]; indx[j] = indx[j - h]; j -= h; }
            x[j] = v; indx[j] = iv;
        }
        h /= 3;
    }
}

/// `.Internal(merge(xinds, yinds, FALSE, FALSE))`: the pairs of rows (0-based) that share a key.
fn do_merge(xinds: &[usize], yinds: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let (nx, ny) = (xinds.len(), yinds.len());
    let mut xi: Vec<i32> = xinds.iter().map(|&v| v as i32).collect();
    let mut yi: Vec<i32> = yinds.iter().map(|&v| v as i32).collect();
    let mut ix: Vec<i32> = (0..nx as i32).collect();
    let mut iy: Vec<i32> = (0..ny as i32).collect();
    isort_with_index(&mut xi, &mut ix);
    isort_with_index(&mut yi, &mut iy);
    let mut i = xi.iter().position(|&v| v > 0).unwrap_or(nx);
    let mut j = yi.iter().position(|&v| v > 0).unwrap_or(ny);
    let (mut ansx, mut ansy) = (Vec::new(), Vec::new());
    while i < nx {
        let tmp = xi[i];
        let mut nnx = i;
        while nnx < nx && xi[nnx] == tmp { nnx += 1; }
        while j < ny && yi[j] < tmp { j += 1; }
        let mut nny = j;
        while nny < ny && yi[nny] == tmp { nny += 1; }
        for i0 in i..nnx { for j0 in j..nny { ansx.push(ix[i0] as usize); ansy.push(iy[j0] as usize); } }
        i = nnx; j = nny;
    }
    (ansx, ansy)
}

/// `merge(x, y, by = by)` for one key column and rows present in both (with every row of `x`
/// matched, `all.x = TRUE` gives the same). Columns: the key, the others of `x`, the others
/// of `y`, a name in both getting `.x` and `.y`. Rows: in the order of the key of `x`.
pub fn merge(x: &Frame, y: &Frame, by: &str, warnings: &mut Vec<String>) -> Result<Frame, String> {
    let (kxv, kyv) = match (x.get(by), y.get(by)) {
        (Some(a), Some(b)) => (a, b),
        _ => return Err("'by' must specify a uniquely valid column".to_string()),
    };
    let to = rank(kxv)?.max(rank(kyv)?);
    let (bx, by_) = (keys(kxv, to)?, keys(kyv, to)?);
    let comm = match_first(&bx, &by_);
    let bxy: Vec<Key> = bx.iter().zip(&comm).filter(|(_, &c)| c > 0).map(|(k, _)| k.clone()).collect();
    let xinds = match_first(&bx, &bxy);
    let yinds = match_first(&by_, &bxy);
    let (xi, yi) = if !bx.is_empty() && !by_.is_empty() { do_merge(&xinds, &yinds) } else { (Vec::new(), Vec::new()) };

    let nm_x0: Vec<&String> = x.cols.iter().map(|(n, _)| n).filter(|n| n.as_str() != by).collect();
    let nm_y0: Vec<&String> = y.cols.iter().map(|(n, _)| n).filter(|n| n.as_str() != by).collect();
    let nm_x: Vec<String> = nm_x0.iter().map(|n| if nm_y0.contains(n) { format!("{n}.x") } else { (*n).clone() }).collect();
    let mut nm_y: Vec<String> = nm_y0.iter().map(|n| if nm_x0.contains(n) { format!("{n}.y") } else { (*n).clone() }).collect();
    for n in nm_y.iter_mut() { if n == by { n.push_str(".y"); } }           // no.dups
    let mut names: Vec<String> = vec![by.to_string()];
    names.extend(nm_x); names.extend(nm_y);
    let dup: Vec<String> = names.iter().enumerate().filter(|(i, n)| names[..*i].contains(n)).map(|(_, n)| n.clone()).collect();
    if dup.len() > 1 {
        warnings.push(format!("column names {} are duplicated in the result", dup.iter().map(|n| format!("'{n}'")).collect::<Vec<_>>().join(", ")));
    } else if dup.len() == 1 {
        warnings.push(format!("column name '{}' is duplicated in the result", dup[0]));
    }
    // `[.data.frame`, which puts the rows in order, makes duplicated names unique (make.unique)
    if !dup.is_empty() {
        let mut counts: HashMap<String, usize> = HashMap::new();
        for i in 0..names.len() {
            if !names[..i].contains(&names[i]) { continue; }
            let base = names[i].clone();
            let mut cnt = *counts.get(&base).unwrap_or(&1);
            let mut cand = format!("{base}.{cnt}");
            while names.contains(&cand) { cnt += 1; cand = format!("{base}.{cnt}"); }
            counts.insert(base, cnt + 1);
            names[i] = cand;
        }
    }
    // the rows, sorted by the key of x in its own type
    let ord = order(&take(kxv, &xi))?;
    let rx: Vec<usize> = ord.iter().map(|&i| xi[i]).collect();
    let ry: Vec<usize> = ord.iter().map(|&i| yi[i]).collect();
    let mut cols: Vec<Value> = vec![take(kxv, &rx)];
    cols.extend(x.cols.iter().filter(|(n, _)| n != by).map(|(_, v)| take(v, &rx)));
    cols.extend(y.cols.iter().filter(|(n, _)| n != by).map(|(_, v)| take(v, &ry)));
    Ok(Frame { cols: names.into_iter().zip(cols).collect(), rownames: None })
}

fn is_space(b: u8) -> bool { matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') }
fn is_blank(s: &[u8]) -> bool { s.iter().all(|&b| is_space(b)) }
fn starts_ci(s: &[u8], word: &str) -> bool { s.len() >= word.len() && s[..word.len()].eq_ignore_ascii_case(word.as_bytes()) }

/// `R_strtod(str, &endp)`: the number at the start of `s` and how many bytes it took. R builds
/// the digits and scales by the power of ten in `long double`, which is not always the double
/// nearest to the text. Not reproduced: texts of several thousand digits, whose intermediate
/// values leave the range of the extended format.
pub fn r_strtod(s: &[u8]) -> (f64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let ten = F80::from_f64(10.0);
    let mut p = 0;
    while is_space(at(p)) { p += 1; }
    let mut sign = 1.0f64;
    match at(p) { b'-' => { sign = -1.0; p += 1; } b'+' => { p += 1; } _ => {} }
    if starts_ci(&s[p..], "NaN") { return (sign * f64::NAN, p + 3); }
    if starts_ci(&s[p..], "infinity") { return (sign * f64::INFINITY, p + 8); }
    if starts_ci(&s[p..], "Inf") { return (sign * f64::INFINITY, p + 3); }
    let mut ans = F80::ZERO;
    let mut expn: i64 = 0;
    let exponent = |p: &mut usize| -> i64 {
        let mut expsign = 1;
        *p += 1;
        match at(*p) { b'-' => { expsign = -1; *p += 1; } b'+' => { *p += 1; } _ => {} }
        let mut n: i64 = 0;
        while at(*p).is_ascii_digit() { if n < 9999 { n = n * 10 + (at(*p) - b'0') as i64; } *p += 1; }
        expsign * n
    };
    if s.len() - p > 2 && at(p) == b'0' && (at(p + 1) == b'x' || at(p + 1) == b'X') {
        let sixteen = F80::from_f64(16.0);
        let mut exph: i64 = -1;
        p += 2;
        loop {
            let c = at(p);
            let d = match c { b'0'..=b'9' => c - b'0', b'a'..=b'f' => c - b'a' + 10, b'A'..=b'F' => c - b'A' + 10,
                b'.' => { exph = 0; p += 1; continue; } _ => break };
            ans = sixteen.mul(ans).add(F80::from_f64(d as f64));
            if exph >= 0 { exph += 4; }
            p += 1;
        }
        if at(p) == b'p' || at(p) == b'P' {
            let e = exponent(&mut p);
            if ans.to_f64() != 0.0 {
                // fac = 2^n by repeated squaring of a double, as the original does
                let pow2 = |mut n: i64| { let mut fac = F80::from_f64(1.0); let mut p2 = 2.0f64; while n != 0 { if n & 1 == 1 { fac = fac.mul(F80::from_f64(p2)); } n >>= 1; p2 *= p2; } fac };
                expn += e;
                if exph > 0 {
                    if expn - exph < -122 { ans = ans.div(pow2(exph)); } else { expn -= exph; }
                }
                if expn < 0 { ans = ans.div(pow2(-expn)); } else { ans = ans.mul(pow2(expn)); }
            }
        }
        return (sign * ans.to_f64(), p);
    }
    let mut ndigits: i64 = 0;
    while at(p).is_ascii_digit() { ans = ten.mul(ans).add(F80::from_f64((at(p) - b'0') as f64)); p += 1; ndigits += 1; }
    if at(p) == b'.' {
        p += 1;
        while at(p).is_ascii_digit() { ans = ten.mul(ans).add(F80::from_f64((at(p) - b'0') as f64)); p += 1; ndigits += 1; expn -= 1; }
    }
    if ndigits == 0 { return (NA_REAL, 0); }
    if at(p) == b'e' || at(p) == b'E' { expn += exponent(&mut p); }
    if expn + ndigits < -300 {
        for _ in 0..ndigits { ans = ans.div(ten); }
        expn += ndigits;
    }
    // Beyond these exponents the result is 0 or infinite whatever the digits; the original gets
    // there through values outside the extended format.
    if expn < -5000 { return (sign * 0.0, p); }
    if expn >= 0 && ans.to_f64() == 0.0 { return (sign * 0.0, p); }     // "allow big exponents on 0"
    if expn > 5000 { return (sign * f64::INFINITY, p); }
    let mut p10 = ten;
    let mut fac = F80::from_f64(1.0);
    if expn < -307 {
        let mut n = -expn;
        while n != 0 { if n & 1 == 1 { fac = fac.div(p10); } n >>= 1; if n != 0 { p10 = p10.mul(p10); } }
        ans = ans.mul(fac);
    } else if expn < 0 {
        let mut n = -expn;
        while n != 0 { if n & 1 == 1 { fac = fac.mul(p10); } n >>= 1; if n != 0 { p10 = p10.mul(p10); } }
        ans = ans.div(fac);
    } else {
        let mut n = expn;
        while n != 0 { if n & 1 == 1 { fac = fac.mul(p10); } n >>= 1; if n != 0 { p10 = p10.mul(p10); } }
        ans = ans.mul(fac);
    }
    if ans.sub(F80::from_f64(f64::MAX)).to_f64() > 0.0 { return (sign * f64::INFINITY, p); }
    (sign * ans.to_f64(), p)
}

/// `as.numeric(v)`. `warned` is set when a string is not a number ("NAs introduced by coercion").
pub fn as_numeric(v: &Value, warned: &mut bool) -> Result<Vec<f64>, String> {
    Ok(match v {
        Value::Dbl(x, _) => x.clone(),
        Value::Int(x, _) => x.iter().map(|i| i.map(|i| i as f64).unwrap_or(NA_REAL)).collect(),
        Value::Lgl(x, _) => x.iter().map(|b| b.map(|b| b as i32 as f64).unwrap_or(NA_REAL)).collect(),
        Value::Str(x, _) => x.iter().map(|s| match s {
            None => NA_REAL,
            Some(s) if is_blank(s.as_bytes()) => NA_REAL,
            Some(s) => {
                let (val, used) = r_strtod(s.as_bytes());
                if is_blank(&s.as_bytes()[used..]) { val } else { *warned = true; NA_REAL }
            }
        }).collect(),
        Value::Null => Vec::new(),
        _ => return Err(not_ported("as.numeric of a column that is not a vector")),
    })
}

/// `as.character(v)` for the types whose text needs no formatting of doubles.
pub fn as_character(v: &Value) -> Result<Vec<Option<String>>, String> {
    Ok(match v {
        Value::Str(x, _) => x.clone(),
        Value::Int(x, _) => x.iter().map(|i| i.map(|i| i.to_string())).collect(),
        Value::Lgl(x, _) => x.iter().map(|b| b.map(|b| if b { "TRUE" } else { "FALSE" }.to_string())).collect(),
        Value::Dbl(x, _) if x.iter().all(|d| is_na(*d)) => vec![None; x.len()],
        Value::Null => Vec::new(),
        _ => return Err(not_ported("as.character of a numeric (double) column")),
    })
}

fn coerce(v: &Value, to: u8) -> Result<Value, String> {
    if rank(v)? == to { return Ok(take(v, &(0..v.len()).collect::<Vec<_>>())); }
    Ok(match to {
        3 => Value::Str(as_character(v)?, None),
        2 => Value::Dbl(as_numeric(v, &mut false)?, None),
        _ => match v { Value::Lgl(x, _) => Value::Int(x.iter().map(|b| b.map(|b| b as i32)).collect(), None), _ => unreachable!() },
    })
}
fn na_vec(to: u8, n: usize) -> Value {
    match to { 3 => Value::Str(vec![None; n], None), 2 => Value::Dbl(vec![NA_REAL; n], None), 1 => Value::Int(vec![None; n], None), _ => Value::Lgl(vec![None; n], None) }
}
fn append(a: &mut Value, b: Value) {
    match (a, b) {
        (Value::Str(a, _), Value::Str(b, _)) => a.extend(b),
        (Value::Dbl(a, _), Value::Dbl(b, _)) => a.extend(b),
        (Value::Int(a, _), Value::Int(b, _)) => a.extend(b),
        (Value::Lgl(a, _), Value::Lgl(b, _)) => a.extend(b),
        _ => unreachable!(),
    }
}

/// The data frames one under the other (`rbindlist(fill = TRUE, use.names = TRUE)`, and
/// `rbind` of data frames with the same columns): columns in their order of first
/// appearance, each of the highest type it has in any of the frames, NA where a frame
/// lacks it.
pub fn rbind(frames: &[Frame]) -> Result<Frame, String> {
    let mut names: Vec<&String> = Vec::new();
    for f in frames { for (n, _) in &f.cols { if !names.contains(&n) { names.push(n); } } }
    let mut out = Frame::new();
    for n in names {
        let mut to = 0u8;
        for f in frames { if let Some(v) = f.get(n) { to = to.max(rank(v)?); } }
        let mut col = na_vec(to, 0);
        for f in frames {
            match f.get(n) { Some(v) => append(&mut col, coerce(v, to)?), None => append(&mut col, na_vec(to, f.nrow())) }
        }
        out.push(n.clone(), col);
    }
    Ok(out)
}
