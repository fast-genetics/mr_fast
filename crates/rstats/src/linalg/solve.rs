// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's own layer over BLAS and LAPACK: `%*%` and `crossprod` (R: src/main/array.c, `matprod`,
//! `crossprod`, `symcrossprod`, `simple_matprod`, `simple_crossprod`, `mayHaveNaNOrInf`),
//! `solve` (R: src/library/base/R/solve.R, `La_solve` in src/modules/lapack/Lapack.c), and
//! `eigen` of a symmetric 1 x 1 matrix (R: src/library/base/R/eigen.R, `La_rs`; LAPACK dsyevr).
use super::blas::{dgemm_nn, dgemm_tn, dgemv_n, dgemv_t, dsyrk_ut};
use super::lapack::{dgecon_one, dgesv, dlange_one};
use super::Matrix;

/// R's quick test for a NaN or an infinity before it trusts the BLAS: the sums of
/// consecutive pairs are tested, so two large finite numbers whose sum overflows also count.
fn may_have_nan_or_inf(x: &[f64]) -> bool {
    let n = x.len();
    if n & 1 != 0 && !x[0].is_finite() { return true; }
    let mut i = n & 1;
    while i < n {
        if !(x[i] + x[i + 1]).is_finite() { return true; }
        i += 2;
    }
    false
}

/// `x %*% y` of two matrices (a vector operand is made a matrix by the caller, as R does:
/// see `Matrix::row_vector` and `Matrix::col_vector`). With the default `options(matprod)`
/// R uses a plain double loop when an operand may hold NaN or Inf, and otherwise the BLAS:
/// dgemv when the result is a vector, dgemm when it is not.
pub fn matprod(x: &Matrix, y: &Matrix) -> Result<Matrix, String> {
    if x.ncol != y.nrow { return Err("non-conformable arguments".to_string()); }
    let (nrx, ncx, nry, ncy) = (x.nrow, x.ncol, y.nrow, y.ncol);
    let mut z = Matrix::zeros(nrx, ncy);
    if nrx == 0 || ncx == 0 || nry == 0 || ncy == 0 { return Ok(z); }
    if may_have_nan_or_inf(&x.data) || may_have_nan_or_inf(&y.data) {
        for i in 0..nrx {
            for k in 0..ncy {
                let mut sum = 0.0f64;
                for j in 0..ncx { sum += x.data[i + j * nrx] * y.data[j + k * nry]; }
                z.data[i + k * nrx] = sum;
            }
        }
        return Ok(z);
    }
    if ncy == 1 {
        dgemv_n(nrx, ncx, &x.data, nrx, &y.data, &mut z.data);
    } else if nrx == 1 {
        // x Y computed as Y' x'
        dgemv_t(nry, ncy, &y.data, nry, &x.data, &mut z.data);
    } else {
        dgemm_nn(nrx, ncy, ncx, &x.data, nrx, &y.data, nry, &mut z.data, nrx);
    }
    Ok(z)
}

/// `crossprod(x, y)`, that is t(x) %*% y, and `crossprod(x)` when `y` is None (which R
/// computes with dsyrk and mirrors).
pub fn crossprod(x: &Matrix, y: Option<&Matrix>) -> Result<Matrix, String> {
    let sym = y.is_none();
    let y = y.unwrap_or(x);
    if x.nrow != y.nrow { return Err("non-conformable arguments".to_string()); }
    let (nrx, ncx, nry, ncy) = (x.nrow, x.ncol, y.nrow, y.ncol);
    let mut z = Matrix::zeros(ncx, ncy);
    if nrx == 0 || ncx == 0 || nry == 0 || ncy == 0 { return Ok(z); }
    if may_have_nan_or_inf(&x.data) || (!sym && may_have_nan_or_inf(&y.data)) {
        for i in 0..ncx {
            for k in 0..ncy {
                let mut sum = 0.0f64;
                for j in 0..nrx { sum += x.data[j + i * nrx] * y.data[j + k * nry]; }
                z.data[i + k * ncx] = sum;
            }
        }
        return Ok(z);
    }
    if sym {
        dsyrk_ut(ncx, nrx, &x.data, nrx, &mut z.data, ncx);
        for i in 1..ncx { for j in 0..i { z.data[i + ncx * j] = z.data[j + ncx * i]; } }
    } else if ncy == 1 {
        dgemv_t(nrx, ncx, &x.data, nrx, &y.data, &mut z.data);
    } else if ncx == 1 {
        // x' Y computed as Y' x
        dgemv_t(nry, ncy, &y.data, nry, &x.data, &mut z.data);
    } else {
        dgemm_tn(ncx, ncy, nrx, &x.data, nrx, &y.data, nry, &mut z.data, ncx);
    }
    Ok(z)
}

/// C's `%g` (six significant digits), as glibc prints it.
pub fn format_g(x: f64) -> String {
    if x.is_nan() { return if x.is_sign_negative() { "-nan".into() } else { "nan".into() }; }
    if x.is_infinite() { return if x < 0.0 { "-inf".into() } else { "inf".into() }; }
    if x == 0.0 { return if x.is_sign_negative() { "-0".into() } else { "0".into() }; }
    let e = format!("{:.5e}", x);                    // d.ddddde[-]x, correctly rounded
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String {
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() }
    };
    if (-4..6).contains(&exp) {
        strip(&format!("{:.*}", (5 - exp) as usize, x))
    } else {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { "-" } else { "+" }, exp.abs())
    }
}

/// `solve(a, b)` with the default tolerance (`.Machine$double.eps`): the solution of
/// a X = b, or the message R stops with.
pub fn solve(a: &Matrix, b: &Matrix) -> Result<Matrix, String> { solve_tol(a, b, f64::EPSILON) }

/// `solve(a)`: the inverse, which R computes as `solve(a, diag(1, nrow(a)))`.
pub fn solve_inverse(a: &Matrix) -> Result<Matrix, String> { solve_tol(a, &Matrix::identity(a.nrow), f64::EPSILON) }

/// `solve(a, b, tol)`: dgesv, then, when the factors are finite and tol > 0, the reciprocal
/// condition number (dlange and dgecon, 1-norm) which must not be below `tol`.
pub fn solve_tol(a: &Matrix, b: &Matrix, tol: f64) -> Result<Matrix, String> {
    let n = a.nrow;
    if n == 0 { return Err("'a' is 0-diml".to_string()); }
    if a.ncol != n { return Err(format!("'a' ({} x {}) must be square", n, a.ncol)); }
    let p = b.ncol;
    if p == 0 { return Err("no right-hand side in 'b'".to_string()); }
    if b.nrow != n { return Err(format!("'b' ({} x {}) must be compatible with 'a' ({} x {})", b.nrow, p, n, n)); }
    let mut out = b.clone();
    let mut lu = a.data.clone();
    let mut ipiv = vec![0usize; n];
    let info = dgesv(n, p, &mut lu, n, &mut ipiv, &mut out.data, n);
    if info > 0 {
        return Err(format!("Lapack routine dgesv: system is exactly singular: U[{info},{info}] = 0"));
    }
    let ok = lu.iter().all(|v| v.is_finite());
    if ok && tol > 0.0 {
        let anorm = dlange_one(n, n, &a.data, n);
        let rcond = dgecon_one(n, &lu, n, anorm);
        if rcond < tol {
            return Err(format!("system is computationally singular: reciprocal condition number = {}", format_g(rcond)));
        }
    }
    Ok(out)
}

/// What `eigen` returns.
#[derive(Clone, Debug, PartialEq)]
pub struct Eigen {
    pub values: Vec<f64>,
    pub vectors: Matrix,
}

/// `eigen(x)` of a 1 x 1 matrix (which is symmetric): dsyevr returns the element as the
/// value and 1 as the vector. This is all MR-PRESSO needs with one exposure; a larger
/// matrix is not ported and is refused.
pub fn eigen_symmetric_1x1(x: &Matrix) -> Result<Eigen, String> {
    if x.nrow != 1 || x.ncol != 1 {
        return Err(format!("eigen of a {} x {} matrix is not ported (only 1 x 1)", x.nrow, x.ncol));
    }
    if !x.data[0].is_finite() { return Err("infinite or missing values in 'x'".to_string()); }
    Ok(Eigen { values: vec![x.data[0]], vectors: Matrix::new(1, 1, vec![1.0]) })
}

#[cfg(test)]
mod tests {
    use super::format_g;
    #[test]
    fn g_like_c() {
        assert_eq!(format_g(1.2345678e-17), "1.23457e-17");
        assert_eq!(format_g(0.0001), "0.0001");
        assert_eq!(format_g(0.00001), "1e-05");
        assert_eq!(format_g(123456.7), "123457");
        assert_eq!(format_g(1234567.0), "1.23457e+06");
        assert_eq!(format_g(0.5), "0.5");
        assert_eq!(format_g(1e-300), "1e-300");
        assert_eq!(format_g(999999.5), "1e+06");
        assert_eq!(format_g(0.0), "0");
    }
}
