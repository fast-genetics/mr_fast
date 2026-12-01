// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The loops of the reference BLAS 3.12.0 (the library R is linked to on the pinned platform),
//! in their order: ddot, daxpy, dscal, dnrm2, dasum, idamax, dgemv, dgemm, dsyrk, dtrsm,
//! dtrsv, dtrmv. Follows the reference BLAS of LAPACK (BLAS/SRC/*.f, dnrm2.f90), read in the copy
//! that R 4.3.3 ships (src/extra/blas/blas.f, blas2.f90). R's copy differs from the
//! reference in one respect that was checked against the installed library: R removed the
//! tests that skip a zero multiplier; the reference library has them in dtrsm and dtrsv (not
//! in dgemm, dgemv and dsyrk) and in dtrmv, and so has this file. All increments are 1.
//!
//! A matrix argument is a slice that starts at the element (1,1) of the Fortran argument,
//! with its leading dimension: element (i, j), counted from 0, is `a[i + j * lda]`.

/// ddot: the reference unrolls by five but adds the terms from left to right, which is the
/// plain sequential sum.
pub fn ddot(n: usize, x: &[f64], y: &[f64]) -> f64 {
    let mut t = 0.0f64;
    for i in 0..n { t += x[i] * y[i]; }
    t
}

/// daxpy: y := y + a x. Nothing is done when a is zero.
pub fn daxpy(n: usize, a: f64, x: &[f64], y: &mut [f64]) {
    if n == 0 || a == 0.0 { return; }
    for i in 0..n { y[i] += a * x[i]; }
}

/// dscal: x := a x.
pub fn dscal(n: usize, a: f64, x: &mut [f64]) {
    for v in x[..n].iter_mut() { *v = a * *v; }
}

/// dnrm2 of BLAS 3.10 and later (Blue's algorithm with the constants of Anderson's
/// la_constants): three accumulators for big, medium and small numbers.
pub fn dnrm2(n: usize, x: &[f64]) -> f64 {
    if n == 0 { return 0.0; }
    let tsml = f64::from_bits(((1023 - 511) as u64) << 52);     // 2^-511
    let tbig = f64::from_bits(((1023 + 486) as u64) << 52);     // 2^486
    let ssml = f64::from_bits(((1023 + 537) as u64) << 52);     // 2^537
    let sbig = f64::from_bits(((1023 - 538) as u64) << 52);     // 2^-538
    let maxn = f64::MAX;
    let mut notbig = true;
    let (mut asml, mut amed, mut abig) = (0.0f64, 0.0f64, 0.0f64);
    for &v in &x[..n] {
        let ax = v.abs();
        if ax > tbig {
            let t = ax * sbig;
            abig += t * t;
            notbig = false;
        } else if ax < tsml {
            if notbig { let t = ax * ssml; asml += t * t; }
        } else {
            amed += ax * ax;
        }
    }
    let (scl, sumsq);
    if abig > 0.0 {
        if amed > 0.0 || amed > maxn || amed.is_nan() {
            abig += (amed * sbig) * sbig;
        }
        scl = 1.0 / sbig;
        sumsq = abig;
    } else if asml > 0.0 {
        if amed > 0.0 || amed > maxn || amed.is_nan() {
            let amed = amed.sqrt();
            let asml = asml.sqrt() / ssml;
            let (ymin, ymax) = if asml > amed { (amed, asml) } else { (asml, amed) };
            scl = 1.0;
            let r = ymin / ymax;
            sumsq = (ymax * ymax) * (1.0 + r * r);
        } else {
            scl = 1.0 / ssml;
            sumsq = asml;
        }
    } else {
        scl = 1.0;
        sumsq = amed;
    }
    scl * sumsq.sqrt()
}

/// dasum: unrolled by six in the reference, the terms added from left to right.
pub fn dasum(n: usize, x: &[f64]) -> f64 {
    let mut t = 0.0f64;
    for &v in &x[..n] { t += v.abs(); }
    t
}

/// idamax: the index (from 1, as in Fortran; 0 for an empty vector) of the first element of
/// largest absolute value. A NaN never wins the comparison.
pub fn idamax(n: usize, x: &[f64]) -> usize {
    if n < 1 { return 0; }
    let mut imax = 1;
    let mut dmax = x[0].abs();
    for i in 1..n {
        if x[i].abs() > dmax { imax = i + 1; dmax = x[i].abs(); }
    }
    imax
}

/// dgemv, TRANS = 'N', alpha = 1, beta = 0: y := A x for the m x n matrix A.
pub fn dgemv_n(m: usize, n: usize, a: &[f64], lda: usize, x: &[f64], y: &mut [f64]) {
    for v in y[..m].iter_mut() { *v = 0.0; }
    for j in 0..n {
        let temp = 1.0 * x[j];
        let col = &a[j * lda..j * lda + m];
        for i in 0..m { y[i] += temp * col[i]; }
    }
}

/// dgemv, TRANS = 'T', alpha = 1, beta = 0: y := A' x for the m x n matrix A.
pub fn dgemv_t(m: usize, n: usize, a: &[f64], lda: usize, x: &[f64], y: &mut [f64]) {
    for v in y[..n].iter_mut() { *v = 0.0; }
    for j in 0..n {
        let col = &a[j * lda..j * lda + m];
        let mut temp = 0.0f64;
        for i in 0..m { temp += col[i] * x[i]; }
        y[j] += 1.0 * temp;
    }
}

/// One column of dgemm('N','N') with beta = 1: c := c + alpha A b, where A is m x k, b has k
/// elements and c has m. dgemm treats the columns of C one after the other in exactly this way.
#[inline]
pub fn dgemm_nn_col(m: usize, k: usize, alpha: f64, a: &[f64], lda: usize, b: &[f64], c: &mut [f64]) {
    for l in 0..k {
        let temp = alpha * b[l];
        let col = &a[l * lda..l * lda + m];
        for i in 0..m { c[i] += temp * col[i]; }
    }
}

/// dgemm('N','N'), alpha = 1, beta = 0: C := A B with A m x k, B k x n.
pub fn dgemm_nn(m: usize, n: usize, k: usize, a: &[f64], lda: usize, b: &[f64], ldb: usize, c: &mut [f64], ldc: usize) {
    for j in 0..n {
        let cj = &mut c[j * ldc..j * ldc + m];
        for v in cj.iter_mut() { *v = 0.0; }
        dgemm_nn_col(m, k, 1.0, a, lda, &b[j * ldb..j * ldb + k], cj);
    }
}

/// dgemm('T','N'), alpha = 1, beta = 0: C := A' B with A k x m, B k x n.
pub fn dgemm_tn(m: usize, n: usize, k: usize, a: &[f64], lda: usize, b: &[f64], ldb: usize, c: &mut [f64], ldc: usize) {
    for j in 0..n {
        for i in 0..m {
            let mut temp = 0.0f64;
            for l in 0..k { temp += a[l + i * lda] * b[l + j * ldb]; }
            c[i + j * ldc] = 1.0 * temp;
        }
    }
}

/// dsyrk('U','T'), alpha = 1, beta = 0: the upper triangle of C := A' A with A k x n. The
/// lower triangle of C is not touched.
pub fn dsyrk_ut(n: usize, k: usize, a: &[f64], lda: usize, c: &mut [f64], ldc: usize) {
    for j in 0..n {
        for i in 0..=j {
            let mut temp = 0.0f64;
            for l in 0..k { temp += a[l + i * lda] * a[l + j * lda]; }
            c[i + j * ldc] = 1.0 * temp;
        }
    }
}

/// dtrsm('L', uplo, 'N', diag) with alpha = 1: B := inv(A) B for the triangular m x m matrix
/// A and the m x n matrix B. A zero in B skips its column of updates, as in the reference.
pub fn dtrsm_left_notrans(upper: bool, unit: bool, m: usize, n: usize, a: &[f64], lda: usize, b: &mut [f64], ldb: usize) {
    if m == 0 || n == 0 { return; }
    for j in 0..n {
        let bj = &mut b[j * ldb..j * ldb + m];
        if upper {
            for k in (0..m).rev() {
                if bj[k] != 0.0 {
                    if !unit { bj[k] /= a[k + k * lda]; }
                    let t = bj[k];
                    for i in 0..k { bj[i] -= t * a[i + k * lda]; }
                }
            }
        } else {
            for k in 0..m {
                if bj[k] != 0.0 {
                    if !unit { bj[k] /= a[k + k * lda]; }
                    let t = bj[k];
                    for i in k + 1..m { bj[i] -= t * a[i + k * lda]; }
                }
            }
        }
    }
}

/// dtrsv: x := inv(A) x or inv(A') x for the triangular n x n matrix A.
pub fn dtrsv(upper: bool, trans: bool, unit: bool, n: usize, a: &[f64], lda: usize, x: &mut [f64]) {
    if n == 0 { return; }
    if !trans {
        if upper {
            for j in (0..n).rev() {
                if x[j] != 0.0 {
                    if !unit { x[j] /= a[j + j * lda]; }
                    let temp = x[j];
                    for i in (0..j).rev() { x[i] -= temp * a[i + j * lda]; }
                }
            }
        } else {
            for j in 0..n {
                if x[j] != 0.0 {
                    if !unit { x[j] /= a[j + j * lda]; }
                    let temp = x[j];
                    for i in j + 1..n { x[i] -= temp * a[i + j * lda]; }
                }
            }
        }
    } else if upper {
        for j in 0..n {
            let mut temp = x[j];
            for i in 0..j { temp -= a[i + j * lda] * x[i]; }
            if !unit { temp /= a[j + j * lda]; }
            x[j] = temp;
        }
    } else {
        for j in (0..n).rev() {
            let mut temp = x[j];
            for i in (j + 1..n).rev() { temp -= a[i + j * lda] * x[i]; }
            if !unit { temp /= a[j + j * lda]; }
            x[j] = temp;
        }
    }
}

/// dtrmv('U','N','N'): x := A x for the upper triangular n x n matrix A. A zero in x skips
/// its column, as in the reference.
pub fn dtrmv_upper_notrans_nonunit(n: usize, a: &[f64], lda: usize, x: &mut [f64]) {
    for j in 0..n {
        if x[j] != 0.0 {
            let temp = x[j];
            for i in 0..j { x[i] += temp * a[i + j * lda]; }
            x[j] *= a[j + j * lda];
        }
    }
}
