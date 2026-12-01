// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The LAPACK routines behind R's `solve`: dgesv (dgetrf, dgetrf2, dlaswp, dgetrs), and the
//! reciprocal condition number R computes afterwards (dlange, dgecon, dlacn2, dlatrs, drscl);
//! and dpotri (dtrti2, dlauu2) behind `chol2inv`, which `summary.lm` calls.
//! Follows LAPACK (SRC/dgesv.f, dgetrf.f, dgetrf2.f, dgetrs.f, dlaswp.f, dlange.f, dgecon.f,
//! dlacn2.f, dlatrs.f, drscl.f, dlabad.f, dpotri.f, dtrtri.f, dtrti2.f, dlauum.f, dlauu2.f,
//! INSTALL/dlamch.f), read in the copy that R 4.3.3
//! ships (src/modules/lapack/dlapack.f, version 3.11.0) and verified against the installed
//! library 3.12.0. Pivot indices are kept as Fortran keeps them, counted from 1.
//!
//! A matrix argument is a slice that starts at the element (1,1) of the Fortran argument,
//! with its leading dimension: element (i, j), counted from 0, is `a[i + j * lda]`.
use super::blas::{dasum, daxpy, ddot, dgemm_nn_col, dscal, dtrmv_upper_notrans_nonunit, dtrsm_left_notrans, dtrsv, idamax};

/// dlamch('S'): the safe minimum, the smallest normal double (1/DBL_MAX is smaller).
pub const SAFE_MIN: f64 = f64::MIN_POSITIVE;
/// dlamch('P'): eps * base = 2^-52.
pub const PRECISION: f64 = f64::EPSILON;
/// dlamch('O'): the overflow threshold.
pub const OVERFLOW: f64 = f64::MAX;
/// ilaenv(1, 'DGETRF', ...): the block size of the LU factorisation.
const NB_DGETRF: usize = 64;

/// dlaswp with INCX = 1: the row interchanges ipiv(k1..k2) applied to n columns of A.
pub fn dlaswp(n: usize, a: &mut [f64], lda: usize, k1: usize, k2: usize, ipiv: &[usize]) {
    for i in k1..=k2 {
        let ip = ipiv[i - 1];
        if ip != i {
            for k in 0..n { a.swap(i - 1 + k * lda, ip - 1 + k * lda); }
        }
    }
}

/// dgetrf2: the recursive LU factorisation with partial pivoting of an m x n matrix.
/// Returns info: 0, or the index (from 1) of the first zero pivot.
pub fn dgetrf2(m: usize, n: usize, a: &mut [f64], lda: usize, ipiv: &mut [usize]) -> usize {
    let mut info = 0;
    if m == 0 || n == 0 { return 0; }
    if m == 1 {
        ipiv[0] = 1;
        if a[0] == 0.0 { info = 1; }
    } else if n == 1 {
        let i = idamax(m, a);
        ipiv[0] = i;
        if a[i - 1] != 0.0 {
            if i != 1 { a.swap(0, i - 1); }
            if a[0].abs() >= SAFE_MIN {
                let r = 1.0 / a[0];
                dscal(m - 1, r, &mut a[1..m]);
            } else {
                let d = a[0];
                for v in a[1..m].iter_mut() { *v /= d; }
            }
        } else {
            info = 1;
        }
    } else {
        let mn = m.min(n);
        let n1 = mn / 2;
        let n2 = n - n1;
        //        [ A11 ]
        // factor [ --- ]
        //        [ A21 ]
        let iinfo = dgetrf2(m, n1, a, lda, ipiv);
        if info == 0 && iinfo > 0 { info = iinfo; }
        // apply the pivots to [A12; A22]
        dlaswp(n2, &mut a[n1 * lda..], lda, 1, n1, ipiv);
        {
            let (left, right) = a.split_at_mut(n1 * lda);
            // A12 := inv(L11) A12
            dtrsm_left_notrans(false, true, n1, n2, left, lda, right, lda);
            // A22 := A22 - A21 A12, column by column as dgemm does
            for j in 0..n2 {
                let col = &mut right[j * lda..j * lda + m];
                let (b, c) = col.split_at_mut(n1);
                dgemm_nn_col(m - n1, n1, -1.0, &left[n1..], lda, b, c);
            }
        }
        let iinfo = dgetrf2(m - n1, n2, &mut a[n1 + n1 * lda..], lda, &mut ipiv[n1..]);
        if info == 0 && iinfo > 0 { info = iinfo + n1; }
        for p in ipiv[n1..mn].iter_mut() { *p += n1; }
        dlaswp(n1, a, lda, n1 + 1, mn, ipiv);
    }
    info
}

/// dgetrf: LU factorisation, blocked (block size 64) when the matrix is larger than a block.
pub fn dgetrf(m: usize, n: usize, a: &mut [f64], lda: usize, ipiv: &mut [usize]) -> usize {
    if m == 0 || n == 0 { return 0; }
    let mn = m.min(n);
    let nb = NB_DGETRF;
    if nb <= 1 || nb >= mn { return dgetrf2(m, n, a, lda, ipiv); }
    let mut info = 0;
    let mut j = 1;                                   // counted from 1, as in the Fortran
    while j <= mn {
        let jb = (mn - j + 1).min(nb);
        let iinfo = dgetrf2(m - j + 1, jb, &mut a[(j - 1) + (j - 1) * lda..], lda, &mut ipiv[j - 1..]);
        if info == 0 && iinfo > 0 { info = iinfo + j - 1; }
        for i in j..=m.min(j + jb - 1) { ipiv[i - 1] += j - 1; }
        dlaswp(j - 1, a, lda, j, j + jb - 1, ipiv);
        if j + jb <= n {
            let nrest = n - j - jb + 1;
            dlaswp(nrest, &mut a[(j + jb - 1) * lda..], lda, j, j + jb - 1, ipiv);
            let (left, right) = a.split_at_mut((j + jb - 1) * lda);
            dtrsm_left_notrans(false, true, jb, nrest, &left[(j - 1) + (j - 1) * lda..], lda, &mut right[j - 1..], lda);
            if j + jb <= m {
                for c in 0..nrest {
                    let col = &mut right[c * lda..c * lda + m];
                    let (top, bottom) = col.split_at_mut(j + jb - 1);
                    dgemm_nn_col(m - j - jb + 1, jb, -1.0, &left[(j + jb - 1) + (j - 1) * lda..], lda, &top[j - 1..], bottom);
                }
            }
        }
        j += nb;
    }
    info
}

/// dgetrs('N'): solves A X = B with the factors of dgetrf.
pub fn dgetrs(n: usize, nrhs: usize, a: &[f64], lda: usize, ipiv: &[usize], b: &mut [f64], ldb: usize) {
    if n == 0 || nrhs == 0 { return; }
    dlaswp(nrhs, b, ldb, 1, n, ipiv);
    dtrsm_left_notrans(false, true, n, nrhs, a, lda, b, ldb);
    dtrsm_left_notrans(true, false, n, nrhs, a, lda, b, ldb);
}

/// dgesv: A is overwritten by its factors, B by the solution unless a pivot is exactly zero
/// (info > 0), in which case B is left as it was.
pub fn dgesv(n: usize, nrhs: usize, a: &mut [f64], lda: usize, ipiv: &mut [usize], b: &mut [f64], ldb: usize) -> usize {
    let info = dgetrf(n, n, a, lda, ipiv);
    if info == 0 { dgetrs(n, nrhs, a, lda, ipiv, b, ldb); }
    info
}

/// dlange('1'): the largest column sum of absolute values. A NaN sum replaces the value.
pub fn dlange_one(m: usize, n: usize, a: &[f64], lda: usize) -> f64 {
    if m.min(n) == 0 { return 0.0; }
    let mut value = 0.0f64;
    for j in 0..n {
        let mut sum = 0.0f64;
        for i in 0..m { sum += a[i + j * lda].abs(); }
        if value < sum || sum.is_nan() { value = sum; }
    }
    value
}

/// dlange('M') of one column: the largest absolute value.
fn dlange_max(x: &[f64]) -> f64 {
    let mut value = 0.0f64;
    for &v in x { let t = v.abs(); if value < t || t.is_nan() { value = t; } }
    value
}

/// The state dlacn2 keeps between its calls (reverse communication).
struct Dlacn2 { kase: i32, isave: [usize; 3], est: f64 }

/// dlacn2: one step of Higham's estimator of the 1-norm of a matrix. `x` holds the vector to
/// multiply (by the matrix when kase is 1, by its transpose when 2) on return.
fn dlacn2(n: usize, v: &mut [f64], x: &mut [f64], isgn: &mut [i32], st: &mut Dlacn2) {
    const ITMAX: usize = 5;
    let sign = |t: f64| if t >= 0.0 { 1.0 } else { -1.0 };
    if st.kase == 0 {
        for i in 0..n { x[i] = 1.0 / n as f64; }
        st.kase = 1;
        st.isave[0] = 1;
        return;
    }
    // the labels of the Fortran: 20, 40, 70, 110, 140 for isave(1) = 1..5; 50 and 120 are
    // reached from several of them
    let mut goto50 = false;
    let mut goto120 = false;
    match st.isave[0] {
        1 => {
            if n == 1 {
                v[0] = x[0];
                st.est = v[0].abs();
                st.kase = 0;
                return;
            }
            st.est = dasum(n, x);
            for i in 0..n { x[i] = sign(x[i]); isgn[i] = x[i] as i32; }
            st.kase = 2;
            st.isave[0] = 2;
            return;
        }
        2 => {
            st.isave[1] = idamax(n, x);
            st.isave[2] = 2;
            goto50 = true;
        }
        3 => {
            v[..n].copy_from_slice(&x[..n]);
            let estold = st.est;
            st.est = dasum(n, v);
            let mut changed = false;
            for i in 0..n {
                if sign(x[i]) as i32 != isgn[i] { changed = true; break; }
            }
            // repeated sign vector detected, hence algorithm has converged: 120.
            // otherwise test for cycling (90)
            if !changed || st.est <= estold {
                goto120 = true;
            } else {
                for i in 0..n { x[i] = sign(x[i]); isgn[i] = x[i] as i32; }
                st.kase = 2;
                st.isave[0] = 4;
                return;
            }
        }
        4 => {
            let jlast = st.isave[1];
            st.isave[1] = idamax(n, x);
            if x[jlast - 1] != x[st.isave[1] - 1].abs() && st.isave[2] < ITMAX {
                st.isave[2] += 1;
                goto50 = true;
            } else {
                goto120 = true;
            }
        }
        _ => {
            let temp = 2.0 * (dasum(n, x) / (3 * n) as f64);
            if temp > st.est {
                v[..n].copy_from_slice(&x[..n]);
                st.est = temp;
            }
            st.kase = 0;
            return;
        }
    }
    if goto50 {
        for i in 0..n { x[i] = 0.0; }
        x[st.isave[1] - 1] = 1.0;
        st.kase = 1;
        st.isave[0] = 3;
        return;
    }
    debug_assert!(goto120);
    let mut altsgn = 1.0f64;
    for i in 0..n {
        x[i] = altsgn * (1.0 + i as f64 / (n - 1) as f64);
        altsgn = -altsgn;
    }
    st.kase = 1;
    st.isave[0] = 5;
}

/// drscl: x := x / sa, done in steps so that the reciprocal neither overflows nor underflows.
/// (dlabad changes nothing on IEEE doubles.)
pub fn drscl(n: usize, sa: f64, x: &mut [f64]) {
    if n == 0 { return; }
    let smlnum = SAFE_MIN;
    let bignum = 1.0 / smlnum;
    let mut cden = sa;
    let mut cnum = 1.0f64;
    loop {
        let cden1 = cden * smlnum;
        let cnum1 = cnum / bignum;
        let (mul, done);
        if cden1.abs() > cnum.abs() && cnum != 0.0 {
            mul = smlnum; done = false; cden = cden1;
        } else if cnum1.abs() > cden.abs() {
            mul = bignum; done = false; cnum = cnum1;
        } else {
            mul = cnum / cden; done = true;
        }
        dscal(n, mul, x);
        if done { break; }
    }
}

/// dlatrs: solves the triangular system A x = s b or A' x = s b with the scale s chosen so
/// that x does not overflow. `normin` says that `cnorm` already holds the norms of the
/// off-diagonal parts of the columns. Returns the scale.
#[allow(clippy::too_many_arguments)]
pub fn dlatrs(upper: bool, notran: bool, nounit: bool, normin: bool, n: usize, a: &[f64], lda: usize, x: &mut [f64], cnorm: &mut [f64]) -> f64 {
    const HALF: f64 = 0.5;
    let mut scale = 1.0f64;
    if n == 0 { return scale; }
    // machine dependent parameters to control overflow
    let smlnum = SAFE_MIN / PRECISION;
    let bignum = 1.0 / smlnum;
    if !normin {
        // the 1-norm of each column, not including the diagonal
        if upper {
            for j in 0..n { cnorm[j] = dasum(j, &a[j * lda..]); }
        } else {
            for j in 0..n - 1 { cnorm[j] = dasum(n - j - 1, &a[j + 1 + j * lda..]); }
            cnorm[n - 1] = 0.0;
        }
    }
    // scale the column norms by tscal if the maximum element in cnorm is greater than bignum
    let imax = idamax(n, cnorm);
    let mut tmax = cnorm[imax - 1];
    let tscal;
    if tmax <= bignum {
        tscal = 1.0;
    } else if tmax <= OVERFLOW {
        // avoid NaN generation if entries in cnorm exceed the overflow threshold:
        // case 1, all entries in cnorm are valid floating-point numbers
        tscal = 1.0 / (smlnum * tmax);
        dscal(n, tscal, cnorm);
    } else {
        // case 2: at least one column norm of A cannot be represented as a floating-point
        // number. Find the offdiagonal entry of largest magnitude.
        tmax = 0.0;
        if upper {
            for j in 1..n { tmax = dlange_max(&a[j * lda..j * lda + j]).max(tmax); }
        } else {
            for j in 0..n - 1 { tmax = dlange_max(&a[j + 1 + j * lda..n + j * lda]).max(tmax); }
        }
        if tmax <= OVERFLOW {
            tscal = 1.0 / (smlnum * tmax);
            for j in 0..n {
                if cnorm[j] <= OVERFLOW {
                    cnorm[j] *= tscal;
                } else {
                    // recompute the 1-norm without introducing Infinity in the summation
                    cnorm[j] = 0.0;
                    if upper {
                        for i in 0..j { cnorm[j] += tscal * a[i + j * lda].abs(); }
                    } else {
                        for i in j + 1..n { cnorm[j] += tscal * a[i + j * lda].abs(); }
                    }
                }
            }
        } else {
            // at least one entry of A is not a valid floating-point entry: rely on dtrsv
            dtrsv(upper, !notran, !nounit, n, a, lda, x);
            return scale;
        }
    }
    // the bound on the solution vector if the level 2 BLAS routine dtrsv can be used
    let j0 = idamax(n, x);
    let mut xmax = x[j0 - 1].abs();
    let mut xbnd = xmax;
    let mut grow;
    // the order in which the columns are visited
    let forward = if notran { !upper } else { upper };
    let order: Vec<usize> = if forward { (0..n).collect() } else { (0..n).rev().collect() };
    if notran {
        // bound on the element growth when solving A x = b
        if tscal != 1.0 {
            grow = 0.0;
        } else if nounit {
            // A is non-unit triangular. G(0) = 1 / max{x(i)}
            grow = 1.0 / xbnd.max(smlnum);
            xbnd = grow;
            let mut early = false;
            for &j in &order {
                if grow <= smlnum { early = true; break; }
                // M(j) = G(j-1) / abs(A(j,j))
                let tjj = a[j + j * lda].abs();
                xbnd = xbnd.min(1.0f64.min(tjj) * grow);
                if tjj + cnorm[j] >= smlnum {
                    grow *= tjj / (tjj + cnorm[j]);
                } else {
                    grow = 0.0;
                }
            }
            if !early { grow = xbnd; }
        } else {
            // A is unit triangular
            grow = 1.0f64.min(1.0 / xbnd.max(smlnum));
            for &j in &order {
                if grow <= smlnum { break; }
                grow *= 1.0 / (1.0 + cnorm[j]);
            }
        }
    } else {
        // bound on the element growth when solving A' x = b
        if tscal != 1.0 {
            grow = 0.0;
        } else if nounit {
            grow = 1.0 / xbnd.max(smlnum);
            xbnd = grow;
            let mut early = false;
            for &j in &order {
                if grow <= smlnum { early = true; break; }
                let xj = 1.0 + cnorm[j];
                grow = grow.min(xbnd / xj);
                let tjj = a[j + j * lda].abs();
                if xj > tjj { xbnd *= tjj / xj; }
            }
            if !early { grow = grow.min(xbnd); }
        } else {
            grow = 1.0f64.min(1.0 / xbnd.max(smlnum));
            for &j in &order {
                if grow <= smlnum { break; }
                let xj = 1.0 + cnorm[j];
                grow /= xj;
            }
        }
    }
    if grow * tscal > smlnum {
        // the bound on elements of x is not too small: use the level 2 BLAS solve
        dtrsv(upper, !notran, !nounit, n, a, lda, x);
    } else {
        // use a level 1 BLAS solve, scaling intermediate results
        if xmax > bignum {
            scale = bignum / xmax;
            dscal(n, scale, x);
            xmax = bignum;
        }
        if notran {
            // solve A x = b
            for &j in &order {
                // x(j) := b(j) / A(j,j), scaling x if necessary
                let mut xj = x[j].abs();
                let mut skip = false;
                let mut tjjs = tscal;
                if nounit {
                    tjjs = a[j + j * lda] * tscal;
                } else if tscal == 1.0 {
                    skip = true;
                }
                if !skip {
                    let tjj = tjjs.abs();
                    if tjj > smlnum {
                        // abs(A(j,j)) > smlnum
                        if tjj < 1.0 && xj > tjj * bignum {
                            // scale x by 1/b(j)
                            let rec = 1.0 / xj;
                            dscal(n, rec, x);
                            scale *= rec;
                            xmax *= rec;
                        }
                        x[j] /= tjjs;
                        xj = x[j].abs();
                    } else if tjj > 0.0 {
                        // 0 < abs(A(j,j)) <= smlnum
                        if xj > tjj * bignum {
                            // scale x by (1/abs(x(j)))*abs(A(j,j))*bignum to avoid overflow
                            // when dividing by A(j,j)
                            let mut rec = (tjj * bignum) / xj;
                            if cnorm[j] > 1.0 {
                                // scale by 1/cnorm(j) to avoid overflow when multiplying
                                // x(j) times column j
                                rec /= cnorm[j];
                            }
                            dscal(n, rec, x);
                            scale *= rec;
                            xmax *= rec;
                        }
                        x[j] /= tjjs;
                        xj = x[j].abs();
                    } else {
                        // A(j,j) = 0: set x(1:n) = 0, x(j) = 1, and scale = 0, and compute
                        // a solution to A x = 0
                        for v in x[..n].iter_mut() { *v = 0.0; }
                        x[j] = 1.0;
                        xj = 1.0;
                        scale = 0.0;
                        xmax = 0.0;
                    }
                }
                // scale x if necessary to avoid overflow when adding a multiple of column j
                if xj > 1.0 {
                    let mut rec = 1.0 / xj;
                    if cnorm[j] > (bignum - xmax) * rec {
                        // scale x by 1/(2*abs(x(j)))
                        rec *= HALF;
                        dscal(n, rec, x);
                        scale *= rec;
                    }
                } else if xj * cnorm[j] > bignum - xmax {
                    // scale x by 1/2
                    dscal(n, HALF, x);
                    scale *= HALF;
                }
                if upper {
                    if j > 0 {
                        // x(1:j-1) := x(1:j-1) - x(j) * A(1:j-1,j)
                        let t = -x[j] * tscal;
                        daxpy(j, t, &a[j * lda..], x);
                        let i = idamax(j, x);
                        xmax = x[i - 1].abs();
                    }
                } else if j < n - 1 {
                    // x(j+1:n) := x(j+1:n) - x(j) * A(j+1:n,j)
                    let t = -x[j] * tscal;
                    daxpy(n - j - 1, t, &a[j + 1 + j * lda..], &mut x[j + 1..]);
                    let i = j + idamax(n - j - 1, &x[j + 1..]);
                    xmax = x[i].abs();
                }
            }
        } else {
            // solve A' x = b
            for &j in &order {
                // x(j) := b(j) - sum A(k,j) x(k), k <> j
                let mut xj = x[j].abs();
                let mut uscal = tscal;
                let mut rec = 1.0 / xmax.max(1.0);
                let mut tjjs = 0.0f64;
                if cnorm[j] > (bignum - xj) * rec {
                    // if x(j) could overflow, scale x by 1/(2*xmax)
                    rec *= HALF;
                    tjjs = if nounit { a[j + j * lda] * tscal } else { tscal };
                    let tjj = tjjs.abs();
                    if tjj > 1.0 {
                        // divide by A(j,j) when scaling x if A(j,j) > 1
                        rec = 1.0f64.min(rec * tjj);
                        uscal /= tjjs;
                    }
                    if rec < 1.0 {
                        dscal(n, rec, x);
                        scale *= rec;
                        xmax *= rec;
                    }
                }
                let mut sumj = 0.0f64;
                if uscal == 1.0 {
                    // if the scaling needed for A in the dot product is 1, call ddot
                    if upper {
                        sumj = ddot(j, &a[j * lda..], x);
                    } else if j < n - 1 {
                        sumj = ddot(n - j - 1, &a[j + 1 + j * lda..], &x[j + 1..]);
                    }
                } else {
                    // otherwise, use in-line code for the dot product
                    if upper {
                        for i in 0..j { sumj += (a[i + j * lda] * uscal) * x[i]; }
                    } else if j < n - 1 {
                        for i in j + 1..n { sumj += (a[i + j * lda] * uscal) * x[i]; }
                    }
                }
                if uscal == tscal {
                    // compute x(j) := (x(j) - sumj) / A(j,j) if 1/A(j,j) was not used to
                    // scale the dot product
                    x[j] -= sumj;
                    xj = x[j].abs();
                    let mut skip = false;
                    if nounit {
                        tjjs = a[j + j * lda] * tscal;
                    } else {
                        tjjs = tscal;
                        if tscal == 1.0 { skip = true; }
                    }
                    if !skip {
                        // compute x(j) = x(j) / A(j,j), scaling if necessary
                        let tjj = tjjs.abs();
                        if tjj > smlnum {
                            if tjj < 1.0 && xj > tjj * bignum {
                                let rec = 1.0 / xj;
                                dscal(n, rec, x);
                                scale *= rec;
                                xmax *= rec;
                            }
                            x[j] /= tjjs;
                        } else if tjj > 0.0 {
                            if xj > tjj * bignum {
                                let rec = (tjj * bignum) / xj;
                                dscal(n, rec, x);
                                scale *= rec;
                                xmax *= rec;
                            }
                            x[j] /= tjjs;
                        } else {
                            for v in x[..n].iter_mut() { *v = 0.0; }
                            x[j] = 1.0;
                            scale = 0.0;
                            xmax = 0.0;
                        }
                    }
                } else {
                    // compute x(j) := x(j) / A(j,j) - sumj if the dot product has already
                    // been divided by 1/A(j,j)
                    x[j] = x[j] / tjjs - sumj;
                }
                xmax = xmax.max(x[j].abs());
            }
        }
        scale /= tscal;
    }
    // scale the column norms by 1/tscal for return
    if tscal != 1.0 { dscal(n, 1.0 / tscal, cnorm); }
    scale
}

/// dgecon('1'): the estimate of the reciprocal condition number in the 1-norm of the matrix
/// whose LU factors (of dgetrf) are in `a`, given its 1-norm `anorm`.
pub fn dgecon_one(n: usize, a: &[f64], lda: usize, anorm: f64) -> f64 {
    let mut rcond = 0.0f64;
    if n == 0 { return 1.0; }
    if anorm == 0.0 { return rcond; }
    let smlnum = SAFE_MIN;
    let mut x = vec![0.0f64; n];         // work(1:n)
    let mut v = vec![0.0f64; n];         // work(n+1:2n)
    let mut cnorm_l = vec![0.0f64; n];   // work(2n+1:3n)
    let mut cnorm_u = vec![0.0f64; n];   // work(3n+1:4n)
    let mut isgn = vec![0i32; n];
    let mut st = Dlacn2 { kase: 0, isave: [0; 3], est: 0.0 };
    let mut normin = false;
    loop {
        dlacn2(n, &mut v, &mut x, &mut isgn, &mut st);
        if st.kase == 0 { break; }
        let (sl, su);
        if st.kase == 1 {
            // multiply by inv(L), then by inv(U)
            sl = dlatrs(false, true, false, normin, n, a, lda, &mut x, &mut cnorm_l);
            su = dlatrs(true, true, true, normin, n, a, lda, &mut x, &mut cnorm_u);
        } else {
            // multiply by inv(U'), then by inv(L')
            su = dlatrs(true, false, true, normin, n, a, lda, &mut x, &mut cnorm_u);
            sl = dlatrs(false, false, false, normin, n, a, lda, &mut x, &mut cnorm_l);
        }
        // divide x by 1/(sl*su) if doing so will not cause overflow
        let scale = sl * su;
        normin = true;
        if scale != 1.0 {
            let ix = idamax(n, &x);
            if scale < x[ix - 1].abs() * smlnum || scale == 0.0 { return rcond; }
            drscl(n, scale, &mut x);
        }
    }
    let ainvnm = st.est;
    if ainvnm != 0.0 { rcond = (1.0 / ainvnm) / anorm; }
    rcond
}

/// ilaenv(1, 'DTRTRI' or 'DLAUUM', ...): above this order LAPACK uses blocked code, which is
/// not ported.
pub const DPOTRI_UNBLOCKED_MAX: usize = 64;

/// dpotri('U') for an order of at most 64 (the unblocked dtrti2 and dlauu2): the upper
/// triangle of A, which holds the factor R of A = R'R, is overwritten by the upper triangle
/// of inv(R'R). Returns info: 0, or the index (from 1) of a zero on the diagonal of R.
pub fn dpotri_upper(n: usize, a: &mut [f64], lda: usize) -> usize {
    assert!(n <= DPOTRI_UNBLOCKED_MAX, "dpotri: the blocked code for an order above 64 is not ported");
    if n == 0 { return 0; }
    // dtrtri: check for singularity
    for i in 0..n { if a[i + i * lda] == 0.0 { return i + 1; } }
    // dtrti2('U','N'): the inverse of the upper triangular matrix
    for j in 0..n {
        a[j + j * lda] = 1.0 / a[j + j * lda];
        let ajj = -a[j + j * lda];
        // the elements 1:j-1 of the j-th column
        let (head, tail) = a.split_at_mut(j * lda);
        dtrmv_upper_notrans_nonunit(j, head, lda, &mut tail[..j]);
        dscal(j, ajj, &mut tail[..j]);
    }
    // dlauu2('U'): the product U U'
    for i in 0..n {
        let aii = a[i + i * lda];
        if i < n - 1 {
            // A(i,i) = ddot of the row i from column i on with itself
            let mut d = 0.0f64;
            for c in i..n { d += a[i + c * lda] * a[i + c * lda]; }
            a[i + i * lda] = d;
            // dgemv('N', i-1, n-i, 1, A(1,i+1), A(i,i+1) by rows, aii, A(1,i)):
            // y := aii y, then y := y + x(j) A(.,j) for the columns j after i
            if i > 0 {
                if aii == 0.0 { for r in 0..i { a[r + i * lda] = 0.0; } }
                else if aii != 1.0 { for r in 0..i { a[r + i * lda] = aii * a[r + i * lda]; } }
                for c in i + 1..n {
                    let temp = 1.0 * a[i + c * lda];
                    for r in 0..i { a[r + i * lda] += temp * a[r + c * lda]; }
                }
            }
        } else {
            for r in 0..=i { a[r + i * lda] = aii * a[r + i * lda]; }
        }
    }
    0
}
