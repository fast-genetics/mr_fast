// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `fft` of a vector (R: src/library/stats/src/fft.c, `fft_factor`, `fft_work`, `fftmx`:
//! Singleton's mixed-radix algorithm as translated for R; src/library/stats/src/fourier.c,
//! `fft`). The control flow of `fftmx` is kept label for label (the C is a translation of
//! Fortran with computed jumps), so that every rotation is computed from the same
//! recurrences and re-initialised at the same places. The sines and cosines are the
//! system's.

/// What `fft_factor` leaves behind: the factors (square factors first, then the square-free
/// ones, then the square factors again in reverse), their number, the number of square
/// factors, the largest factor and the size of the integer work space.
struct Factors { nfac: [i64; 20], m: i64, kt: i64, maxf: i64, maxp: i64 }

fn fft_factor(n: i64) -> Option<Factors> {
    if n <= 0 { return None; }
    let mut nfac = [0i64; 20];
    let mut m: usize = 0;
    let mut k = n;                       // the remaining unfactored factor of n
    let mut maxp = 0i64;
    let kt;
    // extract square factors first: 4^2 = 16 separately, so that at most one factor 4 remains
    while k % 16 == 0 { if m >= 20 { return None; } nfac[m] = 4; m += 1; k /= 16; }
    // extract 3^2, 5^2, ...
    let mut sqrtk = (k as f64).sqrt() as i64;
    let mut j = 3;
    while j <= sqrtk {
        let jj = j * j;
        let mut changed = false;
        while k % jj == 0 { if m >= 20 { return None; } nfac[m] = j; m += 1; k /= jj; changed = true; }
        if changed { sqrtk = (k as f64).sqrt() as i64; }
        j += 2;
    }
    if k <= 4 {
        kt = m;
        nfac[m] = k;
        if k != 1 { m += 1; }
    } else {
        if k % 4 == 0 { nfac[m] = 2; m += 1; k /= 4; }
        // all square factors out now, but k >= 5 still
        kt = m;
        maxp = (kt as i64 + kt as i64 + 2).max(k - 1);
        let mut j = 2;
        loop {
            if k % j == 0 { if m >= 20 { return None; } nfac[m] = j; m += 1; k /= j; }
            j = ((j + 1) / 2) * 2 + 1;
            if j > k { break; }
        }
    }
    if m <= kt + 1 { maxp = (m + kt + 1) as i64; }
    if m + kt > 20 { return None; }      // too many factors
    if kt != 0 {
        let mut j = kt;
        while j != 0 { j -= 1; nfac[m] = nfac[j]; m += 1; }
    }
    let mut maxf = nfac[m - kt - 1];
    // the last squared factor is not necessarily the largest (PR#1429)
    if kt > 0 { maxf = maxf.max(nfac[kt - 1]); }
    if kt > 1 { maxf = maxf.max(nfac[kt - 2]); }
    if kt > 2 { maxf = maxf.max(nfac[kt - 3]); }
    Some(Factors { nfac, m: m as i64, kt: kt as i64, maxf, maxp })
}

#[derive(Clone, Copy, PartialEq)]
enum L { Start, L60, L70, L80, L100, L110, L120, L130, L140, L150, L170, L200, F5, L220, FOdd, L250, L290, L300, Fin }

/// fftmx for one variable held as interleaved (real, imaginary) pairs in `z`: the transform
/// of `n` complex values, forward when `isn` is -2 and backward (not scaled) when it is 2.
fn fftmx(z: &mut [f64], n: i64, isn: i64, f: &mut Factors) {
    let (ntot, nspan) = (n, n);
    let (m, mut kt) = (f.m, f.kt);
    let nfac = &mut f.nfac;
    let mf = f.maxf as usize;
    // 1-based work arrays, as in the Fortran
    let mut at = vec![0.0f64; mf * 2 + 2];
    let mut ck = vec![0.0f64; mf + 2];
    let mut bt = vec![0.0f64; mf * 2 + 2];
    let mut sk = vec![0.0f64; mf + 2];
    let mut np = vec![0i64; f.maxp.max(2) as usize + 2];
    // a[k] and b[k] of the C code (1-based, increment 2): the real and imaginary parts
    macro_rules! a { ($k:expr) => { z[($k) as usize - 1] } }
    macro_rules! b { ($k:expr) => { z[($k) as usize] } }

    let (mut aa, mut aj, mut ajm, mut ajp, mut ak, mut akm, mut akp);
    let (mut bb, mut bj, mut bjm, mut bjp, mut bk, mut bkm, mut bkp);
    let (mut c1, mut c2, mut c3) = (0.0f64, 0.0f64, 0.0f64);
    let (mut s1, mut s2, mut s3) = (0.0f64, 0.0f64, 0.0f64);
    let (mut cd, mut sd, mut dr) = (0.0f64, 0.0f64, 0.0f64);
    let (mut j, mut jj, mut k, mut k1, mut k2, mut k4, mut kk);
    let mut k3: i64 = 0;
    let (mut kspnn, mut mm) = (0i64, 0i64);
    k1 = 0; kk = 0;

    let inc = isn.abs();
    let mut nt = inc * ntot;
    let ks = inc * nspan;
    let mut rad = std::f64::consts::FRAC_PI_4;           // pi/4 = 45 degrees
    let mut s72 = rad / 0.625;                           // 72 = 45 / .625 degrees
    let c72 = s72.cos();
    s72 = s72.sin();
    let mut s120 = 0.5 * 1.732050807568877293527446341506_f64;   // sin(120) = sqrt(3)/2
    if isn <= 0 { s72 = -s72; s120 = -s120; rad = -rad; }

    let mut kspan = ks;
    let mut nn = nt - inc;
    let mut jc = ks / n;
    // sin, cos values are re-initialized each lim steps
    let lim = 32;
    let klim = lim * jc;
    let mut i: i64 = 0;
    let mut jf: i64 = 0;
    let mut maxf = nfac[(m - kt - 1) as usize];
    if kt > 0 { maxf = maxf.max(nfac[(kt - 1) as usize]); }

    // compute the fourier transform
    let mut at_label = L::Start;
    loop {
        match at_label {
            L::Start => {
                dr = (8.0 * jc as f64) / kspan as f64;
                cd = (0.5 * dr * rad).sin();
                cd = 2.0 * cd * cd;
                sd = (dr * rad).sin();
                kk = 1;
                i += 1;
                if nfac[(i - 1) as usize] != 2 { at_label = L::L110; continue; }
                // transform for factor of 2 (including rotation factor)
                kspan /= 2;
                k1 = kspan + 2;
                loop {
                    loop {
                        k2 = kk + kspan;
                        ak = a!(k2);
                        bk = b!(k2);
                        a!(k2) = a!(kk) - ak;
                        b!(k2) = b!(kk) - bk;
                        a!(kk) += ak;
                        b!(kk) += bk;
                        kk = k2 + kspan;
                        if kk > nn { break; }
                    }
                    kk -= nn;
                    if kk > jc { break; }
                }
                at_label = if kk > kspan { L::Fin } else { L::L60 };
            }
            L::L60 => {
                c1 = 1.0 - cd;
                s1 = sd;
                mm = (k1 / 2).min(klim);
                at_label = L::L80;
            }
            L::L70 => {
                ak = c1 - (cd * c1 + sd * s1);
                s1 = (sd * c1 - cd * s1) + s1;
                c1 = ak;
                at_label = L::L80;
            }
            L::L80 => {
                loop {
                    k2 = kk + kspan;
                    ak = a!(kk) - a!(k2);
                    bk = b!(kk) - b!(k2);
                    a!(kk) += a!(k2);
                    b!(kk) += b!(k2);
                    a!(k2) = c1 * ak - s1 * bk;
                    b!(k2) = s1 * ak + c1 * bk;
                    kk = k2 + kspan;
                    if kk >= nt { break; }
                }
                k2 = kk - nt;
                c1 = -c1;
                kk = k1 - k2;
                if kk > k2 { continue; }                 // L80 again
                kk += jc;
                if kk <= mm { at_label = L::L70; continue; }
                if kk >= k2 {
                    k1 = k1 + inc + inc;
                    kk = (k1 - kspan) / 2 + jc;
                    at_label = if kk <= jc + jc { L::L60 } else { L::Start };
                    continue;
                }
                s1 = ((kk - 1) / jc) as f64 * dr * rad;
                c1 = s1.cos();
                s1 = s1.sin();
                mm = (k1 / 2).min(mm + klim);
            }
            // transform for factor of 3 (optional code)
            L::L100 => {
                k1 = kk + kspan;
                k2 = k1 + kspan;
                ak = a!(kk);
                bk = b!(kk);
                aj = a!(k1) + a!(k2);
                bj = b!(k1) + b!(k2);
                a!(kk) = ak + aj;
                b!(kk) = bk + bj;
                ak = -0.5 * aj + ak;
                bk = -0.5 * bj + bk;
                aj = (a!(k1) - a!(k2)) * s120;
                bj = (b!(k1) - b!(k2)) * s120;
                a!(k1) = ak - bj;
                b!(k1) = bk + aj;
                a!(k2) = ak + bj;
                b!(k2) = bk - aj;
                kk = k2 + kspan;
                if kk < nn { continue; }
                kk -= nn;
                if kk <= kspan { continue; }
                at_label = L::L290;
            }
            // transform for factor of 4
            L::L110 => {
                if nfac[(i - 1) as usize] != 4 { at_label = L::FOdd; continue; }
                kspnn = kspan;
                kspan /= 4;
                at_label = L::L120;
            }
            L::L120 => {
                c1 = 1.0;
                s1 = 0.0;
                mm = kspan.min(klim);
                at_label = L::L150;
            }
            L::L130 => {
                c2 = c1 - (cd * c1 + sd * s1);
                s1 = (sd * c1 - cd * s1) + s1;
                c1 = c2;
                at_label = L::L140;
            }
            L::L140 => {
                c2 = c1 * c1 - s1 * s1;
                s2 = c1 * s1 * 2.0;
                c3 = c2 * c1 - s2 * s1;
                s3 = c2 * s1 + s2 * c1;
                at_label = L::L150;
            }
            L::L150 => {
                // L150 computes the sums and differences; L160 and L190 of the C code store
                // them with and without the rotation; L180 is the branch of the forward
                // transform
                k1 = kk + kspan;
                k2 = k1 + kspan;
                k3 = k2 + kspan;
                akp = a!(kk) + a!(k2);
                akm = a!(kk) - a!(k2);
                ajp = a!(k1) + a!(k3);
                ajm = a!(k1) - a!(k3);
                a!(kk) = akp + ajp;
                ajp = akp - ajp;
                bkp = b!(kk) + b!(k2);
                bkm = b!(kk) - b!(k2);
                bjp = b!(k1) + b!(k3);
                bjm = b!(k1) - b!(k3);
                b!(kk) = bkp + bjp;
                bjp = bkp - bjp;
                let rotate;
                if isn < 0 {
                    // L180
                    akp = akm + bjm;
                    akm -= bjm;
                    bkp = bkm - ajm;
                    bkm += ajm;
                    rotate = s1 != 0.0;
                } else {
                    akp = akm - bjm;
                    akm += bjm;
                    bkp = bkm + ajm;
                    bkm -= ajm;
                    rotate = s1 != 0.0;
                }
                if rotate {
                    // L160
                    a!(k1) = akp * c1 - bkp * s1;
                    b!(k1) = akp * s1 + bkp * c1;
                    a!(k2) = ajp * c2 - bjp * s2;
                    b!(k2) = ajp * s2 + bjp * c2;
                    a!(k3) = akm * c3 - bkm * s3;
                    b!(k3) = akm * s3 + bkm * c3;
                } else {
                    // L190
                    a!(k1) = akp;
                    b!(k1) = bkp;
                    a!(k2) = ajp;
                    b!(k2) = bjp;
                    a!(k3) = akm;
                    b!(k3) = bkm;
                }
                kk = k3 + kspan;
                at_label = if kk <= nt { L::L150 } else { L::L170 };
            }
            L::L170 => {
                kk = kk - nt + jc;
                if kk <= mm { at_label = L::L130; continue; }
                if kk < kspan { at_label = L::L200; continue; }
                kk = kk - kspan + inc;
                if kk <= jc { at_label = L::L120; continue; }
                at_label = if kspan == jc { L::Fin } else { L::Start };
            }
            L::L200 => {
                s1 = ((kk - 1) / jc) as f64 * dr * rad;
                c1 = s1.cos();
                s1 = s1.sin();
                mm = kspan.min(mm + klim);
                at_label = L::L140;
            }
            // transform for factor of 5 (optional code)
            L::F5 => {
                c2 = c72 * c72 - s72 * s72;
                s2 = 2.0 * c72 * s72;
                at_label = L::L220;
            }
            L::L220 => {
                k1 = kk + kspan;
                k2 = k1 + kspan;
                k3 = k2 + kspan;
                k4 = k3 + kspan;
                akp = a!(k1) + a!(k4);
                akm = a!(k1) - a!(k4);
                bkp = b!(k1) + b!(k4);
                bkm = b!(k1) - b!(k4);
                ajp = a!(k2) + a!(k3);
                ajm = a!(k2) - a!(k3);
                bjp = b!(k2) + b!(k3);
                bjm = b!(k2) - b!(k3);
                aa = a!(kk);
                bb = b!(kk);
                a!(kk) = aa + akp + ajp;
                b!(kk) = bb + bkp + bjp;
                ak = akp * c72 + ajp * c2 + aa;
                bk = bkp * c72 + bjp * c2 + bb;
                aj = akm * s72 + ajm * s2;
                bj = bkm * s72 + bjm * s2;
                a!(k1) = ak - bj;
                a!(k4) = ak + bj;
                b!(k1) = bk + aj;
                b!(k4) = bk - aj;
                ak = akp * c2 + ajp * c72 + aa;
                bk = bkp * c2 + bjp * c72 + bb;
                aj = akm * s2 - ajm * s72;
                bj = bkm * s2 - bjm * s72;
                a!(k2) = ak - bj;
                a!(k3) = ak + bj;
                b!(k2) = bk + aj;
                b!(k3) = bk - aj;
                kk = k4 + kspan;
                if kk < nn { continue; }
                kk -= nn;
                if kk <= kspan { continue; }
                at_label = L::L290;
            }
            // transform for odd factors
            L::FOdd => {
                k = nfac[(i - 1) as usize];
                kspnn = kspan;
                kspan /= k;
                if k == 3 { at_label = L::L100; continue; }
                if k == 5 { at_label = L::F5; continue; }
                if k == jf { at_label = L::L250; continue; }
                jf = k;
                s1 = rad / (k as f64 / 8.0);
                c1 = s1.cos();
                s1 = s1.sin();
                ck[jf as usize] = 1.0;
                sk[jf as usize] = 0.0;
                j = 1;
                while j < k {                            // k is changing as well
                    ck[j as usize] = ck[k as usize] * c1 + sk[k as usize] * s1;
                    sk[j as usize] = ck[k as usize] * s1 - sk[k as usize] * c1;
                    k -= 1;
                    ck[k as usize] = ck[j as usize];
                    sk[k as usize] = -sk[j as usize];
                    j += 1;
                }
                at_label = L::L250;
            }
            L::L250 => {
                k1 = kk;
                k2 = kk + kspnn;
                aa = a!(kk);
                bb = b!(kk);
                ak = aa;
                bk = bb;
                j = 1;
                k1 += kspan;
                loop {                                   // L260
                    k2 -= kspan;
                    j += 1;
                    at[j as usize] = a!(k1) + a!(k2);
                    ak = at[j as usize] + ak;
                    bt[j as usize] = b!(k1) + b!(k2);
                    bk = bt[j as usize] + bk;
                    j += 1;
                    at[j as usize] = a!(k1) - a!(k2);
                    bt[j as usize] = b!(k1) - b!(k2);
                    k1 += kspan;
                    if k1 >= k2 { break; }
                }
                a!(kk) = ak;
                b!(kk) = bk;
                k1 = kk;
                k2 = kk + kspnn;
                j = 1;
                loop {                                   // L270
                    k1 += kspan;
                    k2 -= kspan;
                    jj = j;
                    ak = aa;
                    bk = bb;
                    aj = 0.0;
                    bj = 0.0;
                    k = 2;
                    while k < jf {
                        ak += at[k as usize] * ck[jj as usize];
                        bk += bt[k as usize] * ck[jj as usize];
                        k += 1;
                        aj += at[k as usize] * sk[jj as usize];
                        bj += bt[k as usize] * sk[jj as usize];
                        jj += j;
                        if jj > jf { jj -= jf; }
                        k += 1;
                    }
                    k = jf - j;
                    a!(k1) = ak - bj;
                    b!(k1) = bk + aj;
                    a!(k2) = ak + bj;
                    b!(k2) = bk - aj;
                    j += 1;
                    if j >= k { break; }
                }
                kk += kspnn;
                if kk <= nn { continue; }
                kk -= nn;
                if kk <= kspan { continue; }
                at_label = L::L290;
            }
            // multiply by rotation factor (except for factors of 2 and 4)
            L::L290 => {
                if i == m { at_label = L::Fin; continue; }
                kk = jc + 1;
                at_label = L::L300;
            }
            L::L300 => {
                c2 = 1.0 - cd;
                s1 = sd;
                mm = kspan.min(klim);
                loop {                                   // L320
                    c1 = c2;
                    s2 = s1;
                    kk += kspan;
                    loop {                               // L330
                        loop {
                            ak = a!(kk);
                            a!(kk) = c2 * ak - s2 * b!(kk);
                            b!(kk) = s2 * ak + c2 * b!(kk);
                            kk += kspnn;
                            if kk > nt { break; }
                        }
                        ak = s1 * s2;
                        s2 = s1 * c2 + c1 * s2;
                        c2 = c1 * c2 - ak;
                        kk += -nt + kspan;
                        if kk > kspnn { break; }
                    }
                    kk += -kspnn + jc;
                    if kk <= mm {                        // L310
                        c2 = c1 - (cd * c1 + sd * s1);
                        s1 += sd * c1 - cd * s1;
                        continue;
                    }
                    if kk >= kspan {
                        kk = kk - kspan + jc + inc;
                        at_label = if kk <= jc + jc { L::L300 } else { L::Start };
                        break;
                    }
                    s1 = ((kk - 1) / jc) as f64 * dr * rad;
                    c2 = s1.cos();
                    s1 = s1.sin();
                    mm = kspan.min(mm + klim);
                }
            }
            L::Fin => break,
        }
    }

    // permute the results to normal order, done in two stages
    // permutation for square factors of n
    np[1] = ks;
    if kt != 0 {
        k = kt + kt + 1;
        if m < k { k -= 1; }
        np[(k + 1) as usize] = jc;
        j = 1;
        while j < k {
            np[(j + 1) as usize] = np[j as usize] / nfac[(j - 1) as usize];
            np[k as usize] = np[(k + 1) as usize] * nfac[(j - 1) as usize];
            j += 1;
            k -= 1;
        }
        k3 = np[(k + 1) as usize];
        kspan = np[2];
        kk = jc + 1;
        k2 = kspan + 1;
        j = 1;
        // permutation for single-variate transform (n == ntot here)
        let mut swap = true;                             // at L370
        loop {
            if swap {
                loop {
                    z.swap(kk as usize - 1, k2 as usize - 1);
                    z.swap(kk as usize, k2 as usize);
                    kk += inc;
                    k2 += kspan;
                    if k2 >= ks { break; }
                }
            }
            // L380
            loop {
                k2 -= np[j as usize];
                j += 1;
                k2 += np[(j + 1) as usize];
                if k2 <= np[j as usize] { break; }
            }
            j = 1;
            let mut to370 = false;
            loop {
                if kk < k2 { to370 = true; break; }
                kk += inc;
                k2 += kspan;
                if k2 >= ks { break; }
            }
            if to370 { swap = true; continue; }
            if kk < ks { swap = false; continue; }
            break;
        }
        jc = k3;
    }
    // L440
    if 2 * kt + 1 >= m { return; }
    kspnn = np[(kt + 1) as usize];
    // permutation for square-free factors of n: nfac becomes the cumulative products
    nn = m - kt;
    nfac[nn as usize] = 1;
    j = nn;
    while j > kt { nfac[(j - 1) as usize] *= nfac[j as usize]; j -= 1; }
    kt += 1;
    nn = nfac[(kt - 1) as usize] - 1;
    jj = 0;
    j = 0;
    loop {
        // L480
        k2 = nfac[(kt - 1) as usize];
        k = kt + 1;
        kk = nfac[(k - 1) as usize];
        j += 1;
        if j > nn { break; }
        // L470, with L460 while jj >= k2
        jj += kk;
        while jj >= k2 {
            jj -= k2;
            k2 = kk;
            k += 1;
            kk = nfac[(k - 1) as usize];
            jj += kk;
        }
        np[j as usize] = jj;
    }
    // determine the permutation cycles of length greater than 1
    j = 0;
    loop {
        // L500
        loop { j += 1; kk = np[j as usize]; if kk >= 0 { break; } }
        if kk != j {
            loop { k = kk; kk = np[k as usize]; np[k as usize] = -kk; if kk == j { break; } }
            k3 = kk;
            continue;
        }
        np[j as usize] = -j;
        if j != nn { continue; }
        break;
    }
    maxf *= inc;
    // reorder a and b, following the permutation cycles
    loop {
        // L570
        j = k3 + 1;
        nt -= kspnn;
        i = nt - inc + 1;
        if nt < 0 { break; }
        loop {
            // L_ord
            loop { j -= 1; if np[j as usize] >= 0 { break; } }
            jj = jc;
            loop {
                // L520
                kspan = jj.min(maxf);
                jj -= kspan;
                k = np[j as usize];
                kk = jc * k + i + jj;
                k1 = kk + kspan;
                k2 = 1;
                while k1 != kk {
                    at[k2 as usize] = a!(k1);
                    bt[k2 as usize] = b!(k1);
                    k1 -= inc;
                    k2 += 1;
                }
                loop {
                    k1 = kk + kspan;
                    k2 = k1 - jc * (k + np[k as usize]);
                    k = -np[k as usize];
                    loop {
                        a!(k1) = a!(k2);
                        b!(k1) = b!(k2);
                        k1 -= inc;
                        k2 -= inc;
                        if k1 == kk { break; }
                    }
                    kk = k2;
                    if k == j { break; }
                }
                k1 = kk + kspan;
                k2 = 1;
                while k1 > kk {
                    a!(k1) = at[k2 as usize];
                    b!(k1) = bt[k2 as usize];
                    k1 -= inc;
                    k2 += 1;
                }
                if jj == 0 { break; }
            }
            if j == 1 { break; }
        }
    }
}

/// `fft(z)` and `fft(z, inverse = TRUE)` of a complex vector given by its real and imaginary
/// parts. The inverse is not scaled. A vector of length 0 or 1 is returned as it is.
pub fn fft(re: &[f64], im: &[f64], inverse: bool) -> Result<(Vec<f64>, Vec<f64>), String> {
    assert_eq!(re.len(), im.len(), "fft: real and imaginary parts of different length");
    let n = re.len();
    if n <= 1 { return Ok((re.to_vec(), im.to_vec())); }
    let mut f = match fft_factor(n as i64) { Some(f) if f.maxf != 0 => f, _ => return Err("fft factorization error".to_string()) };
    let mut z = vec![0.0f64; 2 * n + 2];
    for i in 0..n { z[2 * i] = re[i]; z[2 * i + 1] = im[i]; }
    fftmx(&mut z, n as i64, if inverse { 2 } else { -2 }, &mut f);
    Ok(((0..n).map(|i| z[2 * i]).collect(), (0..n).map(|i| z[2 * i + 1]).collect()))
}

/// `fft` in place, for a caller that keeps its buffer: `z` holds the `n` complex values as
/// (real, imaginary) pairs, followed by two elements of room, as `fft` lays them out before it
/// calls `fftmx`. The same call of `fftmx`, so the same bits; `n` must be above 1.
pub(crate) fn fft_pairs(z: &mut [f64], n: usize, inverse: bool) -> Result<(), String> {
    assert!(n > 1 && z.len() == 2 * n + 2, "fft_pairs: the buffer of n pairs and two more");
    let mut f = match fft_factor(n as i64) { Some(f) if f.maxf != 0 => f, _ => return Err("fft factorization error".to_string()) };
    fftmx(z, n as i64, if inverse { 2 } else { -2 }, &mut f);
    Ok(())
}

/// One run of the innermost loop of the factor-4 transform of `fftmx` (from label L150 back
/// to it): the butterflies at kk, kk + 4 kspan, ... up to nt, all with the same rotation.
#[derive(Clone, Copy, Debug)]
struct Group { kk: usize, kspan: usize, rotate: bool, c1: f64, s1: f64, c2: f64, s2: f64, c3: f64, s3: f64 }

/// `fftmx` for a length whose factors are all 4 (512 points of `density` are 1024 = 4^5
/// values), laid out once and then run many times. Which butterflies `fftmx` computes, in
/// which order, with which rotations, and which values its permutation swaps, depends on
/// the length and the direction alone, not on the data. `Plan4::new` goes through the
/// control flow of `fftmx` (the labels of the factor of 4, and the permutation for square
/// factors) with the same statements for the rotations, and writes down the runs of
/// butterflies and the swaps instead of doing them; `run` then does them on the data, each
/// butterfly with the statements of `fftmx`. The bits are those of `fftmx`; a test holds
/// one against the other.
#[derive(Clone, Debug)]
pub(crate) struct Plan4 { n: usize, forward: bool, groups: Vec<Group>, swaps: Vec<(u32, u32)> }

impl Plan4 {
    /// None when the length is not of this kind (`fft_pairs` then does the work).
    pub(crate) fn new(n: usize, inverse: bool) -> Option<Plan4> {
        if n <= 1 { return None; }
        let f = fft_factor(n as i64)?;
        let (m, kt) = (f.m, f.kt);
        if f.maxf != 4 || (0..m as usize).any(|i| f.nfac[i] != 4) || 2 * kt + 1 < m || kt == 0 { return None; }
        let nfac = &f.nfac;
        let isn: i64 = if inverse { 2 } else { -2 };
        let mut groups: Vec<Group> = Vec::new();

        // ---- the transform: `fftmx` from its start to label Fin, for factors of 4 ----
        let (ntot, nspan) = (n as i64, n as i64);
        let (mut c1, mut c2, mut c3) = (0.0f64, 0.0f64, 0.0f64);
        let (mut s1, mut s2, mut s3) = (0.0f64, 0.0f64, 0.0f64);
        let (mut cd, mut sd, mut dr) = (0.0f64, 0.0f64, 0.0f64);
        let mut kk: i64 = 0;
        let mut mm = 0i64;
        let inc = isn.abs();
        let nt = inc * ntot;
        let ks = inc * nspan;
        let mut rad = std::f64::consts::FRAC_PI_4;
        if isn <= 0 { rad = -rad; }
        let mut kspan = ks;
        let jc = ks / n as i64;
        let lim = 32;
        let klim = lim * jc;
        let mut i: i64 = 0;
        #[derive(Clone, Copy, PartialEq)]
        enum L { Start, L120, L130, L140, L150, L170, L200, Fin }
        let mut at_label = L::Start;
        loop {
            match at_label {
                L::Start => {
                    dr = (8.0 * jc as f64) / kspan as f64;
                    cd = (0.5 * dr * rad).sin();
                    cd = 2.0 * cd * cd;
                    sd = (dr * rad).sin();
                    kk = 1;
                    i += 1;
                    // L110: every factor is 4
                    if nfac[(i - 1) as usize] != 4 { return None; }
                    kspan /= 4;
                    at_label = L::L120;
                }
                L::L120 => {
                    c1 = 1.0;
                    s1 = 0.0;
                    mm = kspan.min(klim);
                    at_label = L::L150;
                }
                L::L130 => {
                    c2 = c1 - (cd * c1 + sd * s1);
                    s1 = (sd * c1 - cd * s1) + s1;
                    c1 = c2;
                    at_label = L::L140;
                }
                L::L140 => {
                    c2 = c1 * c1 - s1 * s1;
                    s2 = c1 * s1 * 2.0;
                    c3 = c2 * c1 - s2 * s1;
                    s3 = c2 * s1 + s2 * c1;
                    at_label = L::L150;
                }
                L::L150 => {
                    // the butterflies at kk, kk + 4 kspan, ...: written down, not done
                    groups.push(Group { kk: kk as usize, kspan: kspan as usize, rotate: s1 != 0.0, c1, s1, c2, s2, c3, s3 });
                    loop {
                        let k3 = kk + 3 * kspan;
                        kk = k3 + kspan;
                        if kk > nt { break; }
                    }
                    at_label = L::L170;
                }
                L::L170 => {
                    kk = kk - nt + jc;
                    if kk <= mm { at_label = L::L130; continue; }
                    if kk < kspan { at_label = L::L200; continue; }
                    kk = kk - kspan + inc;
                    if kk <= jc { at_label = L::L120; continue; }
                    at_label = if kspan == jc { L::Fin } else { L::Start };
                }
                L::L200 => {
                    s1 = ((kk - 1) / jc) as f64 * dr * rad;
                    c1 = s1.cos();
                    s1 = s1.sin();
                    mm = kspan.min(mm + klim);
                    at_label = L::L140;
                }
                L::Fin => break,
            }
        }

        // ---- the permutation for square factors of n: the swaps, written down ----
        let mut swaps: Vec<(u32, u32)> = Vec::new();
        let mut np = vec![0i64; f.maxp.max(2) as usize + 2];
        np[1] = ks;
        let mut k = kt + kt + 1;
        if m < k { k -= 1; }
        np[(k + 1) as usize] = jc;
        let mut j = 1;
        while j < k {
            np[(j + 1) as usize] = np[j as usize] / nfac[(j - 1) as usize];
            np[k as usize] = np[(k + 1) as usize] * nfac[(j - 1) as usize];
            j += 1;
            k -= 1;
        }
        kspan = np[2];
        kk = jc + 1;
        let mut k2 = kspan + 1;
        j = 1;
        let mut swap = true;
        loop {
            if swap {
                loop {
                    swaps.push((kk as u32 - 1, k2 as u32 - 1));
                    kk += inc;
                    k2 += kspan;
                    if k2 >= ks { break; }
                }
            }
            loop {
                k2 -= np[j as usize];
                j += 1;
                k2 += np[(j + 1) as usize];
                if k2 <= np[j as usize] { break; }
            }
            j = 1;
            let mut to370 = false;
            loop {
                if kk < k2 { to370 = true; break; }
                kk += inc;
                k2 += kspan;
                if k2 >= ks { break; }
            }
            if to370 { swap = true; continue; }
            if kk < ks { swap = false; continue; }
            break;
        }
        // L440: with 2 kt + 1 >= m there is no permutation for square-free factors
        Some(Plan4 { n, forward: !inverse, groups, swaps })
    }

    /// The transform of the `n` pairs in `z` (laid out as for `fft_pairs`), in place.
    pub(crate) fn run(&self, z: &mut [f64]) {
        assert!(z.len() == 2 * self.n + 2, "Plan4: the buffer of n pairs and two more");
        let nt = 2 * self.n;
        for g in &self.groups {
            let Group { kspan, rotate, c1, s1, c2, s2, c3, s3, .. } = *g;
            let mut kk = g.kk;
            while kk <= nt {
                // a[k] is z[k - 1] and b[k] is z[k], as in `fftmx`
                let k1 = kk + kspan;
                let k2 = k1 + kspan;
                let k3 = k2 + kspan;
                let (a0, a1, a2, a3) = (z[kk - 1], z[k1 - 1], z[k2 - 1], z[k3 - 1]);
                let (b0, b1, b2, b3) = (z[kk], z[k1], z[k2], z[k3]);
                let mut akp = a0 + a2;
                let mut akm = a0 - a2;
                let mut ajp = a1 + a3;
                let ajm = a1 - a3;
                z[kk - 1] = akp + ajp;
                ajp = akp - ajp;
                let mut bkp = b0 + b2;
                let mut bkm = b0 - b2;
                let mut bjp = b1 + b3;
                let bjm = b1 - b3;
                z[kk] = bkp + bjp;
                bjp = bkp - bjp;
                if self.forward {
                    // L180
                    akp = akm + bjm;
                    akm -= bjm;
                    bkp = bkm - ajm;
                    bkm += ajm;
                } else {
                    akp = akm - bjm;
                    akm += bjm;
                    bkp = bkm + ajm;
                    bkm -= ajm;
                }
                if rotate {
                    // L160
                    z[k1 - 1] = akp * c1 - bkp * s1;
                    z[k1] = akp * s1 + bkp * c1;
                    z[k2 - 1] = ajp * c2 - bjp * s2;
                    z[k2] = ajp * s2 + bjp * c2;
                    z[k3 - 1] = akm * c3 - bkm * s3;
                    z[k3] = akm * s3 + bkm * c3;
                } else {
                    // L190
                    z[k1 - 1] = akp;
                    z[k1] = bkp;
                    z[k2 - 1] = ajp;
                    z[k2] = bjp;
                    z[k3 - 1] = akm;
                    z[k3] = bkm;
                }
                kk = k3 + kspan;
            }
        }
        for &(i, j) in &self.swaps {
            z.swap(i as usize, j as usize);
            z.swap(i as usize + 1, j as usize + 1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The laid-out transform against `fftmx`, in both directions, for the lengths of this
    /// kind, on values of every size, zeros of both signs, infinities and NaN.
    #[test]
    fn plan4_is_fftmx() {
        let mut state = 0x853C_49E6_748F_EA9Bu64;
        let mut next = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        let mut seen = 0;
        for n in [16usize, 64, 256, 1024, 4096] {
            for inverse in [false, true] {
                let plan = Plan4::new(n, inverse).expect("a power of 4 above 4");
                for round in 0..40 {
                    let mut z = vec![0.0f64; 2 * n + 2];
                    for v in z[..2 * n].iter_mut() {
                        let u = next();
                        *v = match round % 8 {
                            0 => (u >> 11) as f64 / (1u64 << 53) as f64 - 0.5,
                            1 => if u % 7 == 0 { (u >> 11) as f64 } else { 0.0 },
                            2 => if u % 5 == 0 { -0.0 } else { 0.0 },
                            3 => f64::from_bits(u & 0x7FEF_FFFF_FFFF_FFFF | (u & 1) << 63),
                            4 => if u % 301 == 0 { f64::INFINITY } else if u % 307 == 0 { f64::NAN } else { (u % 1000) as f64 },
                            5 => f64::from_bits(u % (1u64 << 52)),
                            6 => if u % 2 == 0 { 1e300 } else { -1e300 },
                            _ => ((u % 2001) as f64 - 1000.0) * 1e-3,
                        };
                    }
                    // only the real parts, as the first transforms of `density` have them
                    if round >= 32 { for i in 0..n { z[2 * i + 1] = 0.0; } }
                    let mut want = z.clone();
                    fft_pairs(&mut want, n, inverse).expect("fft");
                    plan.run(&mut z);
                    // The sign of a NaN is left out of the comparison: a NaN made by an invalid
                    // operation (Inf - Inf) takes its sign from the processor and from the order in
                    // which the compiler hands over two operands, so the same statements give +NaN
                    // or -NaN under different optimisation. R prints both as NaN. The payload, which
                    // tells NA from NaN, is compared.
                    let bits = |v: &f64| if v.is_nan() { v.to_bits() & !(1u64 << 63) } else { v.to_bits() };
                    assert_eq!(want.iter().map(bits).collect::<Vec<_>>(), z.iter().map(bits).collect::<Vec<_>>(), "n {n}, inverse {inverse}, round {round}");
                    seen += 1;
                }
            }
        }
        assert_eq!(seen, 400);
        // lengths that are not of this kind
        for n in [1usize, 2, 4, 8, 12, 32, 100, 512, 2048] { assert!(Plan4::new(n, false).is_none(), "{n}"); }
    }
}
