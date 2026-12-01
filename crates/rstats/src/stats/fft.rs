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
