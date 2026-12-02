// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `optim` with the method "Nelder-Mead" (the default) and `hessian = TRUE`. Follows R:
//! src/appl/optim.c (`nmmin`), src/library/stats/src/optim.c (`optim`, `fminfn`, `fmingr`
//! with numerical derivatives, `optimhess`), src/library/stats/R/optim.R. The objective is a
//! closure over the parameters; what it computes must itself be computed as R computes it
//! (for example, R's `sum` accumulates in long double: `stats::sum`).
use super::Warned;
use crate::linalg::Matrix;

/// The entries of `control` that the method uses, with R's defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct OptimControl {
    pub fnscale: f64,
    pub parscale: Vec<f64>,
    pub ndeps: Vec<f64>,
    pub maxit: i32,
    pub abstol: f64,
    pub reltol: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
    pub warn_1d_nelder_mead: bool,
}
impl OptimControl {
    /// The defaults of `optim` for `npar` parameters and the method "Nelder-Mead".
    pub fn new(npar: usize) -> OptimControl {
        OptimControl { fnscale: 1.0, parscale: vec![1.0; npar], ndeps: vec![1e-3; npar], maxit: 500, abstol: f64::NEG_INFINITY,
                       reltol: f64::EPSILON.sqrt(), alpha: 1.0, beta: 0.5, gamma: 2.0, warn_1d_nelder_mead: true }
    }
}

/// What `optim` returns. `counts` is the number of calls of the objective (the count of
/// gradient calls is NA for this method); `convergence` is 0, 1 (maxit reached) or 10
/// (degenerate simplex).
#[derive(Clone, Debug, PartialEq)]
pub struct Optim {
    pub par: Vec<f64>,
    pub value: f64,
    pub counts: i32,
    pub convergence: i32,
    pub hessian: Option<Matrix>,
}

const BIG: f64 = 1.0e+35;       // a very large number

/// fminfn: the objective at the scaled parameters p.
fn fminfn<F: FnMut(&[f64]) -> f64>(p: &[f64], f: &mut F, con: &OptimControl) -> Result<f64, String> {
    let mut x = vec![0.0f64; p.len()];
    for i in 0..p.len() {
        if !p[i].is_finite() { return Err("non-finite value supplied by optim".to_string()); }
        x[i] = p[i] * con.parscale[i];
    }
    Ok(f(&x) / con.fnscale)
}

/// nmmin: the Nelder-Mead simplex minimiser of J. C. Nash as R has it. Returns the best
/// point, its value, the fail code and the number of function evaluations.
///
/// `wide`: the centroid of the simplex is the one step that costs n^2 operations in every
/// iteration, a sum over the vertices for each coordinate, each sum a chain of additions in
/// a fixed order. With `wide` the chains of several coordinates advance side by side (the
/// processor then works on them at the same time), and the coordinates are shared out among
/// threads when there are many; every chain is the same additions in the same order, so
/// every bit is the same. Without it the loops are those of the C source.
fn nmmin<F: FnMut(&[f64]) -> f64>(bvec: &mut [f64], f: &mut F, con: &OptimControl, wide: Option<&Team>) -> Result<(Vec<f64>, f64, i32, i32), String> {
    let n = bvec.len();
    let (abstol, intol, alpha, bet, gamm, maxit) = (con.abstol, con.reltol, con.alpha, con.beta, con.gamma, con.maxit);
    let mut fail = 0;
    // P[i][j]: the coordinate i of the vertex j; the row n holds the function values and the
    // column n + 1 the centroid
    let mut p = vec![vec![0.0f64; n + 2]; n + 1];
    let mut fv = fminfn(bvec, f, con)?;
    if !fv.is_finite() { return Err("function cannot be evaluated at initial parameters".to_string()); }
    let mut funcount = 1;
    let convtol = intol * (fv.abs() + intol);
    let n1 = n + 1;
    let c = n + 2;
    p[n1 - 1][0] = fv;
    for i in 0..n { p[i][0] = bvec[i]; }
    let mut l = 1usize;
    let mut size = 0.0f64;
    let mut step = 0.0f64;
    for i in 0..n {
        if 0.1 * bvec[i].abs() > step { step = 0.1 * bvec[i].abs(); }
    }
    if step == 0.0 { step = 0.1; }
    for j in 2..=n1 {
        for i in 0..n { p[i][j - 1] = bvec[i]; }
        let mut trystep = step;
        while p[j - 2][j - 1] == bvec[j - 2] {
            p[j - 2][j - 1] = bvec[j - 2] + trystep;
            trystep *= 10.0;
        }
        size += trystep;
    }
    let mut oldsize = size;
    let mut calcvert = true;
    let mut own: Vec<f64> = Vec::new();
    loop {
        if calcvert {
            for j in 0..n1 {
                if j + 1 != l {
                    for i in 0..n { bvec[i] = p[i][j]; }
                    fv = fminfn(bvec, f, con)?;
                    if !fv.is_finite() { fv = BIG; }
                    funcount += 1;
                    p[n1 - 1][j] = fv;
                }
            }
            calcvert = false;
        }
        let mut vl = p[n1 - 1][l - 1];
        let mut vh = vl;
        let mut h = l;
        for j in 1..=n1 {
            if j != l {
                fv = p[n1 - 1][j - 1];
                if fv < vl { l = j; vl = fv; }
                if fv > vh { h = j; vh = fv; }
            }
        }
        if vh <= vl + convtol || vl <= abstol { break; }
        if let Some(team) = wide {
            team.centroid(&mut p, h - 1, n, n1, c - 1, &mut own);
        } else {
        for i in 0..n {
            let mut temp = -p[i][h - 1];
            for j in 0..n1 { temp += p[i][j]; }
            p[i][c - 1] = temp / n as f64;
        }
        }
        for i in 0..n { bvec[i] = (1.0 + alpha) * p[i][c - 1] - alpha * p[i][h - 1]; }
        fv = fminfn(bvec, f, con)?;
        if !fv.is_finite() { fv = BIG; }
        funcount += 1;
        let vr = fv;
        if vr < vl {
            // reflection, then an attempt at extension
            p[n1 - 1][c - 1] = fv;
            for i in 0..n {
                fv = gamm * bvec[i] + (1.0 - gamm) * p[i][c - 1];
                p[i][c - 1] = bvec[i];
                bvec[i] = fv;
            }
            fv = fminfn(bvec, f, con)?;
            if !fv.is_finite() { fv = BIG; }
            funcount += 1;
            if fv < vr {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = fv;
            } else {
                for i in 0..n { p[i][h - 1] = p[i][c - 1]; }
                p[n1 - 1][h - 1] = vr;
            }
        } else {
            // reduction
            if vr < vh {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = vr;
            }
            for i in 0..n { bvec[i] = (1.0 - bet) * p[i][h - 1] + bet * p[i][c - 1]; }
            fv = fminfn(bvec, f, con)?;
            if !fv.is_finite() { fv = BIG; }
            funcount += 1;
            if fv < p[n1 - 1][h - 1] {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = fv;
            } else if vr >= vh {
                // shrink
                calcvert = true;
                size = 0.0;
                for j in 0..n1 {
                    if j + 1 != l {
                        for i in 0..n {
                            p[i][j] = bet * (p[i][j] - p[i][l - 1]) + p[i][l - 1];
                            size += (p[i][j] - p[i][l - 1]).abs();
                        }
                    }
                }
                if size < oldsize {
                    oldsize = size;
                } else {
                    // polytope size measure not decreased in shrink
                    fail = 10;
                    break;
                }
            }
        }
        if funcount > maxit { break; }
    }
    let fmin = p[n1 - 1][l - 1];
    let x: Vec<f64> = (0..n).map(|i| p[i][l - 1]).collect();
    if funcount > maxit { fail = 1; }
    Ok((x, fmin, fail, funcount))
}

/// fmingr with numerical derivatives: central differences of the objective at the scaled
/// parameters p.
fn fmingr<F: FnMut(&[f64]) -> f64>(p: &[f64], f: &mut F, con: &OptimControl) -> Result<Vec<f64>, String> {
    let n = p.len();
    let mut x: Vec<f64> = (0..n).map(|i| p[i] * con.parscale[i]).collect();
    let mut df = vec![0.0f64; n];
    for i in 0..n {
        let eps = con.ndeps[i];
        x[i] = (p[i] + eps) * con.parscale[i];
        let val1 = f(&x) / con.fnscale;
        x[i] = (p[i] - eps) * con.parscale[i];
        let val2 = f(&x) / con.fnscale;
        df[i] = (val1 - val2) / (2.0 * eps);
        if !df[i].is_finite() { return Err(format!("non-finite finite-difference value [{}]", i + 1)); }
        x[i] = p[i] * con.parscale[i];
    }
    Ok(df)
}

/// `optimHess(par, fn)`, which `optim(..., hessian = TRUE)` calls at the optimum: the
/// symmetrised matrix of differences of numerical gradients.
pub fn optimhess<F: FnMut(&[f64]) -> f64>(par: &[f64], mut f: F, con: &OptimControl) -> Result<Matrix, String> {
    let npar = par.len();
    if con.parscale.len() != npar { return Err("'parscale' is of the wrong length".to_string()); }
    if con.ndeps.len() != npar { return Err("'ndeps' is of the wrong length".to_string()); }
    let mut ans = Matrix::zeros(npar, npar);
    let mut dpar: Vec<f64> = (0..npar).map(|i| par[i] / con.parscale[i]).collect();
    for i in 0..npar {
        let eps = con.ndeps[i] / con.parscale[i];
        dpar[i] += eps;
        let df1 = fmingr(&dpar, &mut f, con)?;
        dpar[i] -= 2.0 * eps;
        let df2 = fmingr(&dpar, &mut f, con)?;
        for j in 0..npar {
            ans.data[i * npar + j] = con.fnscale * (df1[j] - df2[j]) / (2.0 * eps * con.parscale[i] * con.parscale[j]);
        }
        dpar[i] += eps;
    }
    // now symmetrize
    for i in 0..npar {
        for j in 0..i {
            let tmp = 0.5 * (ans.data[i * npar + j] + ans.data[j * npar + i]);
            ans.data[i * npar + j] = tmp;
            ans.data[j * npar + i] = tmp;
        }
    }
    Ok(ans)
}

/// `optim(par, fn, control = ..., hessian = ...)` with the method "Nelder-Mead". When R
/// stops, the message is in `value`; the warning of a one-dimensional problem is kept.
pub fn optim_nelder_mead<F: FnMut(&[f64]) -> f64>(par: &[f64], f: F, con: &OptimControl, hessian: bool) -> Warned<Result<Optim, String>> {
    optim_nelder_mead_impl(par, f, con, hessian, None)
}

/// The threads `optim_nelder_mead_wide` may use: at most `max`, of which `now()` at a given
/// moment (asked before every centroid), and only for `from` parameters or more.
pub struct Threads<'a> {
    pub max: usize,
    pub now: &'a (dyn Fn() -> usize + Sync),
    pub from: usize,
}

/// `optim_nelder_mead` with the same bits in less time: see `nmmin`, `wide`.
pub fn optim_nelder_mead_wide<F: FnMut(&[f64]) -> f64>(par: &[f64], f: F, con: &OptimControl, hessian: bool, threads: Option<&Threads>) -> Warned<Result<Optim, String>> {
    let one = || 1usize;
    match threads {
        Some(t) if t.max > 1 && par.len() >= t.from => {
            let team = Team::new(t.max - 1, t.now);
            std::thread::scope(|s| {
                for k in 0..t.max - 1 { let team = &team; s.spawn(move || team.helper(k)); }
                // the helpers are sent home when this is left, also by a panic of the objective
                let _home = Home(&team);
                optim_nelder_mead_impl(par, f, con, hessian, Some(&team))
            })
        }
        _ => optim_nelder_mead_impl(par, f, con, hessian, Some(&Team::new(0, &one))),
    }
}

/// How many chains of the centroid advance side by side.
const SIDE: usize = 8;

/// The sums of the centroid for the coordinates lo..hi, appended to `out`:
/// -p[i][h] + p[i][0] + p[i][1] + ... + p[i][n1 - 1], added in this order.
fn centroid_sums(p: &[Vec<f64>], lo: usize, hi: usize, h: usize, n1: usize, out: &mut Vec<f64>) {
    let mut i0 = lo;
    while i0 < hi {
        let rows = &p[i0..(i0 + SIDE).min(hi)];
        let mut temp = [0.0f64; SIDE];
        for (t, row) in temp.iter_mut().zip(rows.iter()) { *t = -row[h]; }
        if rows.len() == SIDE {
            let [r0, r1, r2, r3, r4, r5, r6, r7] = [&rows[0][..n1], &rows[1][..n1], &rows[2][..n1], &rows[3][..n1], &rows[4][..n1], &rows[5][..n1], &rows[6][..n1], &rows[7][..n1]];
            for j in 0..n1 {
                temp[0] += r0[j]; temp[1] += r1[j]; temp[2] += r2[j]; temp[3] += r3[j];
                temp[4] += r4[j]; temp[5] += r5[j]; temp[6] += r6[j]; temp[7] += r7[j];
            }
        } else {
            for (t, row) in temp.iter_mut().zip(rows.iter()) { for j in 0..n1 { *t += row[j]; } }
        }
        out.extend_from_slice(&temp[..rows.len()]);
        i0 += SIDE;
    }
}

/// The threads of the centroid. The helpers sleep until a round is called; in a round the
/// simplex is lent to all (nobody writes to it), the coordinates are taken in blocks by
/// whoever is free (the caller among them, so that a helper that does not get the processor
/// holds nothing up but the one block it took), and the caller writes the centroid when all
/// blocks are done.
struct Team<'a> {
    round: std::sync::Mutex<Round>,
    go: std::sync::Condvar,
    done: std::sync::Condvar,
    p: std::sync::RwLock<Vec<Vec<f64>>>,
    /// The number of the round (upper half) and the next block to take (lower half): a
    /// helper that is late for its round can take nothing of the next.
    next: std::sync::atomic::AtomicU64,
    /// Blocks not yet done.
    left: std::sync::atomic::AtomicUsize,
    /// Of every helper: the blocks it did in this round, and their sums one after the other.
    sums: Vec<std::sync::Mutex<(Vec<usize>, Vec<f64>)>>,
    now: &'a (dyn Fn() -> usize + Sync),
}
#[derive(Clone, Copy)]
struct Round { number: u64, helpers: usize, home: bool, h: usize, n: usize, n1: usize }
struct Home<'a, 'b>(&'a Team<'b>);
impl Drop for Home<'_, '_> {
    fn drop(&mut self) {
        self.0.round.lock().unwrap_or_else(|e| e.into_inner()).home = true;
        self.0.go.notify_all();
    }
}
/// The coordinates of a block.
const BLOCK: usize = 4 * SIDE;
impl<'a> Team<'a> {
    fn new(helpers: usize, now: &'a (dyn Fn() -> usize + Sync)) -> Team<'a> {
        Team { round: std::sync::Mutex::new(Round { number: 0, helpers: 0, home: false, h: 0, n: 0, n1: 0 }), go: std::sync::Condvar::new(), done: std::sync::Condvar::new(),
               p: std::sync::RwLock::new(Vec::new()), next: std::sync::atomic::AtomicU64::new(0), left: std::sync::atomic::AtomicUsize::new(0),
               sums: (0..helpers).map(|_| std::sync::Mutex::new((Vec::new(), Vec::new()))).collect(), now }
    }
    /// The next block of round `number`, if the round is still on and has one.
    fn take(&self, number: u64, blocks: usize) -> Option<usize> {
        use std::sync::atomic::Ordering::SeqCst;
        let mut v = self.next.load(SeqCst);
        loop {
            let block = (v & 0xFFFF_FFFF) as usize;
            if v >> 32 != number || block >= blocks { return None; }
            match self.next.compare_exchange(v, v + 1, SeqCst, SeqCst) { Ok(_) => return Some(block), Err(seen) => v = seen }
        }
    }
    fn helper(&self, k: usize) {
        use std::sync::atomic::Ordering::SeqCst;
        let mut seen = 0u64;
        loop {
            let r = {
                let mut r = self.round.lock().expect("the round");
                while r.number == seen && !r.home { r = self.go.wait(r).expect("the round"); }
                if r.home { return; }
                seen = r.number;
                *r
            };
            // a round that does not use this helper
            if k >= r.helpers { continue; }
            let blocks = r.n.div_ceil(BLOCK);
            while let Some(block) = self.take(r.number, blocks) {
                {
                    // the block is of this round, and the round does not end before it is done
                    let p = self.p.read().expect("the simplex");
                    let mut mine = self.sums[k].lock().expect("the sums");
                    mine.0.push(block);
                    centroid_sums(&p, block * BLOCK, ((block + 1) * BLOCK).min(r.n), r.h, r.n1, &mut mine.1);
                }
                if self.left.fetch_sub(1, SeqCst) == 1 {
                    let _r = self.round.lock().expect("the round");
                    self.done.notify_one();
                }
            }
        }
    }
    /// The centroid of all vertices but `h` into column `c`:
    /// p[i][c] = (-p[i][h] + p[i][0] + ... + p[i][n1 - 1]) / n for every coordinate i.
    fn centroid(&self, p: &mut Vec<Vec<f64>>, h: usize, n: usize, n1: usize, c: usize, own: &mut Vec<f64>) {
        use std::sync::atomic::Ordering::SeqCst;
        own.clear();
        let helpers = if self.sums.is_empty() { 0 } else { (self.now)().saturating_sub(1).min(self.sums.len()) };
        if helpers == 0 {
            centroid_sums(p, 0, n, h, n1, own);
            for i in 0..n { p[i][c] = own[i] / n as f64; }
            return;
        }
        let blocks = n.div_ceil(BLOCK);
        for s in &self.sums { let mut s = s.lock().expect("the sums"); s.0.clear(); s.1.clear(); }
        *self.p.write().expect("the simplex") = std::mem::take(p);
        let number = {
            let mut r = self.round.lock().expect("the round");
            r.number += 1;
            r.helpers = helpers;
            (r.h, r.n, r.n1) = (h, n, n1);
            self.left.store(blocks, SeqCst);
            self.next.store(r.number << 32, SeqCst);
            r.number
        };
        self.go.notify_all();
        let mut own_blocks: Vec<usize> = Vec::new();
        {
            let q = self.p.read().expect("the simplex");
            while let Some(block) = self.take(number, blocks) {
                own_blocks.push(block);
                centroid_sums(&q, block * BLOCK, ((block + 1) * BLOCK).min(n), h, n1, own);
                self.left.fetch_sub(1, SeqCst);
            }
        }
        {
            let mut r = self.round.lock().expect("the round");
            while self.left.load(SeqCst) > 0 { r = self.done.wait(r).expect("the round"); }
        }
        let mut q = self.p.write().expect("the simplex");
        {
            let mut put = |blocks_done: &[usize], sums: &[f64]| {
                let mut at = 0;
                for &block in blocks_done {
                    for i in block * BLOCK..((block + 1) * BLOCK).min(n) { q[i][c] = sums[at] / n as f64; at += 1; }
                }
            };
            put(&own_blocks, own);
            for s in &self.sums { let s = s.lock().expect("the sums"); put(&s.0, &s.1); }
        }
        *p = std::mem::take(&mut *q);
    }
}

fn optim_nelder_mead_impl<F: FnMut(&[f64]) -> f64>(par: &[f64], mut f: F, con: &OptimControl, hessian: bool, wide: Option<&Team>) -> Warned<Result<Optim, String>> {
    let npar = par.len();
    let mut warnings = Vec::new();
    if npar == 1 && con.warn_1d_nelder_mead {
        warnings.push("one-dimensional optimization by Nelder-Mead is unreliable:\nuse \"Brent\" or optimize() directly".to_string());
    }
    let value = (|| {
        if con.parscale.len() != npar { return Err("'parscale' is of the wrong length".to_string()); }
        if con.maxit <= 0 {
            // nmmin evaluates the function and returns without setting the result vector:
            // R then returns memory that was never written
            return Err("optim with maxit <= 0 returns uninitialised memory in R and is not reproduced".to_string());
        }
        let mut dpar: Vec<f64> = (0..npar).map(|i| par[i] / con.parscale[i]).collect();
        let (opar, val, fail, fncount) = nmmin(&mut dpar, &mut f, con, wide)?;
        let best: Vec<f64> = (0..npar).map(|i| opar[i] * con.parscale[i]).collect();
        let h = if hessian { Some(optimhess(&best, &mut f, con)?) } else { None };
        Ok(Optim { par: best, value: val * con.fnscale, counts: fncount, convergence: fail, hessian: h })
    })();
    Warned { value, warnings }
}
