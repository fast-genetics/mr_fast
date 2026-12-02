// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The calls of the methods on threads, with the one random stream of the original. Follows
//! no original: `mr()`, `mr_heterogeneity()`, `mr_singlesnp()` and `mr_leaveoneout()` of
//! TwoSampleMR 0.7.14 (R/mr.R, R/heterogeneity.R, R/singlesnp.R, R/leaveoneout.R) call one
//! method after the other, and every method that draws takes its numbers from R's global
//! stream where the call before it left off (docs/ORIGINALS.md, "Where the originals draw").
//!
//! A function of the port is therefore run three times over the same code:
//!
//! 1. listing: every call of a method is noted with its data, and the method is asked how
//!    many uniform numbers it would take from the stream (it runs up to its draws and
//!    returns; see `Ctx::counting`). Nothing is drawn.
//! 2. the calls are made on threads, each on a copy of the generator advanced to where the
//!    calls before it end by that count. A call returns with the state it left; that state
//!    must be the one the next call was started from, for every call. If one is not (the
//!    count of a method was wrong), everything is thrown away, the caller is told, and the
//!    function runs on the plain path: a mistake in the layout costs time, never a result.
//! 3. handing out: the function runs again and takes the results in the order of its calls,
//!    so that warnings, errors, rows and the state of the stream are those of the plain path.
//!    An error stops it where it stops the original, with the stream as that call left it.
use crate::mr::{Corrected, Ctx, Effects, Method, MethodResult, Parameters, Speed};
use fast_base::{Outcome, Value};
use mr_fixes::Fixes;
use fast_rlib::rng::Rng;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// One call of a method.
pub(crate) struct Job {
    /// Its data, shared with the calls before it on the same data (the methods of a pair).
    x: Arc<Effects>,
    m: Method,
    par: Parameters,
    /// The uniform numbers it takes from the stream.
    uniforms: u64,
    /// It uses the threads itself and is run alone.
    heavy: bool,
}

/// What a call left: its value or error, its warnings, and the generator where an error
/// stopped it.
pub(crate) struct Done {
    result: Result<MethodResult, String>,
    warnings: Vec<String>,
    /// What the changes of the default mode did in this call (`Ctx::notes`).
    notes: Vec<String>,
    end: Option<Rng>,
}

pub(crate) enum Plan {
    /// The plain path: a call is made where it stands.
    Direct,
    /// The calls, and how many numbers their data hold together.
    Listing(Vec<Job>, usize),
    HandingOut { done: std::vec::IntoIter<Done>, taken: usize, stopped: bool, short: bool },
}

/// `Effects::call` when the calls are listed or handed out.
pub(crate) fn call(x: &Effects, m: Method, par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    let Ctx { rng, warnings, notes, plan, fixes, .. } = ctx;
    match plan {
        Plan::Direct => unreachable!("a direct call is made by Effects::call"),
        Plan::Listing(jobs, held) => {
            let mut c = Ctx::with(rng, Plan::Direct);
            c.fixes = *fixes;
            c.count = Some(0);
            // what the method returns here is not its result
            let _ = x.direct(m, par, &mut c);
            let data = match jobs.last() {
                Some(last) if same(&last.x, x) => last.x.clone(),
                _ => { *held += 4 * x.b_exp.len(); Arc::new(x.clone()) }
            };
            jobs.push(Job { x: data, m, par: par.clone(), uniforms: c.count.unwrap_or(0), heavy: c.heavy });
            // every element is there, so that the function goes on to its next call
            Ok(MethodResult { q: Some([crate::ops::NA; 3]), egger: Some([crate::ops::NA; 3]), adj: Some([crate::ops::NA; 3]), ..MethodResult::na() })
        }
        Plan::HandingOut { done, taken, stopped, short } => match done.next() {
            Some(d) => {
                *taken += 1;
                warnings.extend(d.warnings);
                notes.extend(d.notes);
                if let Some(end) = d.end { **rng = end; *stopped = true; }
                d.result
            }
            None => { *short = true; Err("mr_fast: a call that was not listed".to_string()) }
        },
    }
}

/// The same data, bit for bit.
fn same(a: &Effects, b: &Effects) -> bool {
    let eq = |x: &[f64], y: &[f64]| x.len() == y.len() && x.iter().zip(y).all(|(u, v)| u.to_bits() == v.to_bits());
    eq(&a.b_exp, &b.b_exp) && eq(&a.b_out, &b.b_out) && eq(&a.se_exp, &b.se_exp) && eq(&a.se_out, &b.se_out)
}

/// The numbers the listed calls may hold together (1 GB). `mr_leaveoneout` lists one call
/// per variant, each with all the other variants; beyond this the plain path is taken,
/// which holds one call at a time.
const HELD: usize = 1 << 27;

/// Why the calls were not run on threads.
enum Not {
    /// The plain path is to be taken, and there is nothing to say.
    TooLarge,
    /// The layout did not check: the caller is told.
    Wrong(String),
}

/// What tells two states of the generator apart: the next numbers. All the states compared
/// here are places in the stream of one seed, and two places with the same eight numbers
/// (256 bits) are the same place.
fn fingerprint(rng: &Rng) -> [u64; 8] {
    let mut c = rng.clone();
    std::array::from_fn(|_| c.unif_rand().to_bits())
}

/// One call from the state `start`, with the shortcuts that keep the result.
fn run_one(job: &Job, start: &Rng, threads: usize, idle: Option<&AtomicUsize>, fixes: Fixes) -> (Done, [u64; 8]) {
    let mut rng = start.clone();
    let mut ctx = Ctx::with(&mut rng, Plan::Direct);
    ctx.fast = true;
    ctx.threads = threads;
    ctx.idle = idle;
    ctx.fixes = fixes;
    let result = job.x.direct(job.m, &job.par, &mut ctx);
    let warnings = std::mem::take(&mut ctx.warnings);
    let notes = std::mem::take(&mut ctx.notes);
    let print = fingerprint(&rng);
    (Done { end: if result.is_err() { Some(rng) } else { None }, result, warnings, notes }, print)
}

/// How many calls are laid out and run at a time (a state of the generator is 2.5 kB).
const BATCH: usize = 512;

/// The calls on threads. Returns the results up to the first error, and the state of the
/// stream after the last call; or what did not check.
fn run_jobs(jobs: &[Job], rng: &Rng, threads: usize, fixes: Fixes) -> Result<(Vec<Done>, Rng), Not> {
    let mut layout = rng.clone();
    let mut done: Vec<Done> = Vec::with_capacity(jobs.len());
    for batch in jobs.chunks(BATCH) {
        // the layout: where each call starts, and what the stream looks like where it ends
        let mut starts: Vec<Rng> = Vec::with_capacity(batch.len());
        let mut ends: Vec<[u64; 8]> = Vec::with_capacity(batch.len());
        for job in batch {
            starts.push(layout.clone());
            for _ in 0..job.uniforms { layout.unif_rand(); }
            ends.push(fingerprint(&layout));
        }
        let light: Vec<usize> = (0..batch.len()).filter(|&i| !batch[i].heavy).collect();
        let mut results: Vec<Option<(Done, [u64; 8])>> = (0..batch.len()).map(|_| None).collect();
        let heavy: Vec<usize> = (0..batch.len()).filter(|&i| batch[i].heavy).collect();
        // the calls that use the threads themselves run one after the other on this thread,
        // the others beside them on the rest of the threads; a thread that finds no call
        // left is counted, and a call that uses threads takes those that are counted
        let workers = if heavy.is_empty() { threads.min(light.len()) } else { (threads - 1).min(light.len()) };
        if workers <= 1 && heavy.is_empty() {
            for &i in &light { results[i] = Some(run_one(&batch[i], &starts[i], 1, None, fixes)); }
        } else {
            let next = AtomicUsize::new(0);
            let idle = AtomicUsize::new(threads - 1 - if heavy.is_empty() { 0 } else { workers });
            let (parts, own): (Vec<Vec<(usize, (Done, [u64; 8]))>>, Vec<(usize, (Done, [u64; 8]))>) = std::thread::scope(|s| {
                let handles: Vec<_> = (0..workers).map(|_| s.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= light.len() { break; }
                        let i = light[k];
                        mine.push((i, run_one(&batch[i], &starts[i], 1, None, fixes)));
                    }
                    idle.fetch_add(1, Ordering::Relaxed);
                    mine
                })).collect();
                // with one thread there is no other thread for the other calls
                let mut own: Vec<_> = if workers == 0 { light.iter().map(|&i| (i, run_one(&batch[i], &starts[i], 1, None, fixes))).collect() } else { Vec::new() };
                own.extend(heavy.iter().map(|&i| (i, run_one(&batch[i], &starts[i], threads, Some(&idle), fixes))));
                (handles.into_iter().map(|h| h.join().expect("a thread of the calls")).collect(), own)
            });
            for (i, r) in parts.into_iter().flatten().chain(own) { results[i] = Some(r); }
        }
        for (i, r) in results.into_iter().enumerate() {
            let (d, print) = r.expect("every call was run");
            let stop = d.result.is_err();
            // a call that stopped with an error is the last one: what it drew is its own matter
            if !stop && print != ends[i] {
                return Err(Not::Wrong(format!("the layout of the random stream did not check at call {} of {}", done.len() + 1, jobs.len())));
            }
            done.push(d);
            if stop { return Ok((done, layout)); }
        }
    }
    Ok((done, layout))
}

/// A function of the port (`inner`: its calls of methods go through `Effects::call`) on the
/// plain path, or laid out and on threads with the same outcome. The second value is a line
/// for the user when the layout did not check and the plain path was taken.
pub(crate) fn drive(rng: &mut Rng, speed: &Speed, inner: &dyn Fn(&mut Ctx) -> Result<Value, String>) -> (Outcome, Option<String>) {
    let c = drive_fixes(rng, speed, Fixes::none(), inner);
    (c.outcome, c.layout)
}

/// The same with the changes of the default mode that `fixes` holds. What they did comes
/// back in `notes`, in the order of the calls, on the plain path and on threads alike.
pub(crate) fn drive_fixes(rng: &mut Rng, speed: &Speed, fixes: Fixes, inner: &dyn Fn(&mut Ctx) -> Result<Value, String>) -> Corrected {
    let mut layout = None;
    if !speed.plain {
        match planned(rng, speed, fixes, inner) {
            Ok((outcome, notes)) => return Corrected { outcome, notes, layout: None },
            Err(Not::TooLarge) => {}
            Err(Not::Wrong(why)) => layout = Some(format!("{why}: the call is run again on the plain path")),
        }
    }
    let mut ctx = Ctx::new(rng);
    ctx.fixes = fixes;
    let value = inner(&mut ctx);
    Corrected { outcome: Outcome { warnings: ctx.warnings, value }, notes: ctx.notes, layout }
}

fn planned(rng: &mut Rng, speed: &Speed, fixes: Fixes, inner: &dyn Fn(&mut Ctx) -> Result<Value, String>) -> Result<(Outcome, Vec<String>), Not> {
    // 1. the calls (the generator is not drawn from)
    let mut state = rng.clone();
    let jobs = {
        let mut ctx = Ctx::with(&mut state, Plan::Listing(Vec::new(), 0));
        ctx.fixes = fixes;
        let _ = inner(&mut ctx);
        match ctx.plan { Plan::Listing(jobs, held) if held <= HELD => jobs, Plan::Listing(..) => return Err(Not::TooLarge), _ => unreachable!() }
    };
    // 2. on threads
    let (done, end) = run_jobs(&jobs, rng, speed.threads, fixes)?;
    let run = done.len();
    // 3. in their order
    let mut ctx = Ctx::with(&mut state, Plan::HandingOut { done: done.into_iter(), taken: 0, stopped: false, short: false });
    ctx.fixes = fixes;
    let value = inner(&mut ctx);
    let Plan::HandingOut { taken, stopped, short, .. } = ctx.plan else { unreachable!() };
    if short { return Err(Not::Wrong("the function made a call that was not listed".to_string())); }
    let warnings = ctx.warnings;
    let notes = ctx.notes;
    // the stream after the last call the function made
    if !stopped {
        if taken == run && run == jobs.len() {
            state = end;
        } else {
            // it stopped between two calls: the stream is where the calls it made end
            state = rng.clone();
            for job in &jobs[..taken] { for _ in 0..job.uniforms { state.unif_rand(); } }
        }
    }
    *rng = state;
    Ok((Outcome { warnings, value }, notes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ops::NA;

    /// A method that draws, warns, and leaves a note when the set holds any change (no change
    /// of the default mode reaches a method now, so the note is the test's own).
    fn noting(b_exp: &[f64], _b_out: &[f64], _se_exp: &[f64], _se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
        if let Some(c) = ctx.count.as_mut() { *c += 2 * b_exp.len() as u64; return Ok(MethodResult::na()); }
        let mut b = 0.0;
        for _ in 0..2 * b_exp.len() { b += ctx.rng.unif_rand(); }
        ctx.warn(format!("a warning of {} variants", b_exp.len()));
        if !ctx.fixes.is_none() { ctx.notes.push(format!("mr_fast: test: a note of {} variants", b_exp.len())); }
        if b_exp.len() == 9 { return Err("nine variants".to_string()); }
        Ok(MethodResult { b, se: NA, pval: NA, nsnp: b_exp.len() as f64, q: None, egger: None, adj: None })
    }

    /// The notes of the calls come back in the order of the calls, with the warnings, on the
    /// plain path and on threads alike, up to the call that stops; without a change there
    /// is none.
    #[test]
    fn notes_are_those_of_the_plain_path() {
        for stop in [false, true] {
            let sizes: Vec<usize> = (1..40).filter(|n| stop || *n != 9).collect();
            let inner = |ctx: &mut Ctx| -> Result<Value, String> {
                let mut out = Vec::new();
                for &n in &sizes {
                    let x = Effects { b_exp: vec![n as f64; n], b_out: vec![1.0; n], se_exp: vec![1.0; n], se_out: vec![1.0; n] };
                    out.push(x.call(noting, &Parameters::default(), ctx)?.b);
                }
                Ok(Value::dbl(out))
            };
            for fixes in [Fixes::none(), Fixes::all(), Fixes::none().with(mr_fixes::STEIGER_P_ZERO)] {
                let run = |speed: Speed| { let mut rng = Rng::set_seed(3); let c = drive_fixes(&mut rng, &speed, fixes, &inner); (c, fingerprint(&rng)) };
                let (plain, end) = run(Speed::plain());
                assert_eq!(plain.outcome.value.is_err(), stop);
                assert_eq!(plain.notes.len(), if fixes.is_none() { 0 } else { plain.outcome.warnings.len() });
                assert_eq!(plain.outcome.warnings.len(), if stop { 9 } else { sizes.len() });
                for threads in [1, 4] {
                    let (fast, fast_end) = run(Speed::new(false, threads));
                    assert_eq!(fast, plain);
                    assert_eq!(fast_end, end);
                    assert_eq!(fast.layout, None);
                }
            }
        }
    }
}
