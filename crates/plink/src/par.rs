// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Work on several threads whose results come back in the order of the work, so that nothing
//! that is written depends on the number of threads. Follows no original.
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// `work(i)` for every i below `n` on at most `threads` threads; the results in the order of i.
pub(crate) fn map<T: Send>(n: usize, threads: usize, work: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let threads = threads.min(n);
    if threads <= 1 { return (0..n).map(work).collect(); }
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(n));
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                let mut mine: Vec<(usize, T)> = Vec::new();
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n { break; }
                    mine.push((i, work(i)));
                }
                results.lock().unwrap().extend(mine);
            });
        }
    });
    let mut r = results.into_inner().unwrap();
    r.sort_by_key(|x| x.0);
    r.into_iter().map(|x| x.1).collect()
}

/// The numbers below `n` cut into at most `pieces` stretches of about the same length, none
/// shorter than `least` unless it is the only one.
pub(crate) fn stretches(n: usize, pieces: usize, least: usize) -> Vec<(usize, usize)> {
    let pieces = pieces.min(n / least.max(1)).max(1);
    (0..pieces).map(|k| (n * k / pieces, n * (k + 1) / pieces)).collect()
}
