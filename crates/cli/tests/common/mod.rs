// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Shared by the tests of the command line: running the built binary, and a pool of threads
//! for the many runs of an answer key.
#![allow(dead_code)]
use mr_fast_cli::readback::Ran;
use mr_fast_cli::session::parse_messages;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// A directory for the outputs of a test, emptied first.
pub fn scratch(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch directory");
    d
}

pub fn strs(v: &[&str]) -> Vec<String> { v.iter().map(|s| s.to_string()).collect() }

/// The binary on one command line: its exit status, stdout and stderr.
pub fn run_raw(args: &[String]) -> (i32, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mr_fast")).args(args).stdin(std::process::Stdio::null()).output().expect("the binary mr_fast");
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stdout).into_owned(), String::from_utf8_lossy(&o.stderr).into_owned())
}

/// The same, with the messages of the originals read from stderr; `--out out` is added.
pub fn run(args: &[String], out: &str) -> (Ran, String) {
    let mut args = args.to_vec();
    args.extend(strs(&["--out", out]));
    let (status, _, stderr) = run_raw(&args);
    (Ran { status, messages: parse_messages(&stderr), out: out.to_string() }, stderr)
}

/// `work(i)` for every i below `n`, on all cores; the results in the order of i.
pub fn parallel<T: Send>(n: usize, work: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map(|t| t.get()).unwrap_or(1);
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= n { break; }
                let r = work(i);
                results.lock().unwrap().push((i, r));
            });
        }
    });
    let mut r = results.into_inner().unwrap();
    r.sort_by_key(|x| x.0);
    r.into_iter().map(|x| x.1).collect()
}
