// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The binary `mr_fast`: see `mr_fast_cli` (src/lib.rs) and `mr_fast --help`.
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (status, _) = mr_fast_cli::run(&args, false);
    std::process::exit(status);
}
