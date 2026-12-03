// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The command line of mr_fast: one binary whose commands read tab-separated tables, call the
//! ports of the originals (`mr_tsmr`, `mr_presso`, `mr_mv`, `mr_plink`) and write tables. It
//! follows no original and computes nothing: the interface is docs/INTERFACE.md, and its
//! conventions are those of the sister tools susie_fast and cojo_fast.
pub mod args;
pub mod commands;
pub mod corrected;
pub mod mode;
pub mod readback;
pub mod selftest;
pub mod session;
pub mod tables;

use session::{Session, USAGE};

/// Run one command line (without the name of the program). Returns the exit status.
pub fn run(args: &[String], quiet: bool) -> (i32, Session) {
    let mut s = Session::new(quiet, args);
    let rest = if args.is_empty() { args } else { &args[1..] };
    let help = rest.iter().any(|a| a == "--help" || a == "-h");
    let (name, command, text): (&str, fn(&[String], &mut Session) -> Result<(), String>, &str) = match args.first().map(|s| s.as_str()) {
        Some("harmonise") => ("harmonise", commands::harmonise, commands::HARMONISE_HELP),
        Some("mr") => ("mr", commands::mr, commands::MR_HELP),
        Some("presso") => ("presso", commands::presso, commands::PRESSO_HELP),
        Some("mv") => ("mv", commands::mv, commands::MV_HELP),
        Some("clump") => ("clump", commands::clump, commands::CLUMP_HELP),
        Some("ld") => ("ld", commands::ld, commands::LD_HELP),
        Some("selftest") => {
            if help { println!("mr_fast selftest: small inputs and what the originals returned on them, compiled into the binary,\nrun through the commands in the exact mode and compared on the bits; then the default mode on the\nsame inputs: each pair must be what the exact mode gives for it alone with the seed of the pair; and each\ncorrection on a small case of its own, where the default mode must give the right value.\nPrints 'selftest: ok' or what differs.\n\noptions\n  --keep DIR   leave the inputs and outputs in DIR"); return (0, s); }
            return (selftest::selftest(rest), s);
        }
        Some("changes") => { print!("{}", mode::changes_text()); return (0, s); }
        Some("--version") | Some("version") => { println!("mr_fast {}", env!("CARGO_PKG_VERSION")); return (0, s); }
        Some("--help") | Some("-h") | Some("help") => { print!("{}", commands::USAGE); return (0, s); }
        Some(other) => { eprint!("mr_fast: unknown command '{other}'\n\n{}", commands::USAGE); return (USAGE, s); }
        None => { eprint!("{}", commands::USAGE); return (USAGE, s); }
    };
    if help { print!("{text}"); return (0, s); }
    if let Err(message) = command(rest, &mut s) {
        if !quiet { eprintln!("mr_fast {name}: {message}"); }
        s.messages.push(session::Message::Error(format!("mr_fast {name}: {message}")));
        s.status = USAGE;
    }
    (s.status, s)
}
