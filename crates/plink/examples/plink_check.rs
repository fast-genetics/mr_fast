// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! A command line on the port, to compare it with the originals on inputs of one's own
//! (the comparisons themselves are scripts outside the crate; PLINK and R are only needed
//! for those).
//!
//!   plink_check clump BFILE FILE KB P1 R2 OUT     as plink --bfile BFILE --clump FILE --clump-kb KB --clump-p1 P1 --clump-r2 R2 --out OUT
//!                                                 (writes OUT.clumped and OUT.portlog, prints the exit status)
//!   plink_check r BFILE FILE OUT                  as plink --bfile BFILE --extract FILE --r square --keep-allele-order --out OUT
//!   plink_check ld_clump BFILE IN.tsv KB R2 P     ieugwasr::ld_clump on a table with the columns rsid, pval, id: prints id and rsid of the rows kept
//!   plink_check ld_clump_local BFILE IN.tsv KB R2 P
//!   plink_check numbers                           reads doubles as hexadecimal bit patterns, prints R's write.table text,
//!                                                 R's format() text, PLINK's two formats
//!   plink_check strtod                            reads texts, prints the bits R's read.table gives them
//!
//! The environment variable MR_FAST_RUN chooses the path of the first four: `plain`, or a
//! number of threads for the fast path (default: the fast path on four threads).
use fast_base::{Table, Value};
use mr_plink::{numfmt, rnum, Panel, Run};
use std::io::{BufRead, Write};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let run = match std::env::var("MR_FAST_RUN").ok().as_deref() {
        Some("plain") => Run::PLAIN,
        Some(n) => Run::new(n.parse().expect("MR_FAST_RUN: plain or a number of threads"), false),
        None => Run::new(4, false),
    };
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    match a.get(1).map(|s| s.as_str()) {
        Some("clump") => {
            let panel = Panel::open_with(&a[2], run);
            let input = std::fs::read(&a[3]).expect("the --clump file");
            let res = mr_plink::plink_clump_with(panel.as_ref(), &input, &a[3], &a[7], &a[4], &a[5], &a[6], run, None);
            if let Some(c) = &res.clumped { std::fs::write(format!("{}.clumped", a[7]), c).unwrap(); }
            std::fs::write(format!("{}.portlog", a[7]), res.log.join("\n") + "\n").unwrap();
            writeln!(out, "{}", res.status).unwrap();
        }
        Some("r") => {
            let panel = Panel::open_with(&a[2], run);
            let input = std::fs::read(&a[3]).expect("the --extract file");
            let res = mr_plink::plink_r_square_with(panel.as_ref(), &input, &a[4], run).0;
            if let Some(c) = &res.ld { std::fs::write(format!("{}.ld", a[4]), c).unwrap(); }
            std::fs::write(format!("{}.portlog", a[4]), res.log.join("\n") + "\n").unwrap();
            writeln!(out, "{}", res.status).unwrap();
        }
        Some(which @ ("ld_clump" | "ld_clump_local")) => {
            let panel = Panel::open_with(&a[2], run).unwrap_or_else(|s| panic!("{:?}", s));
            let dat = Table::read(std::path::Path::new(&a[3])).unwrap().typed(&["pval".to_string()].into_iter().collect());
            // rsid and id stay text whatever they look like
            let mut dat = dat;
            let t = Table::read(std::path::Path::new(&a[3])).unwrap();
            for (name, v) in dat.cols.iter_mut() {
                if name == "rsid" || name == "id" { *v = Value::Str(t.col(name).unwrap().iter().map(|s| Some(s.clone())).collect(), None); }
            }
            let (kb, r2, p): (f64, f64, f64) = (a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap());
            let res = if which == "ld_clump" { mr_plink::ld_clump_run(&dat, kb, r2, p, &panel, run) } else { mr_plink::ld_clump_local_run(&dat, kb, r2, p, Ok(&panel), run).0 };
            for w in &res.warnings { eprintln!("WARNING {w}"); }
            match res.value {
                Ok(Value::Frame(f)) => {
                    let col = |n: &str| match f.get(n) { Some(Value::Str(s, _)) => s.clone(), _ => vec![None; f.nrow()] };
                    let (id, rsid) = (col("id"), col("rsid"));
                    for i in 0..f.nrow() { writeln!(out, "{}\t{}", id[i].clone().unwrap_or_default(), rsid[i].clone().unwrap_or_default()).unwrap(); }
                }
                Ok(_) => {}
                Err(e) => { eprintln!("ERROR {e}"); std::process::exit(1); }
            }
        }
        Some("numbers") => {
            for line in std::io::stdin().lock().lines() {
                let x = f64::from_bits(u64::from_str_radix(line.unwrap().trim(), 16).unwrap());
                let (mut g, mut p3) = (Vec::new(), Vec::new());
                numfmt::dtoa_g(x, &mut g);
                numfmt::dtoa_g_wxp3(x, 10, &mut p3);
                writeln!(out, "{}\t{}\t{}\t{}\t{}", rnum::encode_real(x, 15), rnum::encode_real(x, 7), rnum::as_character(x), String::from_utf8_lossy(&g), String::from_utf8_lossy(&p3)).unwrap();
            }
        }
        Some("strtod") => {
            for line in std::io::stdin().lock().lines() {
                let line = line.unwrap();
                writeln!(out, "{:016x}", rnum::r_strtod(line.as_bytes(), true).0.to_bits()).unwrap();
            }
        }
        _ => { eprintln!("see the head of examples/plink_check.rs"); std::process::exit(2); }
    }
}
