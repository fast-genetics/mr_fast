// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! A PLINK 1 binary fileset (`.bed`, `.bim`, `.fam`) as PLINK 1.9 loads it. Follows
//! plink_data.c (`load_bim`, `load_fam`), plink_common.c (`get_chrom_code_raw`,
//! `populate_id_htable`), plink_misc.c (`calc_plink_maxsnp`), plink_filter.c
//! (`calc_freqs_and_hwe`, for the allele PLINK counts) and plink.c (the checks of the `.bed`
//! file, `calc_marker_reverse_bin`).
//!
//! What is loaded: variants on chromosomes 0 to 22, in the order of the file; a variant with
//! a negative position is left out, as PLINK leaves it out. A fileset with a variant on X, Y,
//! XY or MT, a header line, or a `.bed` file that is not variant-major can be opened, but the
//! computations refuse it with a message (`not_ported`): the sex-dependent rules of PLINK for
//! those chromosomes are not ported.
//!
//! `Panel::open` is the plain path. `Panel::open_with` with a `Run` that is not plain gives
//! the same panel faster (the second half of this file): the `.bim` file is read and parsed in
//! pieces on several threads when every line of it is an ordinary one, and the plain path
//! takes over as soon as one is not, so that everything PLINK says of an unusual file comes
//! from the code that follows PLINK. Genotypes are then decoded 32 samples at a time.
use crate::numfmt::scan_double;
use crate::wrap::wordwrap;
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::sync::Mutex;

/// PLINK stopped: its exit status and the lines it wrote to the log before stopping.
#[derive(Clone, Debug, PartialEq)]
pub struct Stop {
    pub status: i32,
    pub log: Vec<String>,
}
impl Stop {
    /// A message as PLINK logs it: wrapped at 79 columns, one entry per line.
    pub fn new(status: i32, message: &str) -> Stop { Stop { status, log: wordwrap(message) } }
}

/// Strings stored end to end (the names and alleles of millions of variants).
#[derive(Default)]
struct Pool {
    data: Vec<u8>,
    off: Vec<u32>,
}
impl Pool {
    fn push(&mut self, s: &[u8]) { self.off.push(self.data.len() as u32); self.data.extend_from_slice(s); }
    fn get(&self, i: usize) -> &[u8] {
        let a = self.off[i] as usize;
        let b = if i + 1 < self.off.len() { self.off[i + 1] as usize } else { self.data.len() };
        &self.data[a..b]
    }
}

/// The variants of one chromosome as they stand together in the file: PLINK's
/// `chrom_file_order` and `chrom_fo_vidx_start`, in the numbering of the loaded variants.
#[derive(Clone, Copy, Debug)]
pub struct Block {
    pub chrom: u8,
    pub start: usize,
    pub end: usize,
}

/// The genotypes of one variant among the founders, as three sets of samples (one bit per
/// sample, in words of 64): two copies of the first allele (`.bed` code 00), one copy (10),
/// none (11). A sample with a missing call (01) is in none of them.
#[derive(Clone, Debug)]
pub struct Geno {
    pub hom1: Vec<u64>,
    pub het: Vec<u64>,
    pub hom2: Vec<u64>,
}
impl Geno {
    /// The alleles exchanged: what PLINK's `reverse_loadbuf` does to the codes 00 and 11.
    pub fn reversed(self) -> Geno { Geno { hom1: self.hom2, het: self.het, hom2: self.hom1 } }
}

pub struct Panel {
    prefix: String,
    n_lines: usize,
    uidx: Vec<u32>,
    chrom: Vec<u8>,
    pos: Vec<u32>,
    ids: Pool,
    a1: Pool,
    a2: Pool,
    blocks: Vec<Block>,
    block_of: Vec<u16>,
    max_id_len: usize,
    unsorted_bp: bool,
    n_samples: usize,
    founder: Vec<u64>,
    founder_ct: usize,
    sex: (usize, usize, usize),
    pheno_without_sex: bool,
    bed: Mutex<File>,
    /// A second handle on the `.bed` file for reads at a given offset from several threads.
    bed_at: Option<File>,
    bed_stop: Option<Stop>,
    not_ported: Option<String>,
    table: Vec<u32>,
    /// The table of names of the fast path; `table` is then empty.
    parts: Option<Names>,
    /// The names and alleles of the fast path; `ids`, `a1` and `a2` are then empty.
    text: Option<Text>,
    dups: HashMap<u32, Vec<u32>>,
    first_dup: Option<u32>,
}

fn hash(s: &[u8]) -> u64 {
    // FNV-1a; the table is only a way to find a name, its order is never seen
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s { h ^= b as u64; h = h.wrapping_mul(0x100000001b3); }
    h ^ (h >> 29)
}

/// The tokens of a line as PLINK's loaders see them: runs of characters above the space,
/// separated by spaces and tabs; any other character up to the space ends the line.
pub(crate) fn tokens(line: &[u8]) -> Vec<&[u8]> {
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        while i < line.len() && (line[i] == b' ' || line[i] == b'\t') { i += 1; }
        if i >= line.len() || line[i] <= 32 { break; }
        let s = i;
        while i < line.len() && line[i] > 32 { i += 1; }
        out.push(&line[s..i]);
    }
    out
}

/// `get_chrom_code_raw` for the names this port loads: Ok(0..=26) for a human chromosome
/// (23 to 26 are X, Y, XY, MT), Err(true) for a name PLINK accepts only with
/// --allow-extra-chr, Err(false) for a number PLINK never accepts.
fn chrom_code(name: &[u8]) -> Result<u8, bool> {
    let mut s = name;
    if !s.is_empty() && (s[0] & 0xdf) == b'C' {
        if s.len() >= 3 && (s[1] & 0xdf) == b'H' && (s[2] & 0xdf) == b'R' { s = &s[3..]; } else { return Err(true); }
    }
    let letter = |c: u8| match c & 0xdf { b'X' => Ok(23u8), b'Y' => Ok(24), b'M' => Ok(26), _ => Err(true) };
    match s.len() {
        1 => if s[0].is_ascii_digit() { Ok(s[0] - b'0') } else { letter(s[0]) },
        2 => {
            if s[0].is_ascii_digit() {
                if s[1].is_ascii_digit() {
                    let v = (s[0] - b'0') * 10 + (s[1] - b'0');
                    if v <= 26 { Ok(v) } else { Err(false) }
                } else if s[0] == b'0' { letter(s[1]) } else { Err(true) }
            } else {
                match (s[0] & 0xdf, s[1]) {
                    (b'X', b'Y') | (b'X', b'y') => Ok(25),
                    (b'M', b'T') | (b'M', b't') => Ok(26),
                    _ => Err(true),
                }
            }
        }
        _ => Err(true),
    }
}

/// `scan_int_abs_defcap`: the decimal integer at the start of the token, of absolute value at
/// most 2^31 - 2. A sign is allowed and one digit is needed; the number ends at the first
/// character that is not a digit, whatever it is ("12x" is 12).
fn scan_pos(tok: &[u8]) -> Option<i32> {
    let (neg, digits) = match tok.first() { Some(b'-') => (true, &tok[1..]), Some(b'+') => (false, &tok[1..]), _ => (false, tok) };
    if !digits.first().is_some_and(|c| c.is_ascii_digit()) { return None; }
    let mut v: i64 = 0;
    for &c in digits {
        if !c.is_ascii_digit() { break; }
        v = v * 10 + (c - b'0') as i64;
        if v > 0x7ffffffe { return None; }
    }
    Some(if neg { -v as i32 } else { v as i32 })
}

impl Panel {
    /// Open the fileset `prefix`.bed/.bim/.fam and load its variant and sample tables. An
    /// error is how PLINK stops when a file is missing or malformed.
    pub fn open(prefix: &str) -> Result<Panel, Stop> {
        // PLINK opens the .bed file first, then reads the .bim and the .fam
        let bed = File::open(format!("{prefix}.bed")).map_err(|_| {
            let tail = [".bed.bed", ".bim.bed", ".fam.bed"].iter().any(|t| format!("{prefix}.bed").ends_with(t) && prefix.len() + 4 > 8);
            if tail { Stop::new(2, &format!("Error: Failed to open {prefix}.bed. (--bfile expects a filename *prefix*; '.bed', '.bim', and '.fam' are automatically appended.)\n")) }
            else { Stop::new(2, &format!("Error: Failed to open {prefix}.bed.\n")) }
        })?;
        let bim = std::fs::read(format!("{prefix}.bim")).map_err(|_| Stop::new(2, &format!("Error: Failed to open {prefix}.bim.\n")))?;
        let mut p = Panel {
            prefix: prefix.to_string(), n_lines: 0, uidx: Vec::new(), chrom: Vec::new(), pos: Vec::new(),
            ids: Pool::default(), a1: Pool::default(), a2: Pool::default(), blocks: Vec::new(), block_of: Vec::new(),
            max_id_len: 0, unsorted_bp: false, n_samples: 0, founder: Vec::new(), founder_ct: 0, sex: (0, 0, 0), pheno_without_sex: false,
            bed: Mutex::new(bed), bed_at: None, bed_stop: None, not_ported: None, table: Vec::new(), parts: None, text: None, dups: HashMap::new(), first_dup: None,
        };
        p.load_bim(&bim)?;
        drop(bim);
        p.load_rest()?;
        p.build_table();
        Ok(p)
    }

    /// What `open` does after the `.bim` file: the `.fam` file and the checks of the `.bed` file.
    fn load_rest(&mut self) -> Result<(), Stop> {
        let p = self;
        let prefix = p.prefix.clone();
        // the .bim file is loaded and logged before the .fam file is opened
        let after_bim = |mut stop: Stop, p: &Panel| { stop.log.insert(0, p.bim_line()); stop };
        let fam = match std::fs::read(format!("{prefix}.fam")) {
            Ok(f) => f,
            Err(_) => return Err(after_bim(Stop::new(2, &format!("Error: Failed to open {prefix}.fam.\n")), p)),
        };
        if let Err(stop) = p.load_fam(&fam) { return Err(after_bim(stop, p)); }
        p.check_bed();
        Ok(())
    }

    fn load_bim(&mut self, text: &[u8]) -> Result<(), Stop> {
        // PLINK reads the file twice. The first pass stops at a chromosome name it does not
        // know or a line that is too short to have a name; the second at a chromosome that
        // comes back after another one, a missing or invalid position, a missing allele.
        // An error of the second pass is therefore kept until the whole file has been seen.
        let mut pending: Option<Stop> = None;
        let mut six_columns = true;
        let mut seen = [false; 27];
        let mut prev_chrom: i32 = -1;
        let mut last_pos: u32 = 0;
        let mut cur_block: Option<Block> = None;
        let mut line_idx = 0usize;
        let short = |line_idx: usize| Stop::new(3, &format!("Error: Line {line_idx} of .bim file has fewer tokens than expected.\n"));
        for line in text.split(|&c| c == b'\n') {
            line_idx += 1;
            let first = line.iter().position(|&c| c != b' ' && c != b'\t');
            let Some(first) = first else { continue };
            if line[first] < 32 { continue; }
            if line[first] == b'#' {
                if line[first..].starts_with(b"#CHROM") && line.get(first + 6).map_or(true, |&c| c <= 32) {
                    self.not_ported.get_or_insert_with(|| "a .bim file with a #CHROM header line".to_string());
                }
                continue;
            }
            let t = tokens(line);
            if t.len() < 2 { return Err(short(line_idx)); }
            let code = match chrom_code(t[0]) {
                Ok(c) => c,
                Err(extra) => {
                    // chrom_error(): an empty line, the message, and the hint
                    let mut log = vec![String::new()];
                    log.extend(wordwrap(&format!("Error: Invalid chromosome code '{}' on line {line_idx} of .bim file.\n", String::from_utf8_lossy(t[0]))));
                    if extra { log.push("(Use --allow-extra-chr to force it to be accepted.)".into()); }
                    else { log.push("(This is disallowed for humans.  Check if the problem is with your data, or if".into()); log.push("you forgot to define a different chromosome set with e.g. --chr-set.)".into()); }
                    return Err(Stop { status: 3, log });
                }
            };
            if self.n_lines == 0 {
                // the first line decides whether there is a centimorgan column
                if t.len() < 5 { return Err(short(line_idx)); }
                six_columns = t.len() >= 6;
            }
            let need = if six_columns { 6 } else { 5 };
            if code > 22 { self.not_ported.get_or_insert_with(|| format!("a panel with variants on chromosome {} (only chromosomes 0 to 22 are ported)", String::from_utf8_lossy(t[0]))); }
            if t[1].len() > self.max_id_len { self.max_id_len = t[1].len(); }
            let uidx = self.n_lines;
            self.n_lines += 1;
            if pending.is_some() { continue; }
            if code as i32 != prev_chrom {
                if seen[code as usize] {
                    pending = Some(Stop::new(3, "Error: .bim file has a split chromosome.  Use --make-bed by itself to\nremedy this.\n"));
                    continue;
                }
                seen[code as usize] = true;
                prev_chrom = code as i32;
                last_pos = 0;
                if let Some(b) = cur_block.take() { self.blocks.push(b); }
                cur_block = Some(Block { chrom: code, start: self.pos.len(), end: self.pos.len() });
            }
            if t.len() <= need - 3 { pending = Some(short(line_idx)); continue; }
            let Some(pos) = scan_pos(t[need - 3]) else {
                pending = Some(Stop::new(3, &format!("Error: Invalid bp coordinate on line {line_idx} of .bim file.\n")));
                continue;
            };
            if pos < 0 { continue; }       // a negative position: the variant is not loaded
            let pos = pos as u32;
            if pos < last_pos { self.unsorted_bp = true; } else { last_pos = pos; }
            if t.len() < need { pending = Some(short(line_idx)); continue; }
            self.uidx.push(uidx as u32);
            self.chrom.push(code);
            self.pos.push(pos);
            self.ids.push(t[1]);
            self.a1.push(t[need - 2]);
            self.a2.push(t[need - 1]);
            if let Some(b) = cur_block.as_mut() { b.end = self.pos.len(); }
        }
        if let Some(b) = cur_block.take() { self.blocks.push(b); }
        if self.n_lines == 0 { return Err(Stop::new(3, "Error: No variants in .bim file.\n")); }
        if let Some(stop) = pending { return Err(stop); }
        if self.pos.is_empty() { return Err(Stop::new(12, "Error: All variants excluded.\n")); }
        self.block_of = vec![0; self.pos.len()];
        for (k, b) in self.blocks.iter().enumerate() { for i in b.start..b.end { self.block_of[i] = k as u16; } }
        Ok(())
    }

    fn load_fam(&mut self, text: &[u8]) -> Result<(), Stop> {
        let mut founder_bits: Vec<bool> = Vec::new();
        let mut pheno: Vec<(bool, Option<f64>)> = Vec::new();
        let mut affection = true;
        let mut line_idx = 0usize;
        for line in text.split(|&c| c == b'\n') {
            line_idx += 1;
            let Some(first) = line.iter().position(|&c| c != b' ' && c != b'\t') else { continue };
            if line[first] < 32 || line[first] == b'#' { continue; }
            let t = tokens(line);
            if t.len() < 6 { return Err(Stop::new(3, &format!("Error: Line {line_idx} of .fam file has fewer tokens than expected.\n"))); }
            if t[1] == b"0" { return Err(Stop::new(3, &format!("Error: Invalid IID '0' on line {line_idx} of .fam file.\n"))); }
            founder_bits.push(t[2] == b"0" && t[3] == b"0");
            match t[4] { b"1" => self.sex.0 += 1, b"2" => self.sex.1 += 1, _ => self.sex.2 += 1 }
            // the phenotype: a case/control column as long as every value is 0, 1, 2, the
            // missing code -9 or not a number (eval_affection)
            let value = scan_double(t[5]);
            if affection && !(value.is_none() || value == Some(-9.0) || (t[5].len() == 1 && matches!(t[5][0], b'0' | b'1' | b'2'))) { affection = false; }
            pheno.push((matches!(t[4], b"1" | b"2"), value));
        }
        // a phenotype is present when it is 1 or 2 (case/control) or any number but -9
        self.pheno_without_sex = pheno.iter().any(|&(sex_known, value)| !sex_known
            && match value { None => false, Some(v) => if affection { v == 1.0 || v == 2.0 } else { v != -9.0 } });
        if founder_bits.is_empty() { return Err(Stop::new(3, "Error: Nobody in .fam file.\n")); }
        self.n_samples = founder_bits.len();
        self.founder = vec![0u64; self.n_samples.div_ceil(64)];
        for (i, &f) in founder_bits.iter().enumerate() { if f { self.founder[i / 64] |= 1 << (i % 64); } }
        self.founder_ct = founder_bits.iter().filter(|&&f| f).count();
        Ok(())
    }

    /// The checks of plink.c on the size and the first bytes of the `.bed` file. PLINK makes
    /// them after the variant filters, so a failure is kept and reported by the computation.
    fn check_bed(&mut self) {
        let mut f = self.bed.lock().unwrap();
        let size = f.seek(SeekFrom::End(0)).unwrap_or(0);
        if size == 0 { self.bed_stop = Some(Stop::new(3, "Error: Empty .bed file.\n")); return; }
        let mut head = [0u8; 3];
        let _ = f.seek(SeekFrom::Start(0));
        let n = f.read(&mut head).unwrap_or(0);
        let expected = self.bytes_per_variant() as u64 * self.n_lines as u64 + 3;
        if n == 3 && head == [0x6c, 0x1b, 0x01] {
            if size != expected { self.bed_stop = Some(Stop::new(3, &format!("Error: Invalid .bed file size (expected {expected} bytes).\n"))); }
        } else {
            drop(f);
            self.not_ported.get_or_insert_with(|| "a .bed file that does not start with the bytes of a variant-major PLINK 1 file".to_string());
        }
    }

    fn build_table(&mut self) {
        let m = self.pos.len();
        let size = (2 * m.max(1)).next_power_of_two();
        self.table = vec![0u32; size];
        let mask = size - 1;
        for i in 0..m {
            let id = self.ids.get(i);
            let mut h = hash(id) as usize & mask;
            loop {
                let e = self.table[h];
                if e == 0 { self.table[h] = i as u32 + 1; break; }
                if self.ids.get(e as usize - 1) == id {
                    self.dups.entry(e - 1).or_default().push(i as u32);
                    if self.first_dup.is_none() { self.first_dup = Some(i as u32); }
                    break;
                }
                h = (h + 1) & mask;
            }
        }
    }

    /// The line of the log after the `.bim` file is loaded.
    pub(crate) fn bim_line(&self) -> String {
        let (m, n) = (self.len(), self.n_lines);
        let s = if n == 1 { "" } else { "s" };
        if m == n { format!("{n} variant{s} loaded from .bim file.") } else { format!("{m} out of {n} variant{s} loaded from .bim file.") }
    }

    pub fn prefix(&self) -> &str { &self.prefix }
    /// The number of variants loaded (those PLINK keeps of the `.bim` file).
    pub fn len(&self) -> usize { self.pos.len() }
    pub fn is_empty(&self) -> bool { self.pos.is_empty() }
    /// The number of variants in the `.bim` file.
    pub fn n_lines(&self) -> usize { self.n_lines }
    pub fn n_samples(&self) -> usize { self.n_samples }
    pub fn founder_ct(&self) -> usize { self.founder_ct }
    /// (males, females, samples of ambiguous sex) of the `.fam` file.
    pub fn sex_counts(&self) -> (usize, usize, usize) { self.sex }
    /// A sample without sex has a phenotype in the `.fam` file: PLINK then warns that it
    /// ignores the phenotype.
    pub(crate) fn pheno_without_sex(&self) -> bool { self.pheno_without_sex }
    pub fn id(&self, i: usize) -> &[u8] { match &self.text { Some(t) => t.id(i), None => self.ids.get(i) } }
    pub fn allele1(&self, i: usize) -> &[u8] { match &self.text { Some(t) => t.allele(i, 0), None => self.a1.get(i) } }
    pub fn allele2(&self, i: usize) -> &[u8] { match &self.text { Some(t) => t.allele(i, 1), None => self.a2.get(i) } }
    pub fn chrom(&self, i: usize) -> u8 { if self.chrom.is_empty() { self.block(i).chrom } else { self.chrom[i] } }
    pub fn pos(&self, i: usize) -> u32 { self.pos[i] }
    pub fn positions(&self) -> &[u32] { &self.pos }
    /// The stretch of the file that holds the chromosome of variant `i`.
    pub fn block(&self, i: usize) -> Block {
        // the fast path keeps no list of the block of every variant: the blocks are few
        if self.block_of.is_empty() { return self.blocks[self.blocks.partition_point(|b| b.end <= i)]; }
        self.blocks[self.block_of[i] as usize]
    }
    /// The number of the line of variant `i` among the lines of the `.bim` file (on the fast
    /// path every line is a variant).
    fn line_of(&self, i: usize) -> u64 { if self.uidx.is_empty() { i as u64 } else { self.uidx[i] as u64 } }
    /// Positions decrease somewhere within a chromosome (PLINK's UNSORTED_BP).
    pub fn unsorted_bp(&self) -> bool { self.unsorted_bp }
    /// Why the computations refuse this fileset, if they do.
    pub fn not_ported(&self) -> Option<&str> { self.not_ported.as_deref() }
    pub(crate) fn bed_stop(&self) -> Option<&Stop> { self.bed_stop.as_ref() }
    pub(crate) fn bytes_per_variant(&self) -> usize { self.n_samples.div_ceil(4) }

    /// The first variant with this name.
    pub fn find(&self, id: &[u8]) -> Option<usize> {
        if let (Some(names), Some(text)) = (&self.parts, &self.text) { return names.find(id, text); }
        let mask = self.table.len() - 1;
        let mut h = hash(id) as usize & mask;
        loop {
            let e = self.table[h];
            if e == 0 { return None; }
            if self.ids.get(e as usize - 1) == id { return Some(e as usize - 1); }
            h = (h + 1) & mask;
        }
    }
    /// The later variants that carry the same name as variant `first`.
    pub fn same_name(&self, first: usize) -> &[u32] { self.dups.get(&(first as u32)).map(|v| v.as_slice()).unwrap_or(&[]) }
    /// The first variant, in the order of the file, whose name was already used: the one
    /// `populate_id_htable` stops at when names must be unique.
    pub fn first_duplicate(&self) -> Option<usize> { self.first_dup.map(|i| i as usize) }

    /// `calc_plink_maxsnp`: the width of the SNP column of PLINK's reports. It starts at 4 and
    /// grows to the length of a name + 2 whenever a name is longer than the width so far, and
    /// the search stops once the width reaches the longest name of the `.bim` file.
    pub fn plink_maxsnp(&self) -> usize {
        let mut w = 4;
        for i in 0..self.len() {
            let slen = self.id(i).len();
            if slen > w {
                w = slen + 2;
                if w >= self.max_id_len { return w; }
            }
        }
        w
    }

    /// The raw bytes of variant `i` in the `.bed` file.
    pub fn read_raw(&self, i: usize, buf: &mut [u8]) -> std::io::Result<()> {
        let mut f = self.bed.lock().unwrap();
        f.seek(SeekFrom::Start(3 + self.line_of(i) * self.bytes_per_variant() as u64))?;
        f.read_exact(buf)
    }

    /// The genotypes of variant `i` among the founders, with the alleles as the file has them.
    pub fn geno(&self, i: usize) -> std::io::Result<Geno> {
        let mut buf = vec![0u8; self.bytes_per_variant()];
        self.read_raw(i, &mut buf)?;
        Ok(self.decode(&buf))
    }
    pub(crate) fn decode(&self, raw: &[u8]) -> Geno {
        let w = self.founder.len();
        let mut g = Geno { hom1: vec![0; w], het: vec![0; w], hom2: vec![0; w] };
        for s in 0..self.n_samples {
            let bit = 1u64 << (s % 64);
            if self.founder[s / 64] & bit == 0 { continue; }
            match (raw[s / 4] >> (2 * (s % 4))) & 3 {
                0 => g.hom1[s / 64] |= bit,
                2 => g.het[s / 64] |= bit,
                3 => g.hom2[s / 64] |= bit,
                _ => {}
            }
        }
        g
    }
}

// ---- the fast path: the same panel, sooner ----

/// How a computation runs: on how many threads, and whether on the plain path (one thread,
/// none of the shortcuts), against which the shortcuts are tested. Results never depend on it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Run {
    pub threads: usize,
    pub plain: bool,
}
impl Run {
    pub const PLAIN: Run = Run { threads: 1, plain: true };
    pub fn new(threads: usize, plain: bool) -> Run { if plain { Run::PLAIN } else { Run { threads: threads.max(1), plain: false } } }
}

/// The table of names of the fast path. The names are dealt into `1 << bits` parts by the
/// first bits of their hash, so that the table of a part is filled within the processor's
/// cache and the parts are filled side by side. `entries` holds the variants part by part,
/// in the order of the file within a part: further bits of the hash (the tag) above the
/// variant's number + 1. `slots` holds, for each part, a table of the places of its entries
/// (the place within the part + 1; 0 for an empty slot). Like `table`, it is only a way to
/// find a name.
struct Names {
    bits: u32,
    entry_at: Vec<u32>,
    entries: Vec<u64>,
    slot_at: Vec<u32>,
    slots: Vec<u16>,
}

/// The first 32 bits of the hash of a name.
fn hash_fast(s: &[u8]) -> u32 {
    // eight bytes at a time, the last eight once more when the length is no multiple of
    // eight; a name of fewer than eight bytes as one number. Two names of the same length
    // differ in one of these numbers.
    const K: u64 = 0xff51afd7ed558ccd;
    let word = |c: &[u8]| u64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]);
    let mut h: u64 = 0x9e3779b97f4a7c15 ^ s.len() as u64;
    if s.len() < 8 {
        let mut v = 0u64;
        for (j, &c) in s.iter().enumerate() { v |= (c as u64) << (8 * j); }
        h = (h ^ v).wrapping_mul(K);
        h ^= h >> 32;
    } else {
        let mut chunks = s.chunks_exact(8);
        for c in &mut chunks {
            h = (h ^ word(c)).wrapping_mul(K);
            h ^= h >> 32;
        }
        if !chunks.remainder().is_empty() {
            h = (h ^ word(&s[s.len() - 8..])).wrapping_mul(K);
            h ^= h >> 32;
        }
    }
    // the last bytes must reach the first bits, which choose the part
    h = h.wrapping_mul(0xc4ceb9fe1a85ec53);
    ((h ^ (h >> 33)) >> 32) as u32
}
/// The part of a hash, and its tag: the bits below those of the part.
fn place(h: u32, bits: u32) -> (usize, u32) { if bits == 0 { (0, h) } else { ((h >> (32 - bits)) as usize, h << bits) } }
/// Where the search for a tag starts in a table of `len` slots.
fn first_slot(tag: u32, len: usize) -> usize { ((tag as u64 * len as u64) >> 32) as usize }
/// The slots of a part with `count` names: half as many again, so that some stay empty.
fn slots_for(count: usize) -> usize { count + count / 2 + 1 }

/// The names of the fast path: where each stands in the bytes of the `.bim` file, which are
/// kept. The alleles are read from the line of the name when they are asked for.
struct Text {
    buf: Vec<u8>,
    at: Vec<u32>,
    len: Vec<u16>,
    /// The tokens between the name and the first allele: the position, and the centimorgans
    /// when the file has six columns.
    between: usize,
}
fn id_of<'a>(buf: &'a [u8], at: &[u32], len: &[u16], i: usize) -> &'a [u8] { &buf[at[i] as usize..at[i] as usize + len[i] as usize] }
impl Text {
    fn id(&self, i: usize) -> &[u8] { id_of(&self.buf, &self.at, &self.len, i) }
    /// The allele `which` (0 or 1) of variant `i`: the token that many tokens after the
    /// alleles' place in the line, cut as `tokens` cuts the line.
    fn allele(&self, i: usize, which: usize) -> &[u8] {
        let buf = &self.buf;
        let mut j = self.at[i] as usize + self.len[i] as usize;
        let mut token = (j, j);
        for _ in 0..self.between + which + 1 {
            while j < buf.len() && (buf[j] == b' ' || buf[j] == b'\t') { j += 1; }
            let s = j;
            while j < buf.len() && buf[j] > 32 { j += 1; }
            token = (s, j);
        }
        &buf[token.0..token.1]
    }
}

impl Names {
    fn find(&self, id: &[u8], text: &Text) -> Option<usize> {
        let (part, tag) = place(hash_fast(id), self.bits);
        let entries = &self.entries[self.entry_at[part] as usize..self.entry_at[part + 1] as usize];
        let slots = &self.slots[self.slot_at[part] as usize..self.slot_at[part + 1] as usize];
        let mut h = first_slot(tag, slots.len());
        loop {
            let s = slots[h];
            if s == 0 { return None; }
            let e = entries[s as usize - 1];
            if (e >> 32) as u32 == tag && text.id(e as u32 as usize - 1) == id { return Some(e as u32 as usize - 1); }
            h += 1;
            if h == slots.len() { h = 0; }
        }
    }
}

/// `tokens` without a list: the first six tokens of a line, and how many of them there are.
fn tokens6<'a>(line: &'a [u8], out: &mut [&'a [u8]; 6]) -> usize {
    let mut n = 0;
    let mut i = 0;
    while n < 6 {
        while i < line.len() && (line[i] == b' ' || line[i] == b'\t') { i += 1; }
        if i >= line.len() || line[i] <= 32 { break; }
        let s = i;
        while i < line.len() && line[i] > 32 { i += 1; }
        out[n] = &line[s..i];
        n += 1;
    }
    n
}

/// Where a piece of the `.bim` file puts its variants: the stretches of the panel's lists
/// that belong to its lines.
struct Place<'a> {
    chrom: &'a mut [u8],
    pos: &'a mut [u32],
    at: &'a mut [u32],
    len: &'a mut [u16],
    hash: &'a mut [u32],
}

/// What a piece of the `.bim` file gave besides its variants: how many of its names go to
/// each part of the table of names. `regular` is false when a line of the piece is not an
/// ordinary one, and then nothing of the fast path is used.
struct Piece {
    regular: bool,
    max_id_len: usize,
    counts: Vec<u32>,
}

/// What a line gives: the chromosome, the position, where the name stands, and where the
/// next line starts.
type Line = (u8, u32, (usize, usize), usize);

/// The line that starts at `i` when it has the simplest shape: a chromosome of one or two
/// digits, the name, the centimorgans (with `six`), a position of digits only, and the two
/// alleles, each followed by one tab, the last by the end of the line. Such a line has
/// exactly the tokens `tokens` gives it, and `chrom_code` and `scan_pos` read its chromosome
/// and position as they are read here. None for any other line.
#[inline]
fn simple_line(text: &[u8], i: usize, six: bool) -> Option<Line> {
    let n = text.len();
    let mut j = i;
    let digit = |j: usize| j < n && text[j].is_ascii_digit();
    if !digit(j) { return None; }
    let mut code = text[j] - b'0';
    j += 1;
    if digit(j) { code = code * 10 + (text[j] - b'0'); j += 1; }
    if code > 22 || j >= n || text[j] != b'\t' { return None; }
    j += 1;
    let id = j;
    while j < n && text[j] > 32 { j += 1; }
    if j == id || j >= n || text[j] != b'\t' { return None; }
    let id = (id, j);
    j += 1;
    if six {
        let s = j;
        while j < n && text[j] > 32 { j += 1; }
        if j == s || j >= n || text[j] != b'\t' { return None; }
        j += 1;
    }
    let s = j;
    let mut v: u64 = 0;
    while digit(j) {
        v = v * 10 + (text[j] - b'0') as u64;
        j += 1;
    }
    // at most ten digits (so that v is their number) and at most 2^31 - 2, as scan_pos asks
    if j == s || j - s > 10 || v > 0x7ffffffe || j >= n || text[j] != b'\t' { return None; }
    let v = v as u32;
    j += 1;
    // the two alleles
    for last in [false, true] {
        let s = j;
        while j < n && text[j] > 32 { j += 1; }
        if j == s { return None; }
        if !last {
            if j >= n || text[j] != b'\t' { return None; }
            j += 1;
        }
    }
    if j < n && text[j] != b'\n' { j = match text[j..].iter().position(|&c| c == b'\n') { Some(k) => j + k, None => n }; }
    Some((code, v, id, j + 1))
}

/// The line that starts at `i`, token by token as `tokens` cuts it, when it is an ordinary
/// one: `need` tokens or more, a chromosome from 0 to 22 and a position that is not negative.
/// None for an empty line, a line `load_bim` passes over, a header line, and any line it has
/// something to say about.
fn ordinary_line(text: &[u8], mut i: usize, need: usize) -> Option<Line> {
    let n = text.len();
    while i < n && (text[i] == b' ' || text[i] == b'\t') { i += 1; }
    if i >= n || text[i] < 32 || text[i] == b'#' { return None; }
    let mut t: [(usize, usize); 6] = [(0, 0); 6];
    let mut found = 0;
    loop {
        let s = i;
        while i < n && text[i] > 32 { i += 1; }
        t[found] = (s, i);
        found += 1;
        if found == 6 { break; }
        while i < n && (text[i] == b' ' || text[i] == b'\t') { i += 1; }
        if i >= n || text[i] <= 32 { break; }
    }
    if i < n && text[i] != b'\n' { i = match text[i..].iter().position(|&c| c == b'\n') { Some(j) => i + j, None => n }; }
    if found < need { return None; }
    let tok = |j: usize| &text[t[j].0..t[j].1];
    let code = match chrom_code(tok(0)) { Ok(c) if c <= 22 => c, _ => return None };
    let pos = match scan_pos(tok(need - 3)) { Some(x) if x >= 0 => x as u32, _ => return None };
    Some((code, pos, t[1], i + 1))
}

/// The piece `text` of the file, which starts at the byte `text_at` of it. An ordinary line
/// has `need` tokens or more, a chromosome from 0 to 22 and a position that is not negative:
/// `load_bim` then loads it without a message. A piece is regular when each of its lines is
/// ordinary (`to` has a place for each line, no more).
fn parse_piece(text: &[u8], text_at: usize, need: usize, bits: u32, to: Place) -> Piece {
    let lines = to.pos.len();
    let mut p = Piece { regular: false, max_id_len: 0, counts: vec![0; 1usize << bits] };
    let mut i = 0;
    let mut k = 0;
    while i < text.len() {
        // most lines are of the simplest shape; the others are read token by token
        let Some((code, pos, id, next)) = simple_line(text, i, need == 6).or_else(|| ordinary_line(text, i, need)) else { return p };
        let id_len = id.1 - id.0;
        if k >= lines || id_len > u16::MAX as usize { return p; }
        if id_len > p.max_id_len { p.max_id_len = id_len; }
        let h = hash_fast(&text[id.0..id.1]);
        p.counts[place(h, bits).0] += 1;
        to.chrom[k] = code;
        to.pos[k] = pos;
        to.at[k] = (text_at + id.0) as u32;
        to.len[k] = id_len as u16;
        to.hash[k] = h;
        k += 1;
        i = next;
    }
    p.regular = k == lines;
    p
}

/// The bytes of a file, read in stretches on several threads. None when it cannot be read
/// that way (the plain path then says what PLINK says).
fn read_whole(path: &str, threads: usize) -> Option<Vec<u8>> {
    let len = std::fs::metadata(path).ok()?.len();
    if len > isize::MAX as u64 / 2 { return None; }
    let mut buf = vec![0u8; len as usize];
    let cuts = crate::par::stretches(buf.len(), threads, 1 << 22);
    let mut slices: Vec<(u64, &mut [u8])> = Vec::new();
    let mut rest: &mut [u8] = &mut buf;
    for &(a, b) in &cuts {
        let (head, tail) = rest.split_at_mut(b - a);
        slices.push((a as u64, head));
        rest = tail;
    }
    let read = |start: u64, into: &mut [u8], to_end: bool| -> std::io::Result<bool> {
        let mut f = File::open(path)?;
        f.seek(SeekFrom::Start(start))?;
        f.read_exact(into)?;
        // the file must end where its length said
        Ok(!to_end || f.read(&mut [0u8; 1])? == 0)
    };
    let last = slices.len() - 1;
    let ok = std::thread::scope(|s| {
        let handles: Vec<_> = slices.into_iter().enumerate().map(|(k, (start, into))| s.spawn(move || read(start, into, k == last))).collect();
        handles.into_iter().all(|h| matches!(h.join(), Ok(Ok(true))))
    });
    if ok { Some(buf) } else { None }
}

/// The number of ends of line in `text`, eight bytes at a time.
fn count_newlines(text: &[u8]) -> usize {
    const LOW7: u64 = 0x7f7f7f7f7f7f7f7f;
    let mut chunks = text.chunks_exact(8);
    let mut count = 0usize;
    for c in &mut chunks {
        // a byte of v is zero where the text has an end of line; t has the top bit of a byte
        // set where that byte of v is not zero
        let v = u64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]) ^ 0x0a0a0a0a0a0a0a0a;
        let t = ((v & LOW7) + LOW7) | v | LOW7;
        count += (!t).count_ones() as usize;
    }
    count + chunks.remainder().iter().filter(|&&c| c == b'\n').count()
}

/// A slice cut into pieces of the lengths `lens`, one after the other.
fn split_lens<'a, T>(mut v: &'a mut [T], lens: &[usize]) -> Vec<&'a mut [T]> {
    let mut out = Vec::with_capacity(lens.len());
    for &l in lens {
        let (head, tail) = v.split_at_mut(l);
        out.push(head);
        v = tail;
    }
    out
}

/// The bits of `x` at the even places, moved together into its lower half.
fn even_bits(mut x: u64) -> u64 {
    x &= 0x5555555555555555;
    x = (x | (x >> 1)) & 0x3333333333333333;
    x = (x | (x >> 2)) & 0x0f0f0f0f0f0f0f0f;
    x = (x | (x >> 4)) & 0x00ff00ff00ff00ff;
    x = (x | (x >> 8)) & 0x0000ffff0000ffff;
    (x | (x >> 16)) & 0x00000000ffffffff
}

impl Panel {
    /// `open`, on the fast path unless `run` is plain. The panel is the same.
    pub fn open_with(prefix: &str, run: Run) -> Result<Panel, Stop> {
        if !run.plain {
            if let Some(p) = Panel::open_fast(prefix, run.threads) { return Ok(p); }
        }
        Panel::open(prefix)
    }

    /// The panel when the three files are there and every line of the `.bim` file is an
    /// ordinary one; None otherwise, and `open` then loads the fileset or says why not.
    fn open_fast(prefix: &str, threads: usize) -> Option<Panel> {
        let bed = File::open(format!("{prefix}.bed")).ok()?;
        let bim = read_whole(&format!("{prefix}.bim"), threads)?;
        // the first line that is not empty decides whether there is a centimorgan column
        let mut t: [&[u8]; 6] = [&[]; 6];
        let mut need = 0;
        for line in bim.split(|&c| c == b'\n') {
            let Some(first) = line.iter().position(|&c| c != b' ' && c != b'\t') else { continue };
            if line[first] < 32 { continue; }
            need = match tokens6(line, &mut t) { 6 => 6, 5 => 5, _ => return None };
            break;
        }
        if need == 0 { return None; }
        if bim.len() >= u32::MAX as usize { return None; }
        // pieces that start after an end of line
        let mut starts: Vec<usize> = Vec::new();
        for (a, _) in crate::par::stretches(bim.len(), threads, 1 << 20) {
            let at = if a == 0 { 0 } else { match bim[a - 1..].iter().position(|&c| c == b'\n') { Some(k) => a + k, None => bim.len() } };
            if starts.last() != Some(&at) && at < bim.len() { starts.push(at); }
        }
        let piece = |k: usize| &bim[starts[k]..if k + 1 < starts.len() { starts[k + 1] } else { bim.len() }];
        // the lines of each piece: when every line is ordinary, they are its variants
        let counts = crate::par::map(starts.len(), threads, &|k| {
            let text = piece(k);
            count_newlines(text) + (text.last() != Some(&b'\n')) as usize
        });
        let m: usize = counts.iter().sum();
        if m == 0 || m >= u32::MAX as usize - 1 { return None; }
        // some thousand names to a part of the table of names (the places within a part are
        // 16-bit numbers)
        let bits = (m >> 13).next_power_of_two().trailing_zeros().min(16);
        let parts = 1usize << bits;
        // the lists of the panel, made here once and filled by the pieces, each in its stretch
        let mut chrom = vec![0u8; m];
        let mut pos = vec![0u32; m];
        let mut at = vec![0u32; m];
        let mut len = vec![0u16; m];
        let mut hash = vec![0u32; m];
        let pieces = {
            let mut places = split_lens(&mut chrom, &counts).into_iter().zip(split_lens(&mut pos, &counts)).zip(split_lens(&mut at, &counts))
                .zip(split_lens(&mut len, &counts)).zip(split_lens(&mut hash, &counts));
            let jobs: Vec<Mutex<Option<Place>>> = counts.iter().map(|_| {
                let ((((chrom, pos), at), len), hash) = places.next().unwrap();
                Mutex::new(Some(Place { chrom, pos, at, len, hash }))
            }).collect();
            crate::par::map(starts.len(), threads, &|k| parse_piece(piece(k), starts[k], need, bits, jobs[k].lock().unwrap().take().unwrap()))
        };
        if pieces.iter().any(|p| !p.regular) { return None; }
        let max_id_len = pieces.iter().map(|p| p.max_id_len).max().unwrap_or(0);
        // the chromosomes as they stand in the file, and whether positions decrease: load_bim's steps
        let mut blocks: Vec<Block> = Vec::new();
        let mut seen = [false; 27];
        let mut unsorted_bp = false;
        let mut last_pos: u32 = 0;
        for i in 0..m {
            let code = chrom[i];
            if blocks.last().map(|b| b.chrom) != Some(code) {
                if seen[code as usize] { return None; }      // a split chromosome
                seen[code as usize] = true;
                last_pos = 0;
                blocks.push(Block { chrom: code, start: i, end: i });
            }
            if pos[i] < last_pos { unsorted_bp = true; } else { last_pos = pos[i]; }
            blocks.last_mut().unwrap().end = i + 1;
        }
        drop(chrom);
        // the table of names. Part by part: how many names, where its entries and its slots stand
        let part_counts: Vec<usize> = (0..parts).map(|p| pieces.iter().map(|x| x.counts[p] as usize).sum()).collect();
        if part_counts.iter().any(|&c| c >= u16::MAX as usize) { return None; }
        let prefix_sums = |lens: &[usize]| { let mut at = vec![0u32; lens.len() + 1]; for (k, &l) in lens.iter().enumerate() { at[k + 1] = at[k] + l as u32; } at };
        let slot_lens: Vec<usize> = part_counts.iter().map(|&c| slots_for(c)).collect();
        if slot_lens.iter().sum::<usize>() >= u32::MAX as usize { return None; }
        let (entry_at, slot_at) = (prefix_sums(&part_counts), prefix_sums(&slot_lens));
        // every piece puts its names into its stretch of each part, so that a part holds its
        // names in the order of the file
        let mut entries = vec![0u64; m];
        {
            let stretch_lens: Vec<usize> = (0..parts).flat_map(|p| pieces.iter().map(move |x| x.counts[p] as usize)).collect();
            let mut by_piece: Vec<Vec<&mut [u64]>> = pieces.iter().map(|_| Vec::with_capacity(parts)).collect();
            for (j, stretch) in split_lens(&mut entries, &stretch_lens).into_iter().enumerate() { by_piece[j % pieces.len()].push(stretch); }
            let firsts: Vec<usize> = counts.iter().scan(0usize, |sum, &c| { let first = *sum; *sum += c; Some(first) }).collect();
            let jobs: Vec<Mutex<Option<Vec<&mut [u64]>>>> = by_piece.into_iter().map(|v| Mutex::new(Some(v))).collect();
            crate::par::map(pieces.len(), threads, &|k| {
                let mut to = jobs[k].lock().unwrap().take().unwrap();
                let mut filled = vec![0u32; parts];
                for i in firsts[k]..firsts[k] + counts[k] {
                    let (part, tag) = place(hash[i], bits);
                    to[part][filled[part] as usize] = ((tag as u64) << 32) | (i as u64 + 1);
                    filled[part] += 1;
                }
            });
        }
        drop(hash);
        drop(pieces);
        let mut slots = vec![0u16; *slot_at.last().unwrap() as usize];
        let found: Vec<Vec<(u32, u32)>> = {
            let jobs: Vec<Mutex<Option<&mut [u16]>>> = split_lens(&mut slots, &slot_lens).into_iter().map(|t| Mutex::new(Some(t))).collect();
            // a few parts at a time, so that the threads seldom meet
            let groups = crate::par::stretches(parts, parts.div_ceil(16), 1);
            crate::par::map(groups.len(), threads, &|g| {
                let mut dups: Vec<(u32, u32)> = Vec::new();
                for part in groups[g].0..groups[g].1 {
                    let table = jobs[part].lock().unwrap().take().unwrap();
                    let mine = &entries[entry_at[part] as usize..entry_at[part + 1] as usize];
                    for (j, &e) in mine.iter().enumerate() {
                        let (tag, i) = ((e >> 32) as u32, e as u32 - 1);
                        let mut h = first_slot(tag, table.len());
                        loop {
                            let s = table[h];
                            if s == 0 { table[h] = j as u16 + 1; break; }
                            let x = mine[s as usize - 1];
                            if (x >> 32) as u32 == tag && id_of(&bim, &at, &len, x as u32 as usize - 1) == id_of(&bim, &at, &len, i as usize) { dups.push((x as u32 - 1, i)); break; }
                            h += 1;
                            if h == table.len() { h = 0; }
                        }
                    }
                }
                dups
            })
        };
        let mut dups: HashMap<u32, Vec<u32>> = HashMap::new();
        let mut first_dup: Option<u32> = None;
        for (first, i) in found.into_iter().flatten() {
            dups.entry(first).or_default().push(i);
            if first_dup.is_none_or(|f| i < f) { first_dup = Some(i); }
        }
        let bed_at = bed.try_clone().ok();
        let mut p = Panel {
            prefix: prefix.to_string(), n_lines: m, uidx: Vec::new(), chrom: Vec::new(), pos, ids: Pool::default(), a1: Pool::default(), a2: Pool::default(), blocks, block_of: Vec::new(),
            max_id_len, unsorted_bp, n_samples: 0, founder: Vec::new(), founder_ct: 0, sex: (0, 0, 0), pheno_without_sex: false,
            bed: Mutex::new(bed), bed_at, bed_stop: None, not_ported: None, table: Vec::new(),
            parts: Some(Names { bits, entry_at, entries, slot_at, slots }), text: Some(Text { buf: bim, at, len, between: need - 4 }), dups, first_dup,
        };
        p.load_rest().ok()?;
        Some(p)
    }

    /// Whether this panel was loaded on the fast path (the tests ask: an ordinary fileset
    /// must be, and one with an unusual line must not).
    pub fn loaded_fast(&self) -> bool { self.parts.is_some() }

    /// Bytes of the `.bed` file from `offset` on, from any thread.
    fn read_bed_at(&self, offset: u64, buf: &mut [u8]) -> std::io::Result<()> {
        #[cfg(unix)]
        if let Some(f) = &self.bed_at { return std::os::unix::fs::FileExt::read_exact_at(f, buf, offset); }
        let mut f = self.bed.lock().unwrap();
        f.seek(SeekFrom::Start(offset))?;
        f.read_exact(buf)
    }

    /// The number of 64-bit words of a set of samples.
    pub(crate) fn words(&self) -> usize { self.founder.len() }

    /// `decode` 32 samples at a time, into `out`: the three sets one after the other. With
    /// `swap`, the alleles are exchanged where `marker_reverse` says PLINK exchanges them.
    fn decode_into(&self, raw: &[u8], swap: bool, out: &mut [u64]) {
        let words = self.founder.len();
        let (mut ll, mut lh, mut hh) = (0u32, 0u32, 0u32);
        for w in 0..words {
            // the two bits of 64 samples: sixteen bytes, fewer at the end of the variant
            let two = |start: usize| -> u64 {
                match raw.get(start..start + 8) {
                    Some(c) => u64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]),
                    None => { let mut x = 0u64; for (j, &c) in raw.iter().skip(start).enumerate() { x |= (c as u64) << (8 * j); } x }
                }
            };
            let (x0, x1) = (two(16 * w), two(16 * w + 8));
            let lo = even_bits(x0) | even_bits(x1) << 32;
            let hi = even_bits(x0 >> 1) | even_bits(x1 >> 1) << 32;
            let f = self.founder[w];
            let (hom1, het, hom2) = (!lo & !hi & f, hi & !lo & f, hi & lo & f);
            out[w] = hom1;
            out[words + w] = het;
            out[2 * words + w] = hom2;
            ll += hom1.count_ones();
            lh += het.count_ones();
            hh += hom2.count_ones();
        }
        if swap {
            // marker_reverse()
            let uii = 2 * (ll + lh + hh);
            let freq = if uii == 0 { 0.5 } else { (2 * hh + lh) as f64 / uii as f64 };
            if freq < 0.5 {
                let (a, b) = out.split_at_mut(2 * words);
                a[..words].swap_with_slice(&mut b[..words]);
            }
        }
    }

    /// The genotypes of the variants `markers` among the founders, into `out`: for each
    /// variant the three sets of `Geno`, `words()` words each, one after the other. Variants
    /// that stand close to each other in the file are read together.
    #[allow(clippy::type_complexity)]
    pub(crate) fn load_genos(&self, markers: &[u32], swap: bool, out: &mut [u64], threads: usize) -> std::io::Result<()> {
        let per = 3 * self.words();
        let bytes = self.bytes_per_variant();
        let cuts = crate::par::stretches(markers.len(), threads, 512);
        let mut jobs: Vec<Mutex<Option<(&[u32], &mut [u64])>>> = Vec::new();
        let mut rest: &mut [u64] = &mut out[..markers.len() * per];
        for &(a, b) in &cuts {
            let (head, tail) = rest.split_at_mut((b - a) * per);
            jobs.push(Mutex::new(Some((&markers[a..b], head))));
            rest = tail;
        }
        let results = crate::par::map(jobs.len(), threads, &|j| -> std::io::Result<()> {
            let (markers, out) = jobs[j].lock().unwrap().take().unwrap();
            let offset = |k: usize| 3 + self.line_of(markers[k] as usize) * bytes as u64;
            let mut buf: Vec<u8> = Vec::new();
            let mut k = 0;
            while k < markers.len() {
                // the variants up to a gap of more than a page, or a step backwards
                let mut end = k + 1;
                while end < markers.len() && offset(end) >= offset(end - 1) + bytes as u64 && offset(end) - offset(end - 1) <= bytes as u64 + 4096 && offset(end) - offset(k) < (1 << 22) { end += 1; }
                let span = (offset(end - 1) - offset(k)) as usize + bytes;
                buf.resize(span, 0);
                self.read_bed_at(offset(k), &mut buf)?;
                for i in k..end {
                    let at = (offset(i) - offset(k)) as usize;
                    self.decode_into(&buf[at..at + bytes], swap, &mut out[i * per..(i + 1) * per]);
                }
                k = end;
            }
            Ok(())
        });
        results.into_iter().collect()
    }
}

fn popcount(v: &[u64]) -> u32 { v.iter().map(|w| w.count_ones()).sum() }

/// Whether PLINK exchanges the alleles of this variant when `--keep-allele-order` is not
/// given: `calc_freqs_and_hwe` computes the frequency of the second allele among the founders
/// (0.5 when no founder has a call), and `calc_marker_reverse_bin` marks the variant when it
/// is below 0.5, so that the first allele is the rarer one.
pub fn marker_reverse(g: &Geno) -> bool {
    let (ll, lh, hh) = (popcount(&g.hom1), popcount(&g.het), popcount(&g.hom2));
    let uii = 2 * (ll + lh + hh);
    let freq = if uii == 0 { 0.5 } else { (2 * hh + lh) as f64 / uii as f64 };
    freq < 0.5
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn chromosome_codes() {
        assert_eq!(chrom_code(b"1"), Ok(1));
        assert_eq!(chrom_code(b"chr22"), Ok(22));
        assert_eq!(chrom_code(b"X"), Ok(23));
        assert_eq!(chrom_code(b"MT"), Ok(26));
        assert_eq!(chrom_code(b"27"), Err(false));
        assert_eq!(chrom_code(b"GL000191.1"), Err(true));
        assert_eq!(chrom_code(b"001"), Err(true));
    }
}
