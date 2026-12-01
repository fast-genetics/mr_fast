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
    bed_stop: Option<Stop>,
    not_ported: Option<String>,
    table: Vec<u32>,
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
            bed: Mutex::new(bed), bed_stop: None, not_ported: None, table: Vec::new(), dups: HashMap::new(), first_dup: None,
        };
        p.load_bim(&bim)?;
        drop(bim);
        // the .bim file is loaded and logged before the .fam file is opened
        let after_bim = |mut stop: Stop, p: &Panel| { stop.log.insert(0, p.bim_line()); stop };
        let fam = match std::fs::read(format!("{prefix}.fam")) {
            Ok(f) => f,
            Err(_) => return Err(after_bim(Stop::new(2, &format!("Error: Failed to open {prefix}.fam.\n")), &p)),
        };
        if let Err(stop) = p.load_fam(&fam) { return Err(after_bim(stop, &p)); }
        p.check_bed();
        p.build_table();
        Ok(p)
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
    pub fn id(&self, i: usize) -> &[u8] { self.ids.get(i) }
    pub fn allele1(&self, i: usize) -> &[u8] { self.a1.get(i) }
    pub fn allele2(&self, i: usize) -> &[u8] { self.a2.get(i) }
    pub fn chrom(&self, i: usize) -> u8 { self.chrom[i] }
    pub fn pos(&self, i: usize) -> u32 { self.pos[i] }
    pub fn positions(&self) -> &[u32] { &self.pos }
    /// The stretch of the file that holds the chromosome of variant `i`.
    pub fn block(&self, i: usize) -> Block { self.blocks[self.block_of[i] as usize] }
    /// Positions decrease somewhere within a chromosome (PLINK's UNSORTED_BP).
    pub fn unsorted_bp(&self) -> bool { self.unsorted_bp }
    /// Why the computations refuse this fileset, if they do.
    pub fn not_ported(&self) -> Option<&str> { self.not_ported.as_deref() }
    pub(crate) fn bed_stop(&self) -> Option<&Stop> { self.bed_stop.as_ref() }
    pub(crate) fn bytes_per_variant(&self) -> usize { self.n_samples.div_ceil(4) }

    /// The first variant with this name.
    pub fn find(&self, id: &[u8]) -> Option<usize> {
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
        f.seek(SeekFrom::Start(3 + self.uidx[i] as u64 * self.bytes_per_variant() as u64))?;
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
