// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's random stream as `mr_presso` consumes it, read a block of 624 numbers at a time.
//! Follows src/main/RNG.c (RNG_Init, FixupSeeds, MT_genrand, unif_rand, R_unif_index, rbits),
//! src/nmath/snorm.c (norm_rand, case INVERSION), src/nmath/rnorm.c and src/main/random.c
//! (do_sample, the loop without replacement) of R 4.3.3, as `fast_rlib::rng::Rng` does, and gives
//! the same numbers in the same order (tested against it, number for number). What is
//! different is how the work is laid out: the 624 words of a block are tempered together, and
//! the draws of a permutation of which `mr_presso` keeps the first element only are consumed
//! without being stored.
use fast_libm::Glibc;
use fast_rlib::nmath::qnorm;

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908b0df;
const UPPER_MASK: u32 = 0x80000000;
const LOWER_MASK: u32 = 0x7fffffff;
/// 1/(2^32 - 1)
const I2_32M1: f64 = 2.328306437080797e-10;
/// 2^27, the constant BIG of norm_rand
pub const BIG: f64 = 134217728.;

/// The state of R's Mersenne Twister (`mt`, and `mti` the position in it), with the block
/// of the 624 numbers this state gives out (`out`: the words of `mt` after tempering).
#[derive(Clone)]
pub struct Stream {
    mt: [u32; N],
    out: [u32; N],
    mti: usize,
}

/// The tempering of MT_genrand.
#[inline(always)]
fn temper(mut y: u32) -> u32 {
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680;
    y ^= (y << 15) & 0xefc60000;
    y ^= y >> 18;
    y
}

/// One word of the next block: `mag01[y & 1]` is written without a table.
#[inline(always)]
fn twist(upper: u32, lower: u32, far: u32) -> u32 {
    let y = (upper & UPPER_MASK) | (lower & LOWER_MASK);
    far ^ (y >> 1) ^ ((y & 1).wrapping_neg() & MATRIX_A)
}

/// The next block of 624 words from the block `old` (the loop of MT_genrand, written from one
/// array to another: every word is the same function of the same three words).
pub fn next_block(old: &[u32; N], new: &mut [u32; N]) {
    // kk < N - M: mt[kk] from the old mt[kk], mt[kk + 1], mt[kk + M]
    for kk in 0..N - M { new[kk] = twist(old[kk], old[kk + 1], old[kk + M]); }
    // N - M <= kk < N - 1: mt[kk + M - N] is a word of the new block. The words are made in
    // runs of N - M, so that a run reads only words made by the runs before it.
    let mut kk = N - M;
    while kk < N - 1 {
        let end = (kk + (N - M)).min(N - 1);
        let (done, rest) = new.split_at_mut(kk);
        let far = &done[kk + M - N..end + M - N];
        for (i, slot) in rest[..end - kk].iter_mut().enumerate() { *slot = twist(old[kk + i], old[kk + i + 1], far[i]); }
        kk = end;
    }
    new[N - 1] = twist(old[N - 1], new[0], new[M - 1]);
}

/// ceiling(log2(dn)) for a whole number dn >= 1.
#[inline]
fn bits_of(dn: usize) -> u32 { usize::BITS - (dn - 1).leading_zeros() }

impl Stream {
    /// `set.seed(seed)`.
    pub fn set_seed(seed: i32) -> Stream {
        let mut seed = seed as u32;
        // the initial scrambling
        for _ in 0..50 { seed = seed.wrapping_mul(69069).wrapping_add(1); }
        // i_seed[0] (the position) takes a value too, and FixupSeeds then sets it to 624
        seed = seed.wrapping_mul(69069).wrapping_add(1);
        let mut mt = [0u32; N];
        for w in mt.iter_mut() {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            *w = seed;
        }
        Stream { mt, out: [0u32; N], mti: N }
    }

    /// The state as `.Random.seed[3:626]` and `.Random.seed[2]` hold it.
    pub fn state(&self) -> (&[u32; N], usize) { (&self.mt, self.mti) }

    /// A stream in a given state.
    pub fn from_state(mt: [u32; N], mti: usize) -> Stream {
        let mut s = Stream { mt, out: [0u32; N], mti };
        if mti < N { s.temper_block(); }
        s
    }

    fn temper_block(&mut self) {
        for (o, &y) in self.out.iter_mut().zip(self.mt.iter()) { *o = temper(y); }
    }

    #[cold]
    fn refill(&mut self) {
        let old = self.mt;
        next_block(&old, &mut self.mt);
        self.temper_block();
        self.mti = 0;
    }

    /// The next 32 bits (MT_genrand before its multiplication by 2^-32).
    #[inline]
    pub fn next_u32(&mut self) -> u32 {
        if self.mti >= N { self.refill(); }
        let y = self.out[self.mti];
        self.mti += 1;
        y
    }

    /// unif_rand(): a uniform number in (0, 1); 0 and 1 are never returned (fixup).
    #[inline]
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.next_u32() as f64 * 2.3283064365386963e-10;
        if x <= 0.0 { return 0.5 * I2_32M1; }
        if (1.0 - x) <= 0.0 { return 1.0 - 0.5 * I2_32M1; }
        x
    }

    /// The two uniform numbers of norm_rand() put together: norm_rand() is
    /// `qnorm(u / BIG, 0, 1, TRUE, FALSE)` of this number.
    #[inline]
    pub fn norm_uniform(&mut self) -> f64 {
        let u1 = self.unif_rand();
        ((BIG * u1) as i32) as f64 + self.unif_rand()
    }

    /// norm_rand(): a standard normal deviate by inversion.
    pub fn norm_rand(&mut self) -> f64 { finish_norm(self.norm_uniform()) }

    /// The C function rnorm(mu, sigma): one deviate.
    pub fn rnorm1(&mut self, mu: f64, sigma: f64) -> f64 {
        match rnorm_case(mu, sigma) {
            RnormCase::Fixed(v) => v,
            RnormCase::Draw => mu + sigma * self.norm_rand(),
        }
    }

    /// R_unif_index(dn) for a whole number dn >= 1: a uniform integer in 0 .. dn-1, by
    /// rejection sampling. `floor(unif_rand() * 65536)` is the upper half of the 32 bits.
    pub fn unif_index(&mut self, dn: usize) -> usize {
        // ceil(log2(dn)), computed as R computes it
        let bits = (dn as f64).glibc_log2().ceil() as u32;
        let mask = (1u64 << bits) - 1;
        loop {
            let mut v: u64 = 0;
            let mut n = 0;
            while n <= bits {
                v = v.wrapping_mul(65536).wrapping_add((self.next_u32() >> 16) as u64);
                n += 16;
            }
            v &= mask;
            if v < dn as u64 { return v as usize; }
        }
    }

    /// `sample(x)[1]` for a vector x of m >= 1 elements: the place (from 0) of the element of
    /// x that comes first in the permutation. R draws the whole permutation, R_unif_index(m),
    /// R_unif_index(m - 1), ..., R_unif_index(1): the first draw is the place of the first
    /// element, and the others are consumed here without the permutation being made. Which
    /// numbers of the stream a draw rejects depends on how many elements are left, so every
    /// number is still looked at.
    pub fn sample_first(&mut self, m: usize) -> usize {
        let first = self.unif_index(m);
        let mut left = m - 1;
        // above 2^15 elements a draw takes two numbers of the stream: the general function
        while left > 32768 { self.unif_index(left); left -= 1; }
        // all `left` with the same ceil(log2(left)) use the same mask: 2^(bits-1) < left <= 2^bits
        while left > 0 {
            let bits = bits_of(left);
            debug_assert_eq!(bits, (left as f64).glibc_log2().ceil() as u32);
            let lo = if bits == 0 { 0 } else { 1u32 << (bits - 1) };
            let mask = (1u32 << bits) - 1;
            let mut l = left as u32;
            while l > lo {
                if self.mti >= N { self.refill(); }
                let mut used = 0;
                for &y in &self.out[self.mti..] {
                    if l == lo { break; }
                    // accepted (one element fewer is left) when the masked bits are below l
                    l -= (((y >> 16) & mask) < l) as u32;
                    used += 1;
                }
                self.mti += used;
            }
            left = lo as usize;
        }
        first
    }
}

/// Where the draws of a permutation of which the first element is kept stand: before the
/// draw of the first element, or before the draw among `Rest(l)` elements that are left
/// (l >= 1).
#[derive(Clone, Copy, PartialEq, Debug)]
enum Phase {
    First,
    Rest(u32),
}

/// The draws of permutations of m elements (1 <= m <= 2^15, so that every draw looks at one
/// number at a time) on the upper halves `words[pos..]` of the numbers of the stream, as
/// [`Stream::sample_first`] makes them, from the state `phase`. It stops at the end of the
/// words or when `limit` permutations are complete, and returns the place where it stopped;
/// `phase` is then the state there. The place of the first element of every permutation
/// whose first draw is made is added to `firsts`, and the place in the words where a
/// permutation is complete (where the next one starts) to `ends`.
fn advance(m: u32, phase: &mut Phase, words: &[u16], mut pos: usize, limit: usize, firsts: &mut Vec<u32>, ends: &mut Vec<u32>) -> usize {
    let mask_m = ((1u32 << bits_of(m as usize)) - 1) as u16;
    let mut complete = 0;
    while complete < limit {
        let mut l = match *phase {
            Phase::Rest(l) => l,
            Phase::First => {
                loop {
                    if pos == words.len() { return pos; }
                    let v = (words[pos] & mask_m) as u32;
                    pos += 1;
                    if v < m { firsts.push(v); break; }
                }
                m - 1
            }
        };
        while l > 0 {
            let bits = bits_of(l as usize);
            let lo = if bits == 0 { 0 } else { 1u32 << (bits - 1) };
            let mask = ((1u32 << bits) - 1) as u16;
            let mut used = 0;
            for &y in &words[pos..] {
                if l == lo { break; }
                l -= (((y & mask) as u32) < l) as u32;
                used += 1;
            }
            pos += used;
            if l > lo { *phase = Phase::Rest(l); return pos; }
        }
        ends.push(pos as u32);
        complete += 1;
        *phase = Phase::First;
    }
    pos
}

/// A stretch of the stream that one thread works on: whole blocks of 624 numbers. The numbers
/// themselves are not kept: a part is made again from the block before it when it is needed.
struct Part {
    index: usize,
    /// The block of the generator before the first block of the part; for the part the
    /// stream is in (`resume`), its first block itself.
    start: [u32; N],
    resume: bool,
    /// The numbers of the first block that were given out before (with `resume` only).
    skip: usize,
    /// What [`advance`] finds from `skip` on if a permutation starts there: the first
    /// elements, the places in the part where the permutations end, and the state at the
    /// end of the part.
    firsts: Vec<u32>,
    ends: Vec<u64>,
    end: Phase,
}

/// The blocks of a part one after the other: the block as the generator holds it, and the
/// upper halves of its numbers.
struct Blocks {
    raw: [u32; N],
    top: [u16; N],
    resume: bool,
    /// The number of the block (from 0), once [`Blocks::next`] made it.
    b: usize,
    made: bool,
}
impl Blocks {
    fn of(part: &Part) -> Blocks { Blocks { raw: part.start, top: [0u16; N], resume: part.resume, b: 0, made: false } }
    fn next(&mut self) {
        if self.made { self.b += 1; }
        if self.made || !self.resume {
            let old = self.raw;
            next_block(&old, &mut self.raw);
        }
        self.made = true;
        for (t, &y) in self.top.iter_mut().zip(self.raw.iter()) { *t = (temper(y) >> 16) as u16; }
    }
}

/// What the threads of [`Stream::sample_firsts`] share: the block before the next part, the
/// number of parts handed out and of parts put in their place, and whether enough is drawn.
struct Shared {
    last: [u32; N],
    resume: bool,
    skip: usize,
    next: usize,
    placed: usize,
    stop: bool,
}

impl Stream {
    /// [`Stream::sample_first`]`(m)` `count` times: the places of the first elements, in the
    /// order of the draws, and the stream is left where these draws leave it.
    ///
    /// With several threads and enough draws the stream is worked on in parts. One thread at
    /// a time runs the generator over the next part (a block is made from the block before
    /// it, nothing more is computed) to find the block the part after it starts from; each
    /// thread then makes the numbers of its part again and looks at them as if a permutation
    /// started at the first of them. That is a guess: where a permutation starts in a part
    /// is known only when the part before is done. So the parts are put in their place one
    /// after the other by the calling thread, which knows the true state at the start of a
    /// part and follows it through the numbers until a permutation ends where the guess has
    /// one end: from there on the two are the same computation on the same numbers, and the
    /// guess is taken. If that never happens in a part, the whole part is followed. Nothing
    /// rests on the guess being good but the time. Two readers of the same numbers fall into
    /// step after about 0.3 m^2 numbers (half of the time; nine times in ten after 1.3 m^2),
    /// so a part has many times that.
    pub fn sample_firsts(&mut self, m: usize, count: usize, threads: usize) -> Vec<u32> {
        // a permutation takes about 1.35 m numbers
        let total = 1.35 * m as f64 * count as f64;
        let square = (m * m) as f64;
        if threads <= 1 || !(2..=32768).contains(&m) || total < 4e6 || total < 16.0 * square {
            return (0..count).map(|_| self.sample_first(m) as u32).collect();
        }
        let words = (total / (4 * threads) as f64).clamp(8.0 * square, 30.0 * square);
        self.sample_firsts_in_parts(m, count, threads, (words / N as f64).ceil() as usize)
    }

    /// The layout in parts of [`Stream::sample_firsts`], for 1 <= m <= 2^15 and count >= 1.
    fn sample_firsts_in_parts(&mut self, m: usize, count: usize, threads: usize, blocks: usize) -> Vec<u32> {
        use std::sync::{mpsc, Condvar, Mutex};
        let m = m as u32;
        let resume = self.mti < N;
        let shared = Mutex::new(Shared { last: self.mt, resume, skip: if resume { self.mti } else { 0 }, next: 0, placed: 0, stop: false });
        let wake = Condvar::new();
        let (send, receive) = mpsc::channel::<Part>();
        let mut out: Vec<u32> = Vec::with_capacity(count + 1);
        let mut last_state: Option<Stream> = None;
        std::thread::scope(|scope| {
            for _ in 0..threads {
                let (send, shared, wake) = (send.clone(), &shared, &wake);
                scope.spawn(move || loop {
                    // the next part: where it starts, and under the lock the generator is
                    // run to where the part after it starts
                    let mut part = {
                        let mut g = shared.lock().unwrap();
                        while !g.stop && g.next > g.placed + threads { g = wake.wait(g).unwrap(); }
                        if g.stop { break; }
                        let part = Part { index: g.next, start: g.last, resume: g.resume, skip: g.skip, firsts: Vec::new(), ends: Vec::new(), end: Phase::First };
                        g.next += 1;
                        let mut other = [0u32; N];
                        for _ in 0..blocks - g.resume as usize {
                            next_block(&g.last, &mut other);
                            std::mem::swap(&mut g.last, &mut other);
                        }
                        g.resume = false;
                        g.skip = 0;
                        part
                    };
                    let mut blocks_of = Blocks::of(&part);
                    let mut ends: Vec<u32> = Vec::new();
                    for b in 0..blocks {
                        blocks_of.next();
                        ends.clear();
                        advance(m, &mut part.end, &blocks_of.top, if b == 0 { part.skip } else { 0 }, usize::MAX, &mut part.firsts, &mut ends);
                        part.ends.extend(ends.iter().map(|&e| (b * N) as u64 + e as u64));
                    }
                    if send.send(part).is_err() { break; }
                });
            }
            drop(send);
            // the parts in their order
            let mut waiting: std::collections::BTreeMap<usize, Part> = std::collections::BTreeMap::new();
            let mut phase = Phase::First;
            let mut complete = 0usize;
            let mut one_end: Vec<u32> = Vec::new();
            'parts: for part in receive.iter() {
                waiting.insert(part.index, part);
                loop {
                    let placed = shared.lock().unwrap().placed;
                    let Some(part) = waiting.remove(&placed) else { break };
                    // the true state through the numbers of the part until it meets the guess
                    let mut adopt = if phase == Phase::First { Some(0) } else { None };
                    // the place in the part after the last number used, once enough is drawn
                    let mut stop_at: Option<u64> = None;
                    if adopt.is_none() {
                        let mut blocks_of = Blocks::of(&part);
                        'follow: for b in 0..blocks {
                            blocks_of.next();
                            let mut pos = if b == 0 { part.skip } else { 0 };
                            loop {
                                one_end.clear();
                                pos = advance(m, &mut phase, &blocks_of.top, pos, 1, &mut out, &mut one_end);
                                if one_end.is_empty() { break; }
                                complete += 1;
                                let place = (b * N + pos) as u64;
                                if complete == count { stop_at = Some(place); break 'follow; }
                                if let Ok(j) = part.ends.binary_search(&place) { adopt = Some(j + 1); break 'follow; }
                            }
                        }
                    }
                    if let (Some(j), None) = (adopt, stop_at) {
                        let (available, need) = (part.ends.len() - j, count - complete);
                        if available >= need {
                            out.extend_from_slice(&part.firsts[j..j + need]);
                            complete = count;
                            stop_at = Some(part.ends[j + need - 1]);
                        } else {
                            out.extend_from_slice(&part.firsts[j..]);
                            complete += available;
                            phase = part.end;
                        }
                    }
                    let mut g = shared.lock().unwrap();
                    if let Some(place) = stop_at {
                        g.stop = true;
                        wake.notify_all();
                        drop(g);
                        // the state after the last number used: its block, and the place in it
                        let b = ((place - 1) / N as u64) as usize;
                        let mut blocks_of = Blocks::of(&part);
                        for _ in 0..=b { blocks_of.next(); }
                        last_state = Some(Stream::from_state(blocks_of.raw, (place - (b * N) as u64) as usize));
                        break 'parts;
                    }
                    g.placed += 1;
                    wake.notify_all();
                }
            }
        });
        *self = last_state.expect("the draws end in a part");
        out.truncate(count);
        out
    }
}

/// What the C function rnorm(mu, sigma) does before it draws.
pub enum RnormCase {
    /// No number is drawn: the result is NaN (a parameter is invalid) or mu (sigma is 0 or mu
    /// is infinite).
    Fixed(f64),
    /// mu + sigma * norm_rand()
    Draw,
}

#[inline]
pub fn rnorm_case(mu: f64, sigma: f64) -> RnormCase {
    if mu.is_nan() || !sigma.is_finite() || sigma < 0. { return RnormCase::Fixed(f64::NAN); }
    if sigma == 0. || !mu.is_finite() { RnormCase::Fixed(mu) } else { RnormCase::Draw }
}

/// norm_rand() from the number [`Stream::norm_uniform`] made of its two uniform numbers.
#[inline]
pub fn finish_norm(u: f64) -> f64 { qnorm(u / BIG, 0.0, 1.0, true, false) }

#[cfg(test)]
mod tests {
    use super::*;
    use fast_rlib::rng::Rng;

    /// The words of a stream through the plain generator: unif_rand() is the word times 2^-32.
    fn word(r: &mut Rng) -> u32 { (r.unif_rand() * 4294967296.0) as u32 }

    #[test]
    fn same_numbers_as_rng() {
        for seed in [0, 1, 42, -7, i32::MAX, i32::MIN + 1] {
            let (mut a, mut b) = (Rng::set_seed(seed), Stream::set_seed(seed));
            for _ in 0..3000 { assert_eq!(a.unif_rand().to_bits(), b.unif_rand().to_bits()); }
            for _ in 0..3000 { assert_eq!(a.norm_rand().to_bits(), b.norm_rand().to_bits()); }
            for (mu, sigma) in [(0.5, 2.0), (1.0, 0.0), (f64::INFINITY, 1.0), (f64::NAN, 1.0), (1.0, -1.0), (1.0, f64::INFINITY), (-3.0, 1e-3)] {
                assert_eq!(a.rnorm1(mu, sigma).to_bits(), b.rnorm1(mu, sigma).to_bits());
            }
            assert_eq!(word(&mut a), b.next_u32());
        }
    }

    #[test]
    fn same_indices_as_rng() {
        let (mut a, mut b) = (Rng::set_seed(3), Stream::set_seed(3));
        let mut sizes: Vec<usize> = (1..=300).collect();
        for k in 8..=31 { for d in [-1i64, 0, 1] { sizes.push(((1i64 << k) + d) as usize); } }
        for _ in 0..20 {
            for &dn in &sizes { assert_eq!(a.unif_index(dn as f64), b.unif_index(dn) as f64, "dn {dn}"); }
        }
        assert_eq!(word(&mut a), b.next_u32());
        // the masks of the classes are those of R's ceil(log2(dn))
        for dn in 1..=140000usize { assert_eq!(bits_of(dn), (dn as f64).glibc_log2().ceil() as u32, "dn {dn}"); }
    }

    #[test]
    fn same_permutations_as_rng() {
        for seed in [5, 99] {
            let (mut a, mut b) = (Rng::set_seed(seed), Stream::set_seed(seed));
            let mut sizes: Vec<usize> = (1..=70).collect();
            sizes.extend([127, 128, 129, 255, 256, 257, 430, 511, 512, 513, 863, 1024, 5000, 32767, 32768, 32769, 40000, 65536, 65537, 70000]);
            for _ in 0..3 {
                for &m in &sizes {
                    // the plain path: the first draw, and the m - 1 others thrown away
                    let first = a.unif_index(m as f64) as usize;
                    let mut left = m - 1;
                    while left > 0 { a.unif_index(left as f64); left -= 1; }
                    assert_eq!(first, b.sample_first(m), "m {m}");
                    assert_eq!(word(&mut a), b.next_u32(), "the place in the stream after m {m}");
                }
            }
        }
    }

    #[test]
    fn state_round_trip() {
        let mut a = Stream::set_seed(11);
        for _ in 0..1000 { a.next_u32(); }
        let (mt, mti) = a.state();
        let mut b = Stream::from_state(*mt, mti);
        for _ in 0..2000 { assert_eq!(a.next_u32(), b.next_u32()); }
    }
    #[test]
    fn parts_give_the_same_as_one_after_the_other() {
        let mut compared = 0;
        for seed in [1, 8] {
            for &(m, count) in &[(1usize, 40usize), (2, 3000), (3, 1), (5, 2000), (17, 900), (100, 700), (388, 300), (863, 120), (5000, 9), (32768, 3)] {
                for before in [0usize, 1, 623, 624, 1000] {
                    for (threads, blocks) in [(2, 1), (3, 2), (4, 7), (2, 64)] {
                        let mut a = Stream::set_seed(seed);
                        for _ in 0..before { a.next_u32(); }
                        let mut b = a.clone();
                        let want: Vec<u32> = (0..count).map(|_| a.sample_first(m) as u32).collect();
                        let got = b.sample_firsts_in_parts(m, count, threads, blocks);
                        assert_eq!(got, want, "seed {seed} m {m} count {count} before {before} threads {threads} blocks {blocks}");
                        assert!(a.state() == b.state(), "the state after: seed {seed} m {m} before {before} blocks {blocks}");
                        assert_eq!(a.next_u32(), b.next_u32());
                        compared += 1;
                    }
                }
            }
        }
        // the entry that chooses the layout
        let (mut a, mut b) = (Stream::set_seed(4), Stream::set_seed(4));
        let want: Vec<u32> = (0..20000).map(|_| a.sample_first(300) as u32).collect();
        assert_eq!(b.sample_firsts(300, 20000, 4), want);
        assert_eq!(a.next_u32(), b.next_u32());
        assert_eq!(compared, 400);
    }
}
