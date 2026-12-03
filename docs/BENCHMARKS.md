# Benchmarks

What `mr_fast` costs next to the originals (TwoSampleMR 0.7.14, MRPRESSO 1.0, ieugwasr 1.2.1
with PLINK 1.90b7.2, in R 4.3.3 with its reference BLAS) on the two public campaigns of
[VALIDATION.md](VALIDATION.md), on the hard cases, and as the problem grows. Every number is
in [`validation/bench/results`](../validation/bench/results) and comes from the scripts of
[`validation/bench`](../validation/bench), whose README says how to repeat the runs.
3 December 2026, the binary of the commit "mr_fast on fast_core v0.4.0", release build.

## How it was measured

* **Machine.** A 4-core cloud machine (Intel Xeon, 2.1 GHz), 15 GB, Ubuntu 24.04.
* **Data.** On a local disk, the files in the file cache (one exception is named below).
* **CPU time is what is compared.** User plus system seconds, of the process and of the
  processes it starts (PLINK under R). Wall time and peak memory stand beside it.
* **One thread** for every program unless the column says four. The originals have no
  threads of their own.
* **The originals.** One R process per unit of work (a trait pair, a table of the gene
  expression campaign, a clumping). CPU and wall time are taken around each call of the
  original, with the arguments of the campaign scripts. They do **not** include R's start-up
  and the loading of the packages (0.34 CPU s, 0.6 s wall with the files in the cache; measured
  once, `startup.tsv`) and do **not** include reading the tables. This holds for every number of
  the originals on this page.
* **mr_fast.** One process per call, timed from its start to its end: start-up, reading the
  tables and writing the results are **included**. A call under 20 s was run three times and
  the run with the smallest wall time is kept.
* **How many runs at once.** The originals ran three R processes side by side, each on one
  thread, with one core left free and memory to spare (each process under 0.5 GB). The same
  calls made alone and three at a time differ by about 3 % in CPU time, which is also the
  difference between two runs made alone (`parallel_check.tsv`: 30.4 and 31.1 s alone; 31.0,
  31.8 and 32.1 s three at a time). Clumping on the full panel by the original, every run of
  mr_fast and every run of Genal were made alone, with nothing beside them.
* **Peak memory.** The originals: the high-water mark of the R process after the call, the
  packages included (an R process with the packages loaded and nothing computed holds
  75 MB); for clumping the largest process of the tree, which is PLINK. mr_fast: the largest
  resident set of the process.
* **What is measured and what is derived.** MR-PRESSO in R costs hours on the trait campaign.
  It was run on 24 of the 72 pairs of that stage (three outcomes for each of the eight
  exposures, drawn with a fixed seed) and on one pair of 835 instruments. Its time follows
  the exposure: the three measured pairs of an exposure lie within 4 % of their mean. A pair
  that was not run is given the mean of the measured pairs of its exposure
  (`presso_estimate.tsv`). Every other number of the originals is measured, on every call.

## Totals of the two campaigns

CPU seconds. "exact" is `--exact`, "default" the default mode. The ratio is the original's
CPU time over that of the default mode on one thread.

**Traits** (ten traits, 90 ordered pairs of 64 to 835 instruments):

| Stage | Calls | Original | mr_fast exact, 1 thread | mr_fast default, 1 thread | default, 4 threads: CPU, wall | Ratio | Peak memory: original, mr_fast |
|---|---|---|---|---|---|---|---|
| Clumping, `ld_clump_local`, panel of 8.5 million variants | 10 | 36.1 | 10.2 | 10.2 | 15.5, 6.0 | 3.5 | 455 MB, 664 MB |
| `harmonise_data` | 90 | 2.2 | 0.66 | 0.77 | 0.78, 0.82 | 2.9 | 81 MB, 10 MB |
| `mr()`, 17 methods | 90 | 2,059 | 263 | 260 | 278, 102 | 7.9 | 226 MB, 32 MB |
| Heterogeneity, pleiotropy, single SNP, leave one out, Steiger direction | 90 (5 calls each in R) | 38.2 | 9.5 | 10.0 | 11.1, 7.9 | 3.8 | 226 MB, 34 MB |
| MR-PRESSO, the 72 pairs of at most 500 instruments | 72 | 29,535 (**9,845 measured on 24 pairs, 19,690 estimated for the other 48**) | 19.8 | 19.5 | 27.1, 9.1 | 1,514 | 171 MB, 13 MB |
| All stages | | 31,670 (of which 19,690 estimated) | 303 | 301 | 332, 126 | 105 | |
| All stages but MR-PRESSO (all measured) | | 2,135 | 284 | 281 | 305, 117 | 7.6 | |

**Gene expression** (4,564 genes as exposures, the ten traits as outcomes: 220 tables, 40,221
pairs, most of one or two instruments):

| Stage | Calls | Original | mr_fast exact, 1 thread | mr_fast default, 1 thread | default, 4 threads: CPU, wall | Ratio | Peak memory: original, mr_fast |
|---|---|---|---|---|---|---|---|
| Clumping, `ld_clump`, 4,564 ids, panel of 334,614 variants | original 3 (one PLINK run per id), mr_fast 1 | 441 | 1.55 | 1.58 | 1.76, 0.87 | 279 | 176 MB, 287 MB |
| `harmonise_data` | 220 | 236 | 2.0 | 11.5 | 15.3, 5.2 | 20 | 82 MB, 11 MB |
| `mr()`, default methods, chromosomes 1 to 18 | 180 | 7,601 | 173 | 176 | 181, 52 | 43 | 148 MB, 7 MB |
| `mr()`, 17 methods, chromosomes 19 to 22 | 40 | 2,143 | 49.3 | 50.2 | 51.8, 15.8 | 43 | 147 MB, 7 MB |
| Heterogeneity, pleiotropy, single SNP, leave one out, Steiger direction | 220 (5 calls each in R) | 369 | 4.9 | 6.8 | 7.8, 3.7 | 54 | 190 MB, 12 MB |
| MR-PRESSO, chromosomes 19 to 22, the 80 pairs of four instruments or more | original 80, mr_fast 40 (one per table) | 396 | 0.18 | 0.25 | 0.34, 0.23 | 1,586 | 190 MB, 7 MB |
| All stages (all measured) | | 11,187 | 231 | 247 | 258, 78 | 45 | |

Both campaigns: 42,858 CPU s of the originals (11.9 hours, of which 5.5 hours are the
estimate for MR-PRESSO) against 547 CPU s of the default mode on one thread (9.1 minutes),
and 203 s of wall time on four threads. Without the estimated part: 23,168 s measured.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/totals-dark.svg">
  <img alt="CPU seconds of the originals and of mr_fast for every stage of the two public campaigns, on a logarithmic axis: from 2.9 times less for harmonise_data on 90 trait pairs to about 1,500 times less for MR-PRESSO" src="img/totals-light.svg" width="760">
</picture>

<sub>Each pair of bars is one stage of one campaign: the CPU seconds of the original summed
over its calls, and those of mr_fast in the default mode on one thread. The bar of MR-PRESSO
on the traits is two thirds estimate.</sub>

What the tables show:

* The gain differs by two orders of magnitude between stages. It is small where R does
  little per call (`harmonise_data` on a trait pair: 25 ms in R) and where the work is
  arithmetic that R already does in compiled code (`mr()` with 17 methods on pairs of
  hundreds of instruments: 4.8 to 22 times per pair, median 8). It is large where R repeats
  a costly set-up per pair, per simulation or per id: `mr()` on many small pairs (34 to 51
  times per table), MR-PRESSO, one PLINK run per gene.
* The two modes cost the same, with one exception: `harmonise` in the default mode on the
  gene tables takes 11.5 s where `--exact` takes 2.0 s, because every pair is read and
  harmonised as a table of its own.
* Four threads lower the wall time of `mr` by 2.5 to 3.4 times and add 3 to 7 % of CPU
  time. They do nothing for `harmonise` on single pairs and little for the sensitivity
  analyses of single pairs. For clumping they cost half as much CPU time again.
* **mr_fast needs more memory than the original for clumping**: 664 MB against PLINK's 455 MB
  on the panel of 8.5 million variants, 287 MB against 176 MB on the gene table. For `mr`
  and `presso` on a pair or a table of the campaigns it needs 7 to 34 MB where the R process
  holds 150 to 230 MB.

## The hard cases

CPU s, wall s in brackets where it differs, peak memory.

| Case | Original | mr_fast exact, 1 thread | mr_fast default, 1 thread | mr_fast default, 4 threads |
|---|---|---|---|---|
| MR-PRESSO, the pair of 430 rows (423 kept) of the step 6 table, `GCST90029026_GCST90029007` | 518, 169 MB | 0.41, 11 MB | 0.38, 12 MB | 0.61 (0.21), 13 MB |
| MR-PRESSO, a pair of 835 instruments, `GCST90029008_GCST90029021` | 1,099 (18.5 minutes), 220 MB | 1.64, 19 MB | 1.63, 20 MB | 2.45 (0.76), 20 MB |
| MR-PRESSO, all 18 pairs of 588 to 835 instruments | not run but for the pair above | 18.7 | 18.8 | 25.6 (8.0) |
| `mr()`, 17 methods, the same pair of 835 | 50.6, 188 MB | 10.3, 28 MB | 10.2, 32 MB | 11.2 (3.9), 63 MB |
| Clumping one trait of 304,956 rows, panel of 8.5 million variants | 4.4, 455 MB | 1.59, 663 MB | 1.57, 664 MB | 2.28 (1.15), 664 MB |
| Clumping the gene table, 4,564 ids, 709,545 rows | 441, 176 MB | 1.55, 464 MB | 1.58, 287 MB | 1.76 (0.87), 304 MB |

* The validation campaign never ran MR-PRESSO in R above 500 instruments, on the estimate
  that it would need hours. It does not: the pair of 835 took 18.5 minutes here. Its result
  was compared with `mr_fast presso --exact` on the same table and is identical on every
  number (main results, global test, the 835 rows of the outlier test, the distortion test;
  `validation/bench/check_presso_835.py`). This is one pair; the other 17 were not run in R.
* `mr()` with every method on the largest pair is the smallest gain of the tool, 5 times.
  The nine pairs of this exposure take R 49 to 75 s and mr_fast 9.7 to 10.3 s.
* Clumping one trait is 2 to 4 times less CPU time and more memory. The first clumping of
  the session waited 27 s for the panel to be read from the disk (wall 28 s, CPU 1.3 s);
  this is the one run on this page whose files were not in the cache, and the reason why
  CPU time is compared.

## Time and memory as the problem grows

### Instruments of one pair

4 to 300 instruments drawn from the pair of 835, and the pair itself.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/scaling-instruments-dark.svg">
  <img alt="CPU seconds against the number of instruments of one pair, for mr() with the default methods, mr() with 17 methods and MR-PRESSO, original and mr_fast" src="img/scaling-instruments-light.svg" width="900">
</picture>

| Instruments | `mr()` default: original, mr_fast | `mr()` 17 methods: original, mr_fast | MR-PRESSO: original, mr_fast |
|---|---|---|---|
| 4 | 2.56, 0.078 | 5.0, 0.15 | 2.9, 0.004 |
| 10 | 2.72, 0.081 | 5.6, 0.19 | 8.5, 0.006 |
| 30 | 2.62, 0.091 | 5.4, 0.20 | 23.3, 0.005 |
| 100 | 2.82, 0.15 | 5.6, 0.48 | 95, 0.044 |
| 300 | 3.95, 0.29 | 12.9, 1.40 | 423, 0.25 |
| 835 | 3.78, 0.60 | 50.6, 10.2 | 1,099, 1.63 |

(CPU s; mr_fast in the default mode on one thread; `scaling.tsv` has the exact mode, four
threads and the memory.)

* The original line of `mr()`: flat at 2.6 s up to 100 instruments (the two mode methods
  cost the same whatever the size), then rising. mr_fast rises from the start, so the ratio
  falls from 33 at 4 instruments to 6 at 835 (default methods) and from 34 to 5 (17 methods).
* The original line of MR-PRESSO: 0.7 to 1.4 s per instrument. mr_fast: 5 ms up to 30
  instruments, then with the square of the number. The ratio is between 700 and 4,700.
* The dotted line is Genal, which is no port (see "Other tools"): flat near 0.7 s for a
  pair, below mr_fast from about 300 instruments on.
* The lines of the two modes of mr_fast lie on each other. The line of four threads is CPU
  time, which is higher; the wall time is 2 to 3 times lower from 100 instruments on.

### Number of pairs

`mr()` with the default methods on the tables of the gene expression campaign, drawn in
random order: 113, 1,099, 10,198 and all 40,221 pairs. The original is the sum of its calls,
one per table; mr_fast is one call on one table that holds them all.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/scaling-pairs-dark.svg">
  <img alt="CPU seconds against the number of exposure-outcome pairs for mr() with the default methods, and against the number of ids for clumping, original and mr_fast" src="img/scaling-pairs-light.svg" width="760">
</picture>

| Pairs | Original, CPU s | mr_fast default, 1 thread: CPU s, peak memory | mr_fast default, 4 threads: CPU s, wall s | mr_fast exact, 1 thread: CPU s, peak memory |
|---|---|---|---|---|
| 113 | 18.7 | 0.46, 7 MB | 0.43, 0.15 | 0.45, 9 MB |
| 1,099 | 223 | 5.1, 13 MB | 5.1, 1.3 | 5.2, 29 MB |
| 10,198 | 2,338 (39 minutes) | 56, 78 MB | 56, 14 | 56, 220 MB |
| 40,221 | 8,685 (2.4 hours) | 201, 292 MB | 214, 55 | 202, 855 MB |

* Both lines are straight: 0.22 s a pair for the original, 5 ms for mr_fast, 43 times.
  In R the time is that of the pairs with three instruments or more (3.2 s each with the
  default methods, 6.3 s with 17 methods); a pair of one or two costs it 4 to 10 ms.
* The memory of mr_fast grows with the table (it holds the table and the results): 292 MB
  for 40,221 pairs in the default mode, 855 MB with `--exact`, which keeps the whole table
  as R does. R, called once per table, stays at 150 MB; it was not run on one table of
  40,221 pairs.

### Number of ids in clumping

`ld_clump` on 1, 10, 100, 1,000 and all 4,564 genes (right panel above).

| Ids | Original: CPU s, peak memory | mr_fast default, 1 thread: CPU s, peak memory |
|---|---|---|
| 1 | 0.56, 110 MB | 0.03, 20 MB |
| 10 | 1.3, 110 MB | 0.03, 20 MB |
| 100 | 9.5, 113 MB | 0.06, 27 MB |
| 1,000 | 95, 168 MB | 0.42, 88 MB |
| 4,564 | 441, 176 MB | 1.58, 287 MB |

* The original starts PLINK once per id: 0.1 s an id on this panel of 334,614 variants.
  On the full panel of 8.5 million variants one start costs 3.1 to 4.4 s.
* mr_fast reads the panel once; from 1,000 ids on its memory is that of the rows of the
  table, and above that of the original.

### Peak memory at the same sizes

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/scaling-memory-dark.svg">
  <img alt="Peak memory against the size of the problem for the four series above, original and mr_fast" src="img/scaling-memory-light.svg" width="900">
</picture>

The original's line is the R process (140 to 230 MB, of which 75 MB are the packages), and
for clumping the larger of R and PLINK. mr_fast stays at 7 MB up to 100 instruments and
below 65 MB for one pair of 835. It crosses the original's line between 10,198 and 40,221 pairs in
one table and between 1,000 and 4,564 ids in one clumping table.

## Other tools

Issue 8 names Genal and LaScaMolMR.

**Genal 1.8.0** (Python, `pip install genal-python`) installed. It is no port: its methods
are written anew with numpy, its random numbers are its own, and its results are not those
of TwoSampleMR. Its functions were given the kept rows of the same harmonised tables, one
thread, CPU time around the computation (`validation/bench/other_tools.py`). The Python
process holds 215 MB with Genal imported; the import costs 1 to 2 CPU s.

CPU s, one thread; mr_fast in the default mode:

| Input | TwoSampleMR or MR-PRESSO | mr_fast | Genal |
|---|---|---|---|
| MR methods, the 90 trait pairs | 2,059 (17 methods) | 260 (17 methods) | 137 (its 12 methods) |
| MR methods, one pair of 4, 30, 100, 300, 835 instruments | 5.0, 5.4, 5.6, 12.9, 50.6 | 0.15, 0.20, 0.48, 1.40, 10.2 | 0.62, 0.71, 0.96, 1.30, 2.60 |
| The five default methods, one pair of 4, 30, 100, 300, 835 instruments | 2.56, 2.62, 2.82, 3.95, 3.78 | 0.078, 0.091, 0.15, 0.29, 0.60 | 0.73, 0.69, 0.86, 1.29, 2.37 |
| The five default methods, gene tables of 113, 1,099, 10,198, 40,221 pairs | 18.7, 223, 2,338, 8,685 | 0.46, 5.1, 56, 201 (peak 292 MB) | 3.7, 46, 480, 1,769 (peak 1.8 GB) |
| MR-PRESSO, the 90 trait pairs | 72 pairs: 29,535, two thirds estimated; 18 pairs: not run | 38.3 | 5.1 |
| MR-PRESSO, one pair of 4, 30, 100, 300, 835 instruments | 2.9, 23.3, 95, 423, 1,099 | 0.004, 0.005, 0.044, 0.25, 1.63 | 0.022, 0.024, 0.039, 0.047, 0.077 |

(Genal's pair counts on the gene tables are 110, 1,063, 9,916 and 39,151: it was given the
pairs that have a kept row.)

* On many small pairs mr_fast costs 9 times less CPU time than Genal and a sixth of the
  memory at 40,000 pairs.
* **On large pairs Genal costs less than mr_fast**: from about 300 instruments for its MR
  methods (2.6 s against 10.2 s at 835, for 12 methods against 17), and from about 100
  instruments for MR-PRESSO (0.08 s against 1.6 s at 835). Genal computes the leave-one-out
  estimates of MR-PRESSO in closed form and draws its own random numbers; mr_fast makes the
  simulations of the original, draw for draw.

How far Genal's numbers are from the originals' on the 90 trait pairs
(`other_tools_agreement.tsv`; the originals' numbers are those of `mr_fast --exact`, which
are theirs bit for bit; relative differences, median and largest over the pairs):

| Genal's method | Estimate | Standard error |
|---|---|---|
| IVW (three forms), MR Egger | 7e-16, largest 4e-14 | 3e-16, largest 1e-15 |
| Weighted, penalised weighted and simple median | 1e-14 or less, largest 2e-12 | 2 %, largest 11 % (bootstrap) |
| Simple mode | 5 %, largest 160 % | 3 %, largest 13 % |
| Weighted mode | 7 %, largest 25 times the value | 4 %, largest 17 % |
| MR Egger bootstrap | 34 %, largest 13 times the value | 6 %, largest 35 % |
| Unweighted regression | 6e-16 | 99 % (another definition of the standard error) |
| Sign concordance test | identical | |
| MR-PRESSO, raw estimate and observed RSS | 5e-16, largest 4e-14 | 2e-16 |
| MR-PRESSO, outlier-corrected estimate | 10 %, largest 45 times the value | 1.4 %, largest 9 % |

Where no random number enters, Genal agrees with the originals to rounding. Where one does
(bootstrap standard errors, the outliers MR-PRESSO removes) or where the method is built
differently (the mode estimates, the Egger bootstrap), it gives other numbers: the number
of outliers of MR-PRESSO is the same in 14 of the 90 pairs (in the one pair looked at, 51
against 52). The largest differences of an estimate are pairs whose estimate is near zero.
None of this says which of the two is the better estimate; it says that Genal cannot stand
in for TwoSampleMR where an analysis has to be reproduced.

**LaScaMolMR** (Julia) was not measured. It is not in Julia's general registry, and the
installation from its repository was not carried out in this session.

**Genal's clumping** was not measured: it calls PLINK 2, which is not on this machine.

## When the original is the better choice

* **A handful of pairs in an R session that is open.** One `mr()` with the default methods
  takes R 2.6 s for a pair of three instruments or more and 4 ms for a pair of one or two.
  For ten pairs that is half a minute at most. mr_fast would save it, and costs writing the
  table and reading the result.
* **`harmonise_data`.** 25 ms a trait pair in R, 1 s a table of 180 pairs. There is nothing
  to gain below thousands of pairs.
* **The sensitivity analyses of a few large pairs.** 38 s against 10 s for all 90 trait
  pairs.
* **Clumping one trait on the full panel.** 3 to 4 s with PLINK against 1 to 2 s, and
  mr_fast needs 0.2 GB more memory.
* **`mr()` with every method on one pair of hundreds of instruments.** 50 s against 10 s:
  a gain, but not one that changes what can be done.

The gain is worth having from about a hundred pairs of three instruments or more (R: 5
minutes with the default methods, mr_fast: under 10 s), for any MR-PRESSO from ten instruments on
(8 s against 6 ms; 100 instruments: 95 s against 0.04 s), and for clumping from ten ids on
(1.3 s against 0.03 s; 1,000 ids: 95 s against 0.4 s).

## What was not measured, and why

* MR-PRESSO in R on 48 of the 72 trait pairs and on 17 of the 18 pairs above 500
  instruments: about 6 CPU hours more. The 48 are estimated as said above; nothing is
  claimed for the 17.
* `mr_fast mv` and `mr_fast ld`: they are outside the two campaigns.
* `--plain`: it is the reference of the tests, not what a user runs. Its step 6 timings are
  in VALIDATION.md.
* The originals on several threads: they have none. The validation campaign ran several R
  processes side by side, which is what the sum of CPU time describes.
* Other machines, a network file system, a cold file cache.
* The sum of what R costs before it computes: 0.34 CPU s per process for start-up and
  packages, and reading the tables (with the exact number parser of the validation scripts,
  which is not what a user would call). The 398 R processes of this benchmark used 7.31 CPU
  hours in all, of which 7.25 hours are the timed calls.

Against the step 6 timings of VALIDATION.md (wall s, one thread, same machine type): `mr`
with every method on the pair of 835 took 9.6 s there and 10.3 s here; `presso` on the pair
of 835 took 1.29 s there and 1.65 s here, on the pair of 430 rows 0.34 s and 0.41 s;
clumping the trait of 3,232 rows 0.70 s and 0.80 s; clumping the 4,564 genes 1.06 s and
1.59 s. The move to fast_core is not the cause: the binaries built before it (after step 6 and
after step 7) take the same time as this one on this machine today (`presso` on the pair of
835: 1.66, 1.73 and 1.74 CPU s; clumping the 4,564 genes: 1.64, 1.65 and 1.57 s). The step 6
figures were taken in another session of the same machine type; the machine
of that session being faster is the likeliest cause and is not established. Every ratio on
this page is of two programs measured on one machine in one night.

## Proposed for the README

The three numbers:

1. **The gain:** "MR on 40,221 gene-trait pairs: 2.4 CPU hours in TwoSampleMR, 3.4 CPU
   minutes in mr_fast (43 times less), 55 s on four threads." It is the case the tool is
   for, both figures are measured on every call, and the ratio is the same from 100 pairs to
   40,221. Next to it, in the text and not in the header: MR-PRESSO about 1,500 times less,
   `mr()` with every method on large pairs 5 to 8 times.
2. **The validation:** identical to the originals on every bit of the bundled key and of
   the two public campaigns (VALIDATION.md); to which this benchmark adds MR-PRESSO on a pair
   of 835 instruments.
3. **What is needed:** one binary for Linux x86-64; 7 to 35 MB for a table of the campaigns,
   0.3 GB for 40,000 pairs in one table, 0.7 GB for clumping on a panel of 8.5 million
   variants.

The one chart: `totals` (above). It shows every stage of both campaigns, the small ratios
beside the large ones, and marks the estimated part. The second choice is the left panel of
`scaling-pairs`, which is all measured and shows one straight gap of 43 times; it hides the
stages where the gain is 3 times.

What not to claim:

* No single factor for the tool. "78 times on the two campaigns" rests for half of the
  original's time on an estimate and is dominated by MR-PRESSO; "1,500 times" is one stage.
* Not "less memory": clumping needs more than PLINK, and one very large table more than R
  per table.
* Not a wall-clock ratio of four threads against R on one thread as a gain of the program.
* Not "faster than Genal": on pairs of hundreds of instruments Genal's own methods and its
  MR-PRESSO cost less CPU time than mr_fast. What mr_fast offers against it is the
  originals' numbers, and 9 times less CPU time on many small pairs.
* Nothing about LaScaMolMR.
