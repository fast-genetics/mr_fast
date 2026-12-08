<h1 align="center">mr_fast</h1>

<p align="center"><b>Mendelian randomisation for very many exposure-outcome pairs.<br>The numbers of TwoSampleMR, MR-PRESSO and PLINK clumping, bit for bit, at 43× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/mr_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/mr_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0--only-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-40%2C311%20pairs%20identical-1baf7a"></a>
</p>

| 43× | 0 of 40,311 | 1 file |
|:---:|:---:|:---:|
| less CPU time for `mr()` on 40,221 gene-trait pairs | exposure-outcome pairs differ from TwoSampleMR 0.7.14 and MR-PRESSO 1.0 | no dependencies, Linux, macOS, Windows |

mr_fast is a rewrite in Rust of the computations of a two-sample MR analysis: clumping the
instruments (`ieugwasr::ld_clump`, which runs PLINK 1.9), `harmonise_data()`, `mr()` with its
sensitivity analyses and the multivariable functions of TwoSampleMR, and MR-PRESSO. It does
not change the methods. It repeats the originals' arithmetic and their random numbers step
for step, so the output is the same.

For a handful of pairs in an open R session, use TwoSampleMR. This tool is for thousands of
pairs (every gene against every trait), and for MR-PRESSO at any size.

It covers harmonisation, the estimators and sensitivity tests, MR-PRESSO and clumping, not all of TwoSampleMR or PLINK: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/totals-dark.svg">
  <img alt="CPU seconds of the originals and of mr_fast for every stage of the two public campaigns, on a logarithmic axis: from 2.9 times less for harmonise_data on 90 trait pairs to about 1,500 times less for MR-PRESSO" src="docs/img/totals-light.svg" width="760">
</picture>

<sub>Each pair of bars is one stage of one of the two public validation campaigns: the CPU seconds of the original summed over its calls, and those of mr_fast on one thread. <b>Traits</b>: ten traits against each other, 90 pairs of 64 to 835 instruments. <b>Gene expression</b>: 4,564 genes against the ten traits, 40,221 pairs, most of one or two instruments. The gain is small where R does little per call and large where it repeats a set-up per pair, per simulation or per gene. The bar of MR-PRESSO on the traits is two thirds an estimate: the original was run on 24 of the 72 pairs.</sub>

## Install

```bash
curl -L -o mr_fast https://github.com/fast-genetics/mr_fast/releases/latest/download/mr_fast-x86_64-linux
chmod +x mr_fast && ./mr_fast selftest
```

One file, nothing else to install. That is the Linux binary for Intel or AMD processors
(x86-64, glibc 2.17 or newer), the reference platform, where the results are identical to
the originals. On other systems build it from source, which needs a Rust toolchain and a
few minutes:

```bash
git clone https://github.com/fast-genetics/mr_fast && cd mr_fast
cargo build --release && target/release/mr_fast selftest
```

| System | Against the reference |
|---|---|
| Linux, arm64 | identical on the bundled cases |
| macOS, Apple silicon | identical on the bundled cases |
| Windows, x86-64 | identical on the bundled cases |

No part of the program calls the system's maths library (`exp`, `log`, `pow` and the others
are those of glibc 2.39, carried in the binary), so every system gives the same bits.
`selftest` runs cases of the answer key through the build on your machine. No binary is
released for these three systems after version 0.1.1 (the releases up to it hold them): the routines
the results rest on are tested on all four systems in
[fast_core](https://github.com/fast-genetics/fast_core) before each of its releases.
Containers:
`docker run ghcr.io/fast-genetics/mr_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/mr_fast:latest`), or the Apptainer image of
the release, `mr_fast-<version>-x86_64.sif`.

## Quick start

```bash
mr_fast clump     --bfile panel --in eqtl.tsv --clump-r2 0.1 --out run/eqtl          # instruments
mr_fast harmonise --exposure run/eqtl.clumped.tsv --outcome outcome.tsv --out run/h   # harmonise_data()
mr_fast mr        --dat run/h.harmonised.tsv --heterogeneity --pleiotropy --out run/mr
mr_fast presso    --dat run/h.harmonised.tsv --OUTLIERtest --DISTORTIONtest --out run/presso
```

Tables are tab-separated text with the column names of TwoSampleMR: what
`data.table::fwrite(dat, sep = "\t", na = "NA")` writes is the input, and an output read
with `fread()` is the data frame the R function returns. One table holds any number of
exposure-outcome pairs; they run side by side on the threads. A runnable example on public
data is in [`examples/`](examples), and an R function that wraps the binary in
[`r/mr_fast.R`](r/mr_fast.R).

By default mr_fast runs with the changes listed under
[Errors of the originals that are fixed here](#errors-that-are-fixed). `--exact` gives the
originals' results exactly, errors included, for reproducing an existing analysis.

## Is it really the same?

| What was compared with TwoSampleMR 0.7.14, MRPRESSO 1.0, ieugwasr 1.2.1 and PLINK 1.90b7.2 | How much | Different |
|---|---:|---:|
| Bundled cases: every function in scope on small synthetic inputs, with the unusual ones (missing values, a standard error of 0, ties, p-values of 0, every error and warning) | 163 cases | **0** |
| Ten public traits against each other: `harmonise_data`, `mr()` with 17 methods, heterogeneity, pleiotropy, single SNP, leave one out, Steiger direction | 90 pairs | **0** |
| MR-PRESSO on these pairs, with the outlier and the distortion test | 73 pairs | **0** |
| Gene expression of 4,564 genes against the ten traits: `harmonise_data`, `mr()`, the same sensitivity analyses | 40,221 pairs | **0** |
| MR-PRESSO on the pairs of four instruments or more of four chromosomes | 80 pairs | **0** |
| Clumping: the ten traits on a panel of 8.5 million variants, and each of the 4,564 genes | 4,574 clumpings | **0** |

The comparison is of `--exact` on Linux x86-64, the reference platform, and it is on bits:
every number of every table, the warnings and the errors. All of it can be reproduced from
public data with the scripts of [`validation/`](validation); see
[docs/VALIDATION.md](docs/VALIDATION.md). The other three platforms run the bundled cases (163, and
the example) with the same bits at every release; the two public campaigns were run on Linux
x86-64 only.

Several methods draw random numbers (the bootstrap of MR-Egger and of the mode estimators,
the standard errors of the medians, the simulations of MR-PRESSO). mr_fast carries R's
generator, so with `--exact --seed S` a table gives what `set.seed(S); mr(dat)` gives: one
stream through all pairs, each pair depending on those before it. In the default mode every
pair has a stream of its own, from `--seed` and the pair's ids, and the tables state its
seed: a pair's rows are what R gives for that pair alone after `set.seed()` with that seed.
So a pair's result does not change with the other pairs of the table, their order, the
split into jobs or the number of threads. This was checked as an identity, not as a
statistical comparison: on all 40,311 pairs the default mode equals the exact mode run on
that pair alone with its seed, except where a named change says that it acted.

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of the originals that are fixed here</b></summary>

The default mode is the exact mode plus 17 named changes. `mr_fast changes` lists them,
`--without NAME[,NAME]` switches single ones off, and a run says where one acted: a line
with the name of the change for that pair in `PREFIX.messages.tsv`. The counts below are
from the two public campaigns (90 trait pairs, 40,221 gene-trait pairs).

Two changes are how the work is laid out:

* **`seed-per-pair`**: a random stream per pair, as described above.
* **`pair-isolation`**: a pair on which the original stops (and in R takes the whole call
  with it) has no rows and a line in the messages; the other pairs run.

Four are choices of method, decided by the maintainer, and marked as such:

* **`steiger-r-from-beta`**: `directionality_test` takes each variant's r from its p-value;
  a p-value of 0 gives none, and a stored p-value need not match the effect. mr_fast takes r
  from effect, standard error and sample size, as the package's own `steiger_filtering`
  does. The Steiger figures of every pair change; no direction and no p-value crosses 0.05
  on the public data.
* **`steiger-kept-variants`**: the Steiger test runs on the variants `mr()` uses, not on
  every row of the pair. 1,070 gene-trait pairs without such a variant lose a Steiger row
  that had no MR estimate behind it; 40 go from NaN to a number.
* **`clump-single-variant`**: `ld_clump` keeps a gene's only variant without asking PLINK,
  also when it is not in the panel. mr_fast clumps it as any other: 88 of 6,706 instruments
  go.
* **`clump-tiny-p`**: p-values written below the smallest double (4.9e-324) read as 0, and
  PLINK takes the first of the tied variants in the panel. mr_fast orders them as written,
  and those written as 0 by |beta/se|. It needs the p-values as text from the source file,
  or the effects.

Eleven correct a slip of the original:

* **Steiger** (`steiger-outcome-r`, `steiger-p-zero`, `steiger-alignment`): the outcome's r
  summed over the wrong variants (33 trait pairs); a variant without an r for the outcome
  stopping the test (9 trait pairs and 3 calls of the gene campaign, which then return
  nothing for any pair of the call); values recycled onto other variants.
* **MR-PRESSO** (`presso-corrected-estimate`, `presso-sample-one`): with the outlier test
  on and the distortion test off, the outlier-corrected estimate is NA although outliers
  were found (72 trait pairs, 6 gene pairs).
* **Harmonising** (`harmonise-column-names`, `harmonise-text-alleles`): an input column
  named `remove`, `palindromic` or `ambiguous` keeps every variant; an allele column of only
  T and F is read as logical values. Neither occurs in the public data.
* **Multivariable MR** (`mv-aliased`, `mv-residual-alignment`, `mv-plot-missing-effect`): an
  exposure the regression cannot estimate shifts the other estimates or stops the call;
  72 of 418 bundled calls go from an error to a result.
* **Clumping** (`clump-names`): variant names that read as numbers are lost.

No speed-up of the default mode leaves the original's path of operations: the two modes
cost the same. `--exact` turns all of this off. Long form, with what was looked at and left
as the originals have it: [docs/MR_FAST_NOTES.md](docs/MR_FAST_NOTES.md); counts per change:
[docs/notes/counts.md](docs/notes/counts.md).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Reproduces | Writes (`--out PREFIX`) |
|---|---|---|
| `clump --bfile PANEL --in T` | `ieugwasr::ld_clump()` (one clumping per `id`, the panel read once) or `ld_clump_local()`: PLINK 1.9 `--clump` | `PREFIX.clumped.tsv` |
| `harmonise --exposure E --outcome O` | `harmonise_data()` | `PREFIX.harmonised.tsv` |
| `mr --dat D` | `mr()`; with `--heterogeneity`, `--pleiotropy`, `--singlesnp`, `--leaveoneout`, `--directionality`, `--steiger-filtering` the functions of those names | `PREFIX.mr.tsv` and one table per analysis |
| `presso --dat D` | `MRPRESSO::mr_presso()` per pair, or `run_mr_presso()` | `PREFIX.presso.tsv`, `.presso_global.tsv`, `.presso_outliers.tsv` |
| `mv --exposures E --outcome O` | `mv_multiple()`, `mv_residual()`, `mv_ivw()`, `mv_basic()`, `mv_harmonise_data()` | `PREFIX.mv.tsv` and the parts of the list |
| `ld --bfile PANEL --variants V` | `ieugwasr::ld_matrix_local()`: PLINK 1.9 `--r square` | `PREFIX.ld.tsv` |
| `changes`, `selftest`, `version` | | |

Options carry the names and defaults of the R arguments (`--method-list`, `--nboot 1000`,
`--action 2`, `--NbDistribution 1000`, `--clump-kb 10000`, `--clump-r2 0.001`, ...). Every
command takes `--exact`, `--without LIST`, and `--threads N`, which changes no result.
`mr_fast <command> --help` lists them; [docs/INTERFACE.md](docs/INTERFACE.md) describes
every table, the messages and the exit statuses (0 done; 1 done, the original stopped on
some pairs; 2 bad arguments; 3 the original stopped on the whole call).

Not available: the functions that query the OpenGWAS service, plots and reports, `mr_raps`,
`mr_ivw_radial`, `mv_lasso_feature_selection`, MR-MoE, and the separate MVMR package.

</details>

<details>
<summary><b>How it was validated</b></summary>

An answer key was built before the port: what the pinned originals (R 4.3.3 with its
reference BLAS, in the container of `container/original`) return on fixed inputs, stored
with every bit. Three tiers: 163 bundled synthetic cases that run in the tests and in
`selftest`; ten public GWAS of the GWAS Catalog against each other with the 1000 Genomes
European panel; and the genes of a public eQTL table of the eQTL Catalogue against the same
traits, 40,221 pairs. `--exact` is identical on all of it, as are its shortcuts and threads
against the plain path that follows the originals line by line (`--plain`). The default
mode is held to the exact mode pair by pair, with every difference named and counted.

The originals do things that look odd and are reproduced in the exact mode: R's own number
parser is not always exact, `mr()` shares one random stream between methods and pairs, one
failing pair stops a call. They are collected in [docs/ORIGINALS.md](docs/ORIGINALS.md).
To repeat the validation: [docs/VALIDATION.md](docs/VALIDATION.md).

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

CPU seconds on one thread, on one 4-core cloud machine; the originals timed around the
computation alone, mr_fast as a whole process. All numbers, the method and the scripts:
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/scaling-pairs-dark.svg">
  <img alt="CPU seconds against the number of exposure-outcome pairs for mr() with the default methods, and against the number of ids for clumping, original and mr_fast" src="docs/img/scaling-pairs-light.svg" width="760">
</picture>

| | Original | mr_fast | |
|---|---:|---:|---:|
| `mr()`, default methods, 40,221 gene-trait pairs | 8,685 s | 201 s (55 s of wall time on 4 threads) | 43× |
| Gene expression campaign, all stages | 11,187 s | 247 s | 45× |
| Trait campaign without MR-PRESSO | 2,135 s | 281 s | 7.6× |
| `mr()`, 17 methods, one pair of 835 instruments | 50.6 s | 10.2 s | 5× |
| MR-PRESSO, one pair of 835 instruments | 1,099 s | 1.6 s | 670× |
| MR-PRESSO, one pair of 100 instruments | 95 s | 0.04 s | 2,200× |
| Clumping 4,564 genes | 441 s | 1.6 s | 280× |
| Clumping one trait on a panel of 8.5 million variants | 4.4 s | 1.6 s | 2.8× |

* The gain is worth having from about a hundred pairs of three instruments or more, for
  any MR-PRESSO from ten instruments on, and for clumping from ten ids on. Below that the
  original is as good.
* Memory: 7 to 34 MB for a table of the campaigns, 0.3 GB for 40,221 pairs in one table.
  **Clumping needs more memory than PLINK** (664 MB against 455 MB on the large panel).
* The smallest gains are `harmonise_data` and the sensitivity analyses on a few large pairs
  (3 to 4 times) and `mr()` with every method on pairs of hundreds of instruments (5 to 8
  times).
* Against [Genal](https://github.com/CypRiv/genal), a Python package with its own
  implementation of these methods: mr_fast costs 9 times less CPU time on many small pairs,
  and Genal costs less on single pairs above about 300 instruments and for MR-PRESSO above
  about 100. Genal's results agree with TwoSampleMR's to rounding where no random number
  enters and differ where one does; it is not a reproduction.

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* R spends most of `mr()` on work whose result it throws away: the mode estimators compute
  five estimates per bootstrap replicate and keep the spread of one. mr_fast leaves out an
  estimate only when it is certain that computing it would neither warn nor stop.
* MR-PRESSO calls R's `lm()` once per variant left out, in every one of its simulations.
  mr_fast makes the same sums in the same order without the cost of a model call.
* `ld_clump` starts PLINK once per gene, and each start reads the panel. mr_fast reads it
  once.
* Pairs, simulations and clumpings run on threads. Where the original draws all its random
  numbers from one stream, the draws of each call are counted first, each call starts from
  the generator advanced by the counts, and every end state is checked.
* No BLAS, no fused multiply-add, no reordered sum: the order of floating-point operations
  is part of the result.

</details>

<details>
<summary><b>Limitations</b></summary>

* The two public campaigns were run on Linux x86-64 only; the other platforms are compared on
  the bundled cases.
* Tables are uncompressed tab-separated text; compressed tables are not read.
* Panels are PLINK 1 binary filesets (`.bed`, `.bim`, `.fam`).
* A table of very many pairs is held in memory with its results: 0.3 GB for 40,221 pairs
  (0.9 GB with `--exact`, which keeps the whole table as R does).
* MR-PRESSO in R above 500 instruments was run on one pair only (identical); for the other
  17 such pairs of the validation the fast path is compared with the plain path alone.
* The multivariable functions and the LD matrix are validated on the bundled cases only.
* Out of scope: see "Commands and options".

</details>

## Upstream and licence

| | |
|---|---|
| Originals | [TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR) 0.7.14, by Gibran Hemani, Philip Haycock, Jie Zheng, Tom Gaunt, Ben Elsworth and Tom Palmer; [MRPRESSO](https://github.com/rondolab/MR-PRESSO) 1.0, by Marie Verbanck; [ieugwasr](https://github.com/MRCIEU/ieugwasr) 1.2.1, by Gibran Hemani, Ben Elsworth, Tom Palmer and Rita Rasteiro; [PLINK](https://www.cog-genomics.org/plink/1.9/) v1.90b7.2, by Shaun Purcell and Christopher Chang |
| Licences of the originals | TwoSampleMR and ieugwasr: MIT. MRPRESSO: GPL-3. PLINK 1.9: GPL-3 |
| What was ported | `crates/tsmr` and `crates/mv` follow TwoSampleMR's R code, `crates/presso` follows `mr_presso.R`, `crates/plink` follows ieugwasr's wrappers and calls [plink_fast](https://github.com/fast-genetics/plink_fast) for PLINK's `--clump` and `--r`, which follows them operation for operation |
| Other code followed | R 4.3.3 (GPL-2 or later): its generator, distributions, `lm`, `density`, `optim`, the reference BLAS and LAPACK, through [fast_core](https://github.com/fast-genetics/fast_core); glibc 2.39 (LGPL-2.1 or later): the maths functions; psych (GPL-2 or later): `r.test`. Notices in [THIRD_PARTY.md](THIRD_PARTY.md) |
| Licence of mr_fast | GPL-3.0-only: version 3 and no later version, because MRPRESSO is licensed under version 3 only |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/INTERFACE.md](docs/INTERFACE.md): the tables, the two modes, messages, exit statuses and seeds, exactly
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): every timing, how it was measured, and where the original is as good
- [docs/MR_FAST_NOTES.md](docs/MR_FAST_NOTES.md): what the default mode changes and why; [docs/ORIGINALS.md](docs/ORIGINALS.md): the originals as pinned and what is odd about them
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of camwolford.

## How to cite

TwoSampleMR is the work of Gibran Hemani and colleagues, MR-PRESSO of Marie Verbanck and
colleagues, and PLINK of Shaun Purcell, Christopher Chang and colleagues. Please cite their
papers:

* Hemani G, Zheng J, Elsworth B, et al. (2018). [The MR-Base platform supports systematic
  causal inference across the human phenome](https://doi.org/10.7554/eLife.34408). *eLife*
  7:e34408.
* Verbanck M, Chen C-Y, Neale B, Do R (2018). [Detection of widespread horizontal pleiotropy
  in causal relationships inferred from Mendelian randomization between complex traits and
  diseases](https://doi.org/10.1038/s41588-018-0099-7). *Nature Genetics* 50:693-698. For
  MR-PRESSO.
* Hemani G, Tilling K, Davey Smith G (2017). [Orienting the causal relationship between
  imprecisely measured traits using GWAS summary data](https://doi.org/10.1371/journal.pgen.1007081).
  *PLoS Genetics* 13:e1007081. For the Steiger test (`--directionality`, Steiger filtering).
* Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ (2015). [Second-generation
  PLINK: rising to the challenge of larger and richer datasets](https://doi.org/10.1186/s13742-015-0047-8).
  *GigaScience* 4:7. If mr_fast clumped the instruments, which it does as PLINK 1.9 does.

and the paper of each method you report (MR-Egger, the weighted median, the mode-based
estimate, ...), which TwoSampleMR's documentation lists.

In your methods, also say that you used mr_fast, which version, and whether you ran it with
`--exact` (and the seed, for the methods that draw random numbers). A sentence to copy;
change the version to the one you ran (`mr_fast --version`).

**With `--exact`:**

> Mendelian randomisation analyses were performed with TwoSampleMR ([Hemani et al., 2018](https://doi.org/10.7554/eLife.34408)) and MR-PRESSO ([Verbanck et al., 2018](https://doi.org/10.1038/s41588-018-0099-7)) using mr_fast v0.1.1, a reimplementation of TwoSampleMR 0.7.14 and MR-PRESSO 1.0 that, run with `--exact` as here, reproduces their results exactly.

**Without `--exact` (the default mode):**

> Mendelian randomisation analyses were performed with TwoSampleMR ([Hemani et al., 2018](https://doi.org/10.7554/eLife.34408)) and MR-PRESSO ([Verbanck et al., 2018](https://doi.org/10.1038/s41588-018-0099-7)) using mr_fast v0.1.1, a reimplementation of TwoSampleMR 0.7.14 and MR-PRESSO 1.0 that, in the default mode used here, gives their results apart from 17 documented changes (listed by `mr_fast changes`), among them a random-number stream of its own for each exposure-outcome pair.
