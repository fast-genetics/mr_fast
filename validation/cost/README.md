# What the originals cost (step 1 of the port)

One thread of a 4-core cloud machine (Intel Xeon, 2.1 GHz), Ubuntu 24.04, R 4.3.3 with its
reference BLAS, TwoSampleMR 0.7.14, MRPRESSO 1.0, ieugwasr 1.2.1, PLINK 1.90b7.2.
1 December 2026. Summary statistics are synthetic (made in each script with a fixed seed);
clumping uses the public 1000 Genomes EUR panel that ieugwasr documents
(`http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz`, 503 samples, 8,550,156 variants).

| Script | Measures | Result file |
|---|---|---|
| `time_methods.R` | each method of `mr()`, per call, at 3, 10, 50 and 200 instruments | `time_methods.tsv` (method, instruments, milliseconds) |
| `time_mr.R` | `mr()` with default methods per pair, the sensitivity tests | printed; slow, 3.5 s per pair from 3 instruments on |
| `time_presso.R N NSIM` | `mr_presso()` with N instruments and NSIM simulations | `time_presso.tsv` (instruments, simulations, seconds) |
| `time_clump.R PANEL PLINK` | `ld_clump_local()` per exposure | `time_clump.tsv` (variants, loci, median and maximum seconds, variants kept) |
| `time_harmonise.R` | `harmonise_data()` | `time_harmonise.tsv` |

What they show:

* `mr()` with its default methods takes 2 ms for a pair with one instrument and 3.5 s for a
  pair with three or more. More than 99 % of that is the simple mode and the weighted mode
  (about 1.8 s each per call); IVW and MR-Egger take about 1 ms, the medians 20 to 130 ms.
* MR-PRESSO takes about 1.2 s per instrument per 1,000 simulations.
* `ld_clump_local()` takes 3 s per exposure whatever the number of variants: PLINK starts
  and reads the panel's variant list on every call.
