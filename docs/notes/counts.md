# What each correction changes, counted through the commands

Made by

```bash
cargo run --release -p mr_fast_cli --example changes_report -- \
    --traits <work directory of the public campaign of traits> --qtl <work directory of the public QTL campaign> \
    --out docs/notes/counts.md
```

(`crates/cli/examples/changes_report.rs`; without `--traits` and `--qtl` only the bundled key is counted.)

The baseline is the default mode with the two changes of the command line (`seed-per-pair`,
`pair-isolation`) and no correction. Against it: each correction alone on top of the two, and
all together. A unit is a pair of an exposure and an outcome (`mr`, `presso`, `harmonise`), an id
(`clump` with `ld_clump`) or a call (`mv`, and `clump` with `ld_clump_local` on the bundled key).
"Says so": the units with a line `changed` (in `PREFIX.messages.tsv`, or on stderr for a call
that is one unit). "Rows differ": a field of a row of the unit, or the number of its rows, in any table of the
command. "Error gone": the baseline has an error for the unit in a call and the run has none.
"Newly stop": the opposite. The largest relative difference is taken over the numbers that
both runs have in the same place.

Keys counted: bundled; public, QTL; public, traits.
The bundled key: every call of `tests/golden` that the commands run. The public keys: the
tables of `harmonise`, of `mr()` (seed 42; the default methods or all, as the key has them), of the
five sensitivity analyses, of MR-PRESSO with both tests and once more with the outlier test alone
(seed 42; the pairs the original could not afford are left out), and the clumping tables.
The multivariable functions have no public key. No correction reaches `mr()`,
`mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`,
`steiger_filtering()` or `mv_harmonise_data()`: command lines that ask for nothing else are
run with all corrections together, which must change nothing (the program stops otherwise),
and are counted as units in which the single corrections change nothing.

| Change | Command | Key | Units | Says so | Rows differ | Error gone | Newly stop | Largest relative difference (table: column) | Discrete differences (units) |
|---|---|---|---|---|---|---|---|---|---|
| `steiger-outcome-r` | `mr` | bundled | 341 | 2 | 2 | 0 | 0 | 3.931e-1 (directionality: snp_r2.outcome) | none |
| `steiger-outcome-r` | `mr` | public, QTL | 80442 | 0 | 0 | 0 | 0 | none | none |
| `steiger-outcome-r` | `mr` | public, traits | 180 | 33 | 33 | 0 | 0 | 2.078e-1 (directionality: snp_r2.outcome) | none |
| `steiger-p-zero` | `mr` | bundled | 341 | 0 | 0 | 0 | 0 | none | none |
| `steiger-p-zero` | `mr` | public, QTL | 80442 | 3 | 3 | 3 | 0 | none | an error is gone: 3; rows where the baseline has fewer (directionality): 3 |
| `steiger-p-zero` | `mr` | public, traits | 180 | 9 | 9 | 9 | 0 | none | an error is gone: 9; rows where the baseline has fewer (directionality): 9 |
| `steiger-alignment` | `mr` | bundled | 341 | 1 | 1 | 0 | 1 | none | a warning is gone: 1; fewer rows than the baseline (directionality): 1; stops where the baseline does not: 1 |
| `steiger-alignment` | `mr` | public, QTL | 80442 | 0 | 0 | 0 | 0 | none | none |
| `steiger-alignment` | `mr` | public, traits | 180 | 0 | 0 | 0 | 0 | none | none |
| `steiger-r-from-beta` | `mr` | bundled | 341 | 21 | 21 | 0 | 1 | 1.000e0 (directionality: steiger_pval) | a new warning: 1; a warning is gone: 1; another value (directionality: steiger_pval): 1; fewer rows than the baseline (directionality): 1; stops where the baseline does not: 1 |
| `steiger-r-from-beta` | `mr` | public, QTL | 80442 | 40221 | 40221 | 3 | 0 | 1.000e0 (directionality: snp_r2.outcome) | a new warning: 10; a warning is gone: 3; an error is gone: 3; another value (directionality: steiger_pval): 10; rows where the baseline has fewer (directionality): 3 |
| `steiger-r-from-beta` | `mr` | public, traits | 180 | 90 | 90 | 9 | 0 | 1.000e0 (directionality: steiger_pval) | a warning is gone: 43; an error is gone: 9; rows where the baseline has fewer (directionality): 9 |
| `steiger-kept-variants` | `mr` | bundled | 341 | 2 | 2 | 0 | 0 | 1.000e0 (directionality: steiger_pval) | fewer rows than the baseline (directionality): 1 |
| `steiger-kept-variants` | `mr` | public, QTL | 80442 | 1722 | 1722 | 0 | 0 | 1.000e0 (directionality: steiger_pval) | a warning is gone: 40; another value (directionality: steiger_pval): 40; fewer rows than the baseline (directionality): 1070 |
| `steiger-kept-variants` | `mr` | public, traits | 180 | 72 | 72 | 0 | 0 | 1.000e0 (directionality: steiger_pval) | none |
| `harmonise-column-names` | `harmonise` | bundled | 67 | 0 | 0 | 0 | 0 | none | none |
| `harmonise-column-names` | `harmonise` | public, QTL | 40221 | 0 | 0 | 0 | 0 | none | none |
| `harmonise-column-names` | `harmonise` | public, traits | 90 | 0 | 0 | 0 | 0 | none | none |
| `harmonise-text-alleles` | `harmonise` | bundled | 67 | 0 | 0 | 0 | 0 | none | none |
| `harmonise-text-alleles` | `harmonise` | public, QTL | 40221 | 0 | 0 | 0 | 0 | none | none |
| `harmonise-text-alleles` | `harmonise` | public, traits | 90 | 0 | 0 | 0 | 0 | none | none |
| `mv-aliased` | `mv` | bundled | 418 | 40 | 40 | 40 | 0 | none | an error is gone: 40; rows where the baseline has fewer (mv): 40; rows where the baseline has fewer (mv_marginal_outcome): 8; rows where the baseline has fewer (mv_plots): 7 |
| `mv-residual-alignment` | `mv` | bundled | 418 | 14 | 0 | 0 | 0 | none | stops with another message: 14 |
| `mv-plot-missing-effect` | `mv` | bundled | 418 | 18 | 16 | 16 | 0 | none | an error is gone: 16; rows where the baseline has fewer (mv): 16; rows where the baseline has fewer (mv_plots): 3; stops with another message: 2 |
| `presso-sample-one` | `presso` | bundled | 75 | 0 | 0 | 0 | 0 | none | none |
| `presso-sample-one` | `presso` | public, QTL | 11080 | 1 | 0 | 0 | 0 | none | none |
| `presso-sample-one` | `presso` | public, traits | 144 | 0 | 0 | 0 | 0 | none | none |
| `presso-corrected-estimate` | `presso` | bundled | 75 | 2 | 2 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 2; a number where the baseline has NA (presso: P-value): 2; a number where the baseline has NA (presso: Sd): 2; a number where the baseline has NA (presso: T-stat): 2; a warning is gone: 2 |
| `presso-corrected-estimate` | `presso` | public, QTL | 11080 | 6 | 6 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 6; a number where the baseline has NA (presso: P-value): 6; a number where the baseline has NA (presso: Sd): 6; a number where the baseline has NA (presso: T-stat): 6; a warning is gone: 6 |
| `presso-corrected-estimate` | `presso` | public, traits | 144 | 72 | 72 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 72; a number where the baseline has NA (presso: P-value): 72; a number where the baseline has NA (presso: Sd): 72; a number where the baseline has NA (presso: T-stat): 72; a warning is gone: 72 |
| `clump-names` | `clump` | bundled | 90 | 0 | 0 | 0 | 0 | none | none |
| `clump-names` | `clump` | public, QTL | 4564 | 0 | 0 | 0 | 0 | none | none |
| `clump-names` | `clump` | public, traits | 10 | 0 | 0 | 0 | 0 | none | none |
| `clump-single-variant` | `clump` | bundled | 90 | 0 | 0 | 0 | 0 | none | none |
| `clump-single-variant` | `clump` | public, QTL | 4564 | 88 | 88 | 0 | 0 | none | fewer rows than the baseline (clumped): 88 |
| `clump-single-variant` | `clump` | public, traits | 10 | 0 | 0 | 0 | 0 | none | none |
| `clump-tiny-p` | `clump` | bundled | 90 | 0 | 0 | 0 | 0 | none | none |
| `clump-tiny-p` | `clump` | public, QTL | 4564 | 0 | 0 | 0 | 0 | none | none |
| `clump-tiny-p` | `clump` | public, traits | 10 | 0 | 0 | 0 | 0 | none | none |
| all together | `clump` | bundled | 90 | 0 | 0 | 0 | 0 | none | none |
| all together | `clump` | public, QTL | 4564 | 88 | 88 | 0 | 0 | none | fewer rows than the baseline (clumped): 88 |
| all together | `clump` | public, traits | 10 | 0 | 0 | 0 | 0 | none | none |
| all together | `harmonise` | bundled | 67 | 0 | 0 | 0 | 0 | none | none |
| all together | `harmonise` | public, QTL | 40221 | 0 | 0 | 0 | 0 | none | none |
| all together | `harmonise` | public, traits | 90 | 0 | 0 | 0 | 0 | none | none |
| all together | `mr` | bundled | 341 | 21 | 21 | 0 | 0 | 1.000e0 (directionality: steiger_pval) | a new warning: 1; a warning is gone: 1; another value (directionality: steiger_pval): 1; fewer rows than the baseline (directionality): 1 |
| all together | `mr` | public, QTL | 80442 | 40221 | 40221 | 3 | 0 | 1.000e0 (directionality: steiger_pval) | a new warning: 10; a warning is gone: 43; an error is gone: 3; another value (directionality: steiger_pval): 50; fewer rows than the baseline (directionality): 1070; rows where the baseline has fewer (directionality): 3 |
| all together | `mr` | public, traits | 180 | 90 | 90 | 9 | 0 | 1.000e0 (directionality: steiger_pval) | a warning is gone: 43; an error is gone: 9; rows where the baseline has fewer (directionality): 9 |
| all together | `mv` | bundled | 418 | 72 | 72 | 72 | 0 | none | an error is gone: 72; rows where the baseline has fewer (mv): 72; rows where the baseline has fewer (mv_marginal_outcome): 24; rows where the baseline has fewer (mv_plots): 13 |
| all together | `presso` | bundled | 75 | 2 | 2 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 2; a number where the baseline has NA (presso: P-value): 2; a number where the baseline has NA (presso: Sd): 2; a number where the baseline has NA (presso: T-stat): 2; a warning is gone: 2 |
| all together | `presso` | public, QTL | 11080 | 7 | 6 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 6; a number where the baseline has NA (presso: P-value): 6; a number where the baseline has NA (presso: Sd): 6; a number where the baseline has NA (presso: T-stat): 6; a warning is gone: 6 |
| all together | `presso` | public, traits | 144 | 72 | 72 | 0 | 0 | none | a number where the baseline has NA (presso: Causal Estimate): 72; a number where the baseline has NA (presso: P-value): 72; a number where the baseline has NA (presso: Sd): 72; a number where the baseline has NA (presso: T-stat): 72; a warning is gone: 72 |
