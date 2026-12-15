# What mr_fast does differently from the originals, and why

`mr_fast --exact` is the originals: TwoSampleMR 0.7.14, MR-PRESSO 1.0, ieugwasr 1.2.1 and
PLINK 1.9, bit for bit, errors included. Without `--exact` the tool runs its default mode,
which is the exact mode plus the changes named here. Each change has a name and a switch:
`--without NAME[,NAME...]` turns changes off, `mr_fast changes` lists them.

A run says what a change did. Where a change altered what the exact mode would have given
for a pair, a line with the name of the change is written to `PREFIX.messages.tsv` (kind
`changed`), or to stderr for a call that has no pairs. The tests hold the default mode to
this: every pair of the bundled and public answer keys must equal the exact mode on that
pair alone, with the pair's seed, except where such a line names a change. A difference
without a line fails, and so does a line without a difference.

How often each change acts, counted through the commands on the whole answer key, is in
[notes/counts.md](notes/counts.md), with the command that makes it.

## The changes

| Change | Command | What the original does | What the default mode does | Long form |
|---|---|---|---|---|
| `seed-per-pair` | `mr`, `presso` | One random stream runs through all pairs, so a pair's bootstrap results depend on the pairs before it | Each pair has its own stream from `--seed` and the pair's ids; the output states the seed, so one pair can be repeated in R | [cli](notes/cli.md) |
| `pair-isolation` | all | One pair, id or exposure on which a function stops takes the whole call with it | That unit has no rows and a line in the messages; the others run | [cli](notes/cli.md) |
| `steiger-r-from-beta` | `mr` | `directionality_test` takes each variant's r from its p-value; a p-value of 0 gives none, and the stored p-value need not match the effect | r comes from effect, standard error and sample size, as in the package's `steiger_filtering`; from the p-value only where those are unusable. **A choice of method: the Steiger figures differ from the original's for every pair** | [tsmr](notes/tsmr.md) |
| `steiger-kept-variants` | `mr` | `directionality_test` takes every row of a pair, also the variants that harmonisation marked as not to be used, which `mr()` leaves out | It runs on the rows `mr()` uses; a pair without such a row has no row, as in `mr()`. **A decision** | [tsmr](notes/tsmr.md) |
| `steiger-outcome-r` | `mr` | The outcome's r is summed over all variants, because the mask was built from a variable already replaced by one number | Both sums run over the same variants | [tsmr](notes/tsmr.md) |
| `steiger-p-zero` | `mr` | A variant without an r for the outcome stops the test | It is left out, as one without an r for the exposure is | [tsmr](notes/tsmr.md) |
| `steiger-alignment` | `mr` | Values computed for some variants are recycled onto others | They stay with their variants | [tsmr](notes/tsmr.md) |
| `harmonise-column-names` | `harmonise` | An input column named `remove`, `palindromic` or `ambiguous` keeps every variant | The function reads its own column | [tsmr](notes/tsmr.md) |
| `harmonise-text-alleles` | `harmonise` | An allele column that reads as TRUE/FALSE is harmonised as those words | Alleles are text | [tsmr](notes/tsmr.md) |
| `mv-aliased` | `mv` | An exposure the regression cannot estimate makes the functions report another exposure's estimate, or stop | That exposure is NA; every other keeps its own estimate | [mv](notes/mv.md) |
| `mv-residual-alignment` | `mv` | Residuals are recycled onto the wrong variants when a row has a missing value | They stay with their variants | [mv](notes/mv.md) |
| `mv-plot-missing-effect` | `mv` | A missing effect stops the functions where they prepare a plot nobody asked for | It does not | [mv](notes/mv.md) |
| `presso-corrected-estimate` | `presso` | With the outlier test on and the distortion test off, the outlier-corrected estimate is NA and a warning says no outlier was found | The estimate is given: the regression the original itself fits when the distortion test is on | [low](notes/low.md) |
| `presso-sample-one` | `presso` | With one variant left that is not an outlier, `sample()` draws among all rows up to it | That variant is drawn. No result changes; only the place in the random stream | [low](notes/low.md) |
| `clump-names` | `clump` | Index variants whose names read as numbers or logical values are lost, and a clumped-away variant can be returned in their place | Names are text | [low](notes/low.md) |
| `clump-single-variant` | `clump` | An id with a single row keeps it without asking PLINK, also when the variant is not in the panel | The row is clumped as any other. **A decision, not a slip of the original** | [low](notes/low.md) |
| `clump-tiny-p` | `clump` | P-values written below the smallest double read as 0; PLINK ties them and takes the first in the panel | They are ordered as written, and those written as 0 by effect over standard error. **A decision; needs the p-values as the source file has them, or the effects** | [low](notes/low.md) |

Four of these are choices and not corrections of a slip, and are marked so: they were
decided by the maintainer on measurements that the long forms give.

## What is reported to the originals' maintainers

The long form of every change has a line **Upstream:** that says whether its error is reported
as an issue in the original's repository, by the organisation's rule (`port-tool`, step 7,
"Reporting an error to the original"): an error is reported when it gives a wrong number or
selection without a stop or a telling warning on input reachable through documented options,
or when a documented feature cannot run at all, and when its trigger is realistic: met on
public data, or made by the original's own readers and documented workflow. The four choices
of method are not reported.

Checked on 14 December 2026, against the default branches (TwoSampleMR `dc7c503`, version
0.7.15; MR-PRESSO `3e3c92d`, unchanged since July 2023; ieugwasr `ce5d0c0`, version 1.2.1):
each error below is still in the source, and no issue or pull request of the three
repositories describes it. The two that are reported were filed on 15 December 2026, from a
maintainer's account, as the original's guidance asks (TwoSampleMR's issue template for bugs;
MR-PRESSO has none).

| Original | Error | Upstream |
|---|---|---|
| TwoSampleMR | `steiger-outcome-r` | reported: MRCIEU/TwoSampleMR#710 (15 December 2026) |
| MR-PRESSO | `presso-corrected-estimate` | reported: rondolab/MR-PRESSO#35 (15 December 2026), with a second case found then (an object named `mod_noOutliers` in the session) |
| TwoSampleMR | `steiger-alignment` | not reported: needs input the original's own route does not produce (r given for some variants only) |
| TwoSampleMR | `harmonise-column-names` | not reported: needs input the original's own route does not produce (a column `remove`, `palindromic` or `ambiguous`) |
| TwoSampleMR | `mv-aliased` | not reported: needs input the original's own route does not produce (exactly collinear exposure effects) |
| TwoSampleMR | `mv-residual-alignment` | not reported: needs input the original's own route does not produce (a missing effect) |
| ieugwasr | `clump-names` | not reported: needs input the original's own route does not produce (every index variant named like a number) |

## Looked at and left as the originals have it

Both modes do the same here. The reasons are in the long forms.

* **The distortion test of MR-PRESSO** builds its null from the outliers and n - 2k other
  variants. That is the design of the paper as far as it could be read, not an error.
  ([low](notes/low.md))
* **`mv_harmonise_data`** harmonises the outcome with the first exposure only. Right for
  the documented input, where every exposure is already on the first one's alleles.
  ([mv](notes/mv.md))
* **`binom.test`** has no cap on its p-value; no input was found on which it exceeds 1.
  ([tsmr](notes/tsmr.md))
* **Binary traits in the Steiger test**: both modes treat the trait as quantitative unless r
  is given, as `directionality_test` says it does. ([tsmr](notes/tsmr.md))
* The p-value of the multivariable functions from the normal distribution, the Egger
  bootstrap p-value that can be 0, the 1,000 simulations of MR-PRESSO against its own
  warning, the second swap of `harmonise_22`: intended, or without consequence.

## Open

* Candidates found and not changed, none on input of the usual kind: `steiger_filtering`
  writing p-values below 1e-300 back as 1e-300; `mr_heterogeneity` stopping for the IVW
  methods when fewer than two rows are complete; `nsnp` and degrees of freedom counting
  rows the regression dropped; `run_mr_presso` pooling two ids that share a name; `mv_ivw`
  and `mv_basic` stopping with a single variant.
* Summed r squared above 1 gives a Steiger p-value of NaN in both modes (variants in LD in
  one pair, or a small sample). With `steiger-r-from-beta` this arises in 10 pairs of the
  public gene expression campaign where the p-value route stays just below 1.
