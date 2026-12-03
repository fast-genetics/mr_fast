# The benchmark (step 8 of the port)

What the originals and `mr_fast` cost on the two public campaigns of
[docs/VALIDATION.md](../../docs/VALIDATION.md), on the hard cases and as the problem grows.
The write-up is [docs/BENCHMARKS.md](../../docs/BENCHMARKS.md); every number in it is in
`results/` and comes from the scripts here.

## To repeat it

The inputs are the tables of the public campaigns (`validation/public`, or unpack the key
archives of `validation/public/key`): `DATA_DIR` holds `panel/EUR.*`, `work/pairs`,
`work/clumped`; `QTL_DIR` holds `panel.*`, `work/pairs`, `work/clumped`. `WORK_DIR` is an
empty directory for what the runs write. R 4.3.3 with TwoSampleMR 0.7.14, MRPRESSO 1.0,
ieugwasr 1.2.1 and data.table; PLINK 1.9; Python 3 with numpy and matplotlib; for the other
tool `pip install genal-python`.

```bash
export DATA_DIR=... QTL_DIR=... WORK_DIR=... PLINK=/usr/bin/plink1.9 BIN=target/release/mr_fast
python3 make_inputs.py $DATA_DIR $QTL_DIR $WORK_DIR         # tables of the scaling runs
python3 make_jobs.py $DATA_DIR $QTL_DIR > $WORK_DIR/jobs.txt
./run_originals.sh $WORK_DIR/jobs.txt 3                      # phase A: the originals, three R processes side by side (hours)
./run_tool.sh                                                # phase B: mr_fast, the originals that run alone, Genal (nothing beside it)
python3 summarise.py $DATA_DIR $QTL_DIR $WORK_DIR results
python3 compare_other.py $WORK_DIR results                   # how far Genal's estimates are from TwoSampleMR's
python3 plot.py results ../../docs/img
```

Both runners skip what is already written, so they can be started again after an
interruption.

## How a figure is measured

* **The originals** (`time_original.R`): one R process per unit of work, one thread. CPU
  time (user plus system, of R and of the PLINK processes it starts) and wall time are taken
  around each call of the original and not around loading the packages or reading the
  tables. The calls are those of the campaign scripts (`validation/public/02_run_originals.R`,
  `03_run_qtl.R`). Peak memory is the high-water mark of the R process after the call (the
  packages included); for clumping it is the largest process of the tree, PLINK included.
* **mr_fast** (`time_tool.py`, `measure.py`): one process per call, from its start to its
  end, so reading the tables and writing the results are counted. CPU time, wall time and
  the largest resident set come from `wait4`, as `/usr/bin/time -v` reports them. A call
  under 20 s is run three times and the run with the smallest wall time is kept.
* **Three R processes side by side** in phase A, each on one thread, on a machine of four
  cores. `results/parallel_check.tsv` holds the same calls made alone and three at a time.
  Everything else ran alone.
* **MR-PRESSO in R** was run on a sample of the trait pairs (`make_jobs.py` says which); a pair
  that was not run takes the mean of the measured pairs of the same exposure (`results/presso_estimate.tsv`).

## The files of `results/`

| File | Holds |
|---|---|
| `original_calls.tsv` | every timed call of the originals: kind, unit, stage, pairs, pairs of three or more instruments, rows, CPU s, wall s, peak memory of the R process so far, whether the call stopped with an error |
| `original_processes.tsv` | every R process as a whole (start-up and reading included) |
| `tool_calls.tsv` | every call of mr_fast: set, stage, unit, mode, threads, wall s, CPU s, peak memory, exit status, runs |
| `startup.tsv` | what R costs to load the packages, and mr_fast to run its self-test |
| `parallel_check.tsv` | the same calls alone and three side by side |
| `presso_estimate.tsv` | the original's MR-PRESSO: the measured pairs and the estimate for every pair |
| `totals.tsv` | one row per stage of each campaign |
| `hard_cases.tsv` | the hard cases, by name |
| `scaling.tsv` | time and memory against the size of the problem |
| `other_tools_calls.tsv`, `other_tools_agreement.tsv` | Genal: time and memory, and the distance of its estimates from TwoSampleMR's |
| `summary.md` | `totals.tsv` and `scaling.tsv` as text |

Only timings and counts are stored here; the results of the runs stay in `WORK_DIR`.
