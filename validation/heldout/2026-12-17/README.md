# Independent review of mr_fast 0.1.2, 17 December 2026

The frozen file is `manifest.json`. Each command has an upstream result,
and MR and PRESSO have a second upstream result at the documented per-pair
seed. The first three calls feed output from the preceding R operation to the
next, so a bug in one command cannot contaminate the next input. The same
applies to the public-data harmonisation and estimate. See [the comparison
contract](protocol.md). All data are simulated or from the upstream package.

## Replaying a binary

Run in this directory with Python 3, GNU tar and a new output directory.

```sh
sh verify.sh /path/to/mr_fast new-output
```

The script verifies the comparison and archive digests, unpacks the inputs and
checks every file against the [posted manifest](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814535165).
The two reports `run/exact.json` and `run/default.json` retain the first differing
row per column. Empty lists denote matches. The default baseline uses R at
the independently computed seed of the pair before applying corrections.

`first/` holds the [first verdict](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814604555)
and one digest per mode and call covering file names, tables, native files,
logs, stderr, stdout and status. The digest normalises the output directory
and omits only the version line from the CLI log. `initial.py` preserves the
first mechanical pass on these outputs, before mapping the CLI headers
and error row to PRESSO and MV fields. `compare.py` does that mapping.

`audit.py` compares against the original capture, including the full lists
of differences. It checks the numeric-id cases separately against the
additional fread results in `inferred/`, verifies seeds against the raw ids,
checks the harmonisation reorder, and reruns the 33 cases listed in
`first/controls.tsv` with the relevant changes switched off. It also checks
that mutating byte zero of an LD result is detected. See
[the report](../../../docs/VALIDATION.md#held-out-review) for the disposition
of each difference.

## Regenerating the reference in a fresh directory

Copy the scripts and protocol into the directory. Check out
`fast-genetics/skills` at `b4c64d888ca1129728dc2adff40b7d7094f2e6d7`
and `MRCIEU/TwoSampleMR` at `c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6`
in sibling directories. Use Python 3 with NumPy 2.3.5. The public data
are `telomere_length.txt` and `bladdercancer.txt` in the latter's
`inst/extdata`. No OpenGWAS access is used.

```sh
python3 generate.py ../TwoSampleMR ../skills/plugins/fast-genetics/skills/port-tool/references/simulate.py
python3 seed.py
```

Use the Ubuntu 24.04 x86-64 image from the v0.1.2 original Dockerfile.
This run used the same APT layer and replaced the GitHub download in
`remotes` after a certificate failure. Install `r-cran-plotly` from Ubuntu
and use `R CMD INSTALL` on clean archives in this order.

| Repository | Commit |
| --- | --- |
| gqi/MRMix | 56afdb2bc96760842405396f5d3f02e60e305039 |
| rondolab/MR-PRESSO | 3e3c92d7eda6dce0d1d66077373ec0f7ff4f7e87 |
| MRCIEU/ieugwasr | ce5d0c07c40f1f9cdafff40bb6a644a3913c9ad6 |
| WSpiller/RadialMR | c9f3a5277f4a89779de01f881d97d92fd51a6f10 |
| MRCIEU/TwoSampleMR | c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6 |

R 4.3.3, reference BLAS and LAPACK 3.12.0, PLINK 1.90b7.2.
The SHA-256 values for the programs used were

```text
eb3593fece43a6706946118b22a8126cdbdcb7bcaf96a4206873b2c07a1a1717  R (bin/exec)
62cee2a9080acf9a05ecbe78d4fde7460cbc94967f3bbcb636e113dfb6a9e461  Rscript
0105040613b5e2d89f634e415b935a7221a1cfb1a6069c119cc06f1282bd9253  plink1.9
```

In the container, mount the directory read-write, keep `plink-record`
executable and run

```sh
export TZ=UTC LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript original.R expected
# Supplemental fread check, kept outside the frozen set
Rscript recheck.R inferred '^$'
python3 replay.py freeze
```

The second, optional argument to `original.R` is a regex on case names.
The review used separate processes for the longer PRESSO batches. All
random calls reset the seed. Before collecting answers, two independent
runs with the filter below produced identical files. They also match the
corresponding results of the full run.

```text
^(select|align|public|h0|ivw|multi3_0|press3|ld1|truncated)$
```
