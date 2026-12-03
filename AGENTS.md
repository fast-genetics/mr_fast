# mr_fast (notes for AI agents and scripts)

`mr_fast` will be one command-line binary that reproduces the Mendelian randomisation
computations of TwoSampleMR, MR-PRESSO and local clumping (PLINK 1.9 `--clump`, as
`ieugwasr::ld_clump_local` runs it), for analyses with very many exposure-outcome pairs.

**State: both modes are written; nothing is released.** `--exact` is identical to the
originals on the whole answer key. The default mode is the exact mode plus named changes
(`mr_fast changes`, [docs/MR_FAST_NOTES.md](docs/MR_FAST_NOTES.md)), each with a switch. The
work follows the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md)
step by step, and its state, the scope and the open decisions are in
[fast-genetics/skills, issue 8](https://github.com/fast-genetics/skills/issues/8). Read both
before doing anything here. The benchmark (step 8) is in
[docs/BENCHMARKS.md](docs/BENCHMARKS.md). Steps 9 to 12 (releases, the README for users) are
not done.

## Using it (from source, for now)

```bash
cargo build --release && target/release/mr_fast selftest
```

The commands, their options, the tables they read and write and the exit statuses are in
[docs/INTERFACE.md](docs/INTERFACE.md); `mr_fast <command> --help` prints the options.

## Improving this repository

* `crates/`: one crate per part (`plink` clumping and the LD matrix, `tsmr` TwoSampleMR, `mv`
  its multivariable functions, `presso` MR-PRESSO, `fixes` the named changes of the default
  mode, `cli` the binary). What of R, of glibc and of PLINK's panel reading the results rest
  on is in the shared library [fast_core](https://github.com/fast-genetics/fast_core), pinned
  by tag in `Cargo.toml` (`fast_base`, `fast_libm`, `fast_rlib`, `fast_rstats`, `fast_plink`).
  A routine that is missing there is added there, with its answer key, not here. No crate
  here calls the platform's maths library (`exp`, `ln`, `powf`, `log10`, `cos` and the like):
  use `fast_libm::Glibc`, so that every platform gives the same bits.
  `cargo test --workspace` runs the bundled answer key (`tests/golden`) through every part
  and through the binary. A result is right when its text, which holds every bit, equals
  the original's: never loosen a comparison.
* A shortcut that keeps the result (step 6) lives beside the code that follows the original,
  never in its place: `--plain` runs the original's path on one thread, and the tests
  require `--plain`, `--threads 1` and `--threads 4` to write the same bytes. A change that
  alters one bit is not a shortcut; it belongs to step 7.
* A change of the default mode (step 7) is one `Fix` of `crates/fixes`, behind
  `fixes.has(...)`, with `Fixes::none()` giving the exact mode bit for bit. It corrects a slip
  of the original whose right outcome follows from the original's own intent; anything that
  is a choice of method is decided by the maintainer first and marked as a decision in
  `docs/MR_FAST_NOTES.md`. It comes with a test that shows the error in the exact mode and
  the right value by an independent route, a line `mr_fast: <name>: ...` where it altered a
  result, a case in `selftest`, and the count in `docs/notes/counts.md` made again.
* `docs/ORIGINALS.md`: the pinned originals and everything odd they do; `docs/VALIDATION.md`:
  the answer key and the public campaigns; `docs/MR_FAST_NOTES.md` and `docs/notes/`: what the
  default mode changes and why; `THIRD_PARTY.md`: the files followed.
* `validation/cost/`: the measurements of step 1 (what the originals cost), with their
  scripts.
* The originals are read and followed under their licences (TwoSampleMR and ieugwasr MIT,
  MRPRESSO and PLINK 1.9 GPL-3). Every file of theirs that is followed is listed in
  `THIRD_PARTY.md`; the full notices are added before the first release.

## What must never be written here

This repository is public, or will be made public with its whole history at once: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Where the work is tracked

* The organisation's board is https://github.com/orgs/fast-genetics/projects/1.
* Every issue of the organisation is filed in one repository,
  [fast-genetics/skills](https://github.com/fast-genetics/skills/issues), whatever tool it is
  about, and is added to the board automatically. Do not file issues in the tool
  repositories or in `.github`.
* Labels: the tool (`cojo_fast`, `susie_fast`, `skills`, `org`), `new-tool`, and what an issue
  waits for (`decision`, `needs-owner`, `needs-cluster`).
* Before starting work, read the open issues; when work is done, tick its boxes or close the
  issue and name the commit. A project board cannot be read through a repository's API, so
  an agent without access to it reads the issue list instead, which holds the same items:
  `gh api "repos/fast-genetics/skills/issues?state=open&per_page=100"`.
* The rules for contributions are in
  [CONTRIBUTING.md](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md), the
  method for making a tool in the
  [`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
