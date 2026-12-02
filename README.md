# mr_fast

Mendelian randomisation for analyses with very many exposure-outcome pairs: a planned
drop-in replacement for the computations of
[TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR),
[MR-PRESSO](https://github.com/rondolab/MR-PRESSO) and local clumping, which returns the
numbers the originals return.

**Status: in preparation. Both modes are written: `--exact` gives the originals' numbers bit
for bit, and the default mode adds [named changes](docs/MR_FAST_NOTES.md), each with a
switch. There is no release yet.** The scope and the progress are in
[fast-genetics/skills, issue 8](https://github.com/fast-genetics/skills/issues/8).

What the originals cost today is measured in [validation/cost](validation/cost/README.md).

The methods are those of the original authors; cite them, not this repository.

## Licence

GPL-3.0-only (the text is in `LICENSE`): version 3 of the GNU General Public License, and no
later version. The reason is MR-PRESSO, whose code the port follows and which is licensed
under version 3 only. The sister tools `cojo_fast` and `susie_fast` are GPL-3.0-or-later.
