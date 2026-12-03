# The bundled answer key

Small synthetic inputs, and what the pinned originals return on them
(see [docs/ORIGINALS.md](../../docs/ORIGINALS.md) for the versions and the platform).
The tests of the port compare against these files, without R or PLINK installed.

Made by `validation/golden/make_golden.R` and `make_golden_clump.R` and `make_golden_ld.R`. Nothing here is
edited by hand; to change a case, change the script and run it again.

One directory per case:

| File | What it is |
|---|---|
| `dat.tsv`, `exposure.tsv`, `outcome.tsv`, `exposures.tsv`, `in.tsv` | the input, a tab-separated table with the column names of the R packages |
| `calls.tsv` | the calls made on this input: a name, the R function, the seed set before it, its arguments |
| `expected/<call>.txt` | what the original returned for that call |
| `expected/input.<file>.txt` | the numbers of the input as the original saw them |
| `expected/<call>.clumped`, `<call>.plink_log.txt` | for clumping: PLINK's own output file, byte for byte, and what its log said |
| `expected/plink.ld`, `plink_log.txt` | for the LD matrix: PLINK's own file, byte for byte (six significant digits, which is all the original keeps), and what its log said |
| `clump_panel/` | the reference panel of the clumping and LD matrix cases (120 samples, 900 variants) |

In the `expected` files each line is a name followed by values. Every floating-point number
is written with all its bits in C99 hexadecimal (`0x1.8p+1` is 3), so that a comparison is a
comparison of text. `NA` is R's missing value. A line `<call> ERROR <message>` means the
original stopped with that message, `<call> WARNING <message>` that it warned.

For `mv_harmonise_data` (`mvh_*`) the names of the rows and of the columns of each matrix of
the result follow the matrix as two more elements (`exposure_beta.rownames`,
`exposure_beta.colnames`, ...). Calls of `mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic`
in these cases are run on what `mv_harmonise_data` returns for the `harmonise_strictness` of
the call.

Inputs have six significant digits, and `validation/golden/check_inputs.py` verifies that
reading their text with a correctly rounding parser gives exactly the numbers the original
ran on. (R's own parsers do not always: about one number in 6,000 came out one bit off,
and such values were moved by one unit of their sixth digit when the key was made.)

What the cases cover is listed in [docs/VALIDATION.md](../../docs/VALIDATION.md).
