# Comparison contract, recorded before the originals

Linux x86-64, Ubuntu 24.04, reference BLAS/LAPACK, R 4.3.x, C locale, UTC,
one thread for reference maths, data.table and PLINK. Plain TSV, NA and
empty fields missing. Read with read.delim and character ids. Set R seeds
as in calls. Inputs for the chained stages come from the upstream run,
printed with 17 significant digits. No port output enters the oracle.

Compare the ordered data frames (including labels, missingness, empty vs
absent, all statistics, the data and labels of MV plots) across the CLI
serialization. Compare doubles by binary64 after decimal decoding, including
signed zero. Check the reported default seed independently and compare each
pair to R at that seed. Require an explanation for each default delta.
For native PLINK files compare bytes and check the stable log messages.
Ignore temporary paths, host and run metadata, progress and timing, R
informational messages and CLI-only provenance. Count R warnings and
errors with their text, including the documented status mapping and pair
diagnostics, plus correction notices required by the CLI. Normalize only
presentation (line wrapping, diagnostic prefixes and temporary names).
Keep the first differing position per call and preserve the first run.
Test the comparator on a changed byte. Reference cases are replayed before
the release under test sees any data.
