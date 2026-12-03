# Further cases for the tests of this crate (tests/fixtures.rs), made as the bundled answer key
# is made (validation/golden/lib.R): what ieugwasr::ld_clump returns for several ids, and what
# ld_clump_local and ld_matrix_local return on a small panel whose variant names read.table
# takes for numbers or logical values.
#   Rscript make_fixtures.R /usr/bin/plink1.9      (in this directory; needs R with ieugwasr, and PLINK 1.9)
here <- normalizePath(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
GOLDEN_DIR <- normalizePath(file.path(here, "..", "..", "..", "..", "validation", "golden"))
source(file.path(GOLDEN_DIR, "lib.R")); suppressMessages(library(ieugwasr))
plink <- commandArgs(TRUE)[1]
big <- file.path(here, "..", "..", "..", "..", "tests", "golden", "clump_panel", "panel")
bim <- read.table(paste0(big, ".bim"), stringsAsFactors = FALSE)

# ---- a panel of 40 variants with odd names ------------------------------------------------
odd <- file.path(here, "odd_panel"); unlink(odd, recursive = TRUE); dir.create(odd)
tf <- tempfile(); writeLines(bim$V2[21:60], tf)
stopifnot(system2(plink, c("--bfile", big, "--extract", tf, "--keep-allele-order", "--make-bed", "--out", file.path(odd, "panel")), stdout = FALSE) == 0)
unlink(file.path(odd, c("panel.log", "panel.nosex")))
ob <- read.table(file.path(odd, "panel.bim"), stringsAsFactors = FALSE, colClasses = "character")
ob$V2 <- c("007", "12", "3", "-4", "+5", "T", "F", "TRUE", "FALSE", "NA", "1e3", "5.5", "0x1A", "1.50", "Inf", "NaN", "1i", "2+3i",
           "true", "rsA", "1:1000", "0", "00", "1e-2", ".5", "5.", "1E3", "2147483648", "-2147483648", "1L", "TRUE.", "na", "N", "Y", "a_b", "x;y", "9", "10", "11", "13")
write.table(ob, file.path(odd, "panel.bim"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
oddb <- file.path(odd, "panel")

set.seed(77)
case <- function(name, d, calls, raw = FALSE) {
  dir <- file.path(here, name); unlink(dir, recursive = TRUE); dir.create(file.path(dir, "expected"), recursive = TRUE)
  if (!is.data.frame(d)) writeLines(c("variant", d), file.path(dir, "in.tsv"))
  else if (raw) {
    # names that fread would convert: the table is written as it is, and the numbers the
    # original ran on are stored for the test to compare with what it reads
    fwrite(d, file.path(dir, "in.tsv"), sep = "\t", quote = FALSE, na = "NA")
    writeLines(dump_lines("input", d[vapply(d, is.double, TRUE)]), file.path(dir, "expected", "input.in.tsv.txt"))
  } else d <- write_input(d, file.path(dir, "in.tsv"))
  tab <- NULL
  for (nm in names(calls)) {
    cl <- calls[[nm]]
    res <- run_original(nm, cl$run(d))
    res <- sub("End of plink log:.*$", "End of plink log:{log}", res)
    res <- gsub("/tmp/Rtmp[A-Za-z0-9]+/file[0-9a-f]+", "{tmp}", res)
    writeLines(res, file.path(dir, "expected", paste0(nm, ".txt")))
    tab <- rbind(tab, data.frame(call = nm, fn = cl$fn, seed = NA, args = cl$args))
  }
  fwrite(tab, file.path(dir, "calls.tsv"), sep = "\t", quote = FALSE); cat(name, length(calls), "calls\n")
}
p6 <- function(n) r6(10^-runif(n, 0, 12))
lc <- function(kb, r2, p, bfile = big, panel = "big") list(fn = "ld_clump", args = sprintf("clump_kb=%g;clump_r2=%g;clump_p=%g;panel=%s", kb, r2, p, panel),
  run = function(d) ld_clump(d, clump_kb = kb, clump_r2 = r2, clump_p = p, bfile = bfile, plink_bin = plink))
lcl <- function(kb, r2, p, bfile = oddb, panel = "odd") list(fn = "ld_clump_local", args = sprintf("clump_kb=%g;clump_r2=%g;clump_p=%g;panel=%s", kb, r2, p, panel),
  run = function(d) ld_clump_local(d, clump_kb = kb, clump_r2 = r2, clump_p = p, bfile = bfile, plink_bin = plink))
lm <- function(wa, bfile = oddb, panel = "odd") list(fn = "ld_matrix_local", args = sprintf("with_alleles=%s;panel=%s", wa, panel),
  run = function(v) { m <- ld_matrix_local(v, bfile = bfile, plink_bin = plink, with_alleles = wa); list(r = unname(m), names = rownames(m), same = identical(rownames(m), colnames(m))) })

# ---- ld_clump: one PLINK run per id ----------------------------------------------------------
ids <- bim$V2
d <- rbind(data.frame(rsid = ids[1:60], pval = p6(60), id = "e1"),
           data.frame(rsid = "rs_absent", pval = 1e-9, id = "e2"),
           data.frame(rsid = ids[301:340], pval = r6(sample(c(1e-10, 1e-8, 1e-3), 40, TRUE)), id = "e3"),
           data.frame(rsid = c("rs_absent1", "rs_absent2"), pval = c(1e-5, 1e-6), id = "e4"),
           data.frame(rsid = ids[700], pval = 0.5, id = "e5"),
           data.frame(rsid = ids[50:80], pval = r6(runif(31, 0.2, 1)), id = "e6"),
           data.frame(rsid = ids[c(100, 100, 101)], pval = c(1e-4, 1e-6, 1e-6), id = "e7"))
d <- d[sample(nrow(d)), ]
case("ld_clump_several_ids", d, list(a = lc(250, 0.1, 1), b = lc(10000, 0.001, 1), c = lc(250, 0.1, 1e-5), d = lc(250, 0.5, 0.001)))
e <- d; e$pval[e$id == "e1"][3] <- NA; e$id[c(5, 17)] <- NA
case("ld_clump_missing_values", e, list(a = lc(250, 0.1, 1)))
e <- d; e$pval[which(e$id == "e6")[2]] <- 1.5
case("ld_clump_error_in_one_id", e, list(a = lc(250, 0.1, 1)))
e <- d; names(e)[2] <- "p"
case("ld_clump_column_p", e, list(a = lc(250, 0.1, 1)))
e <- d[, c("rsid", "id")]
case("ld_clump_no_pval", e, list(a = lc(250, 0.1, 1), b = lc(250, 0.1, 0.5)))
e <- d[, c("pval", "id")]
case("ld_clump_no_rsid", e, list(a = lc(250, 0.1, 1)))
e <- d; e$id <- match(e$id, unique(e$id))
case("ld_clump_integer_id", e, list(a = lc(250, 0.1, 1)))
case("ld_clump_no_rows", d[0, ], list(a = lc(250, 0.1, 1)))
e <- d; e$extra <- r6(runif(nrow(e))); e$n <- seq_len(nrow(e))
case("ld_clump_more_columns", e, list(a = lc(250, 0.1, 1)))

# ---- names that read.table converts --------------------------------------------------------
all <- data.frame(rsid = ob$V2, pval = p6(40), id = "x", stringsAsFactors = FALSE)
sel <- function(v) all[all$rsid %in% v, ]
case("odd_names_all", all, list(r1 = lcl(10000, 0.99, 1), r2 = lcl(10000, 0.001, 1), r3 = lcl(10000, 0.5, 1)), raw = TRUE)
case("odd_names_integers", sel(c("007", "12", "3", "-4", "+5", "0", "00", "9", "10", "11", "13")), list(r1 = lcl(10000, 0.99, 1), r2 = lcl(10000, 0.2, 1)), raw = TRUE)
case("odd_names_logical", sel(c("T", "F", "TRUE", "FALSE", "NA")), list(r1 = lcl(10000, 0.99, 1), r2 = lcl(10000, 0.2, 1)), raw = TRUE)
case("odd_names_numbers", sel(c("007", "12", "1e3", "5.5", "0x1A", "1.50", "Inf", "NaN", "1e-2", ".5", "5.", "1E3", "2147483648", "-2147483648", "NA")), list(r1 = lcl(10000, 0.99, 1), r2 = lcl(10000, 0.2, 1)), raw = TRUE)
case("odd_names_complex", sel(c("1i", "2+3i", "5.5", "12")), list(r1 = lcl(10000, 0.99, 1)), raw = TRUE)
case("odd_names_one_integer", sel("007"), list(r1 = lcl(10000, 0.99, 1)), raw = TRUE)
case("odd_names_one_missing", sel("NA"), list(r1 = lcl(10000, 0.99, 1)), raw = TRUE)
case("odd_matrix_all", ob$V2, list(with_alleles = lm(TRUE), without = lm(FALSE)))
case("odd_matrix_some", c("NA", "007", "T", "1e3", "rsA", "absent"), list(with_alleles = lm(TRUE), without = lm(FALSE)))
