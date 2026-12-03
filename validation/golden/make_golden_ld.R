# Bundled answer key for the LD matrix: what PLINK 1.9 `--r square` writes and
# `ieugwasr::ld_matrix_local` returns on the synthetic panel of make_golden_clump.R
# (tests/golden/clump_panel, which must exist).
#   Rscript make_golden_ld.R ../../tests/golden /usr/bin/plink1.9
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "lib.R")); suppressMessages(library(ieugwasr))
a <- commandArgs(TRUE); root <- a[1]; plink <- a[2]
bfile <- file.path(root, "clump_panel", "panel")
ids <- read.table(paste0(bfile, ".bim"), stringsAsFactors = FALSE)$V2

lcase <- function(name, variants) {
  dir <- new_case(root, name)
  writeLines(c("variant", variants), file.path(dir, "in.tsv")); calls <- list()
  # PLINK's own file, with the command ld_matrix_local builds
  fn <- tempfile(); writeLines(variants, fn)
  st <- system2(plink, c("--bfile", bfile, "--extract", fn, "--r", "square", "--keep-allele-order", "--out", fn), stdout = FALSE, stderr = FALSE)
  if (file.exists(paste0(fn, ".ld"))) file.copy(paste0(fn, ".ld"), file.path(dir, "expected", "plink.ld"))
  log <- readLines(paste0(fn, ".log")); keep <- grep("^Warning|^Error|variants? (and|remaining)|--r ", log, value = TRUE)
  writeLines(c(paste("exit_status", st), gsub(fn, "{in}", keep[!grepl("^  --", keep)], fixed = TRUE)), file.path(dir, "expected", "plink_log.txt"))
  unlink(paste0(fn, "*"))
  for (wa in c(TRUE, FALSE)) {
    nm <- paste0("with_alleles_", wa)
    res <- run_original(nm, ld_matrix_local(variants, bfile = bfile, plink_bin = plink, with_alleles = wa))
    # the names of the rows, which are also those of the columns
    if (!any(grepl(" ERROR ", res))) res <- c(res, suppressWarnings(run_original(paste0(nm, "_names"),
      rownames(ld_matrix_local(variants, bfile = bfile, plink_bin = plink, with_alleles = wa)))))
    # paths of temporary files in messages are not part of the key
    res <- gsub("/tmp/Rtmp[A-Za-z0-9]+/file[0-9a-f]+", "{tmp}", res)
    writeLines(res, file.path(dir, "expected", paste0(nm, ".txt")))
    calls[[nm]] <- list(fn = "ld_matrix_local", args = paste0("with_alleles=", wa))
  }
  save_calls(dir, calls); cat(name, length(variants), "variants\n")
}

set.seed(9101)
lcase("ld_block_chr1", ids[1:60])                                   # one stretch: missing calls, the two variants without variation, the identical pair
lcase("ld_across_chromosomes", ids[c(280:320, 590:610, 880:900)])
lcase("ld_scattered", sort(sample(ids, 80)))
lcase("ld_input_order_shuffled", sample(ids[100:160]))             # PLINK answers in the order of the panel
lcase("ld_duplicated_ids", ids[c(200:220, 205, 205, 210)])
lcase("ld_not_in_panel", c(ids[400:420], "rs_absent1", "rs_absent2"))
lcase("ld_none_in_panel", c("rs_absent1", "rs_absent2"))
lcase("ld_one_variant", ids[500])
lcase("ld_two_variants", ids[c(44, 45)])                            # identical genotypes
lcase("ld_no_variation", ids[c(39, 40, 41, 42)])
lcase("ld_many_missing", ids[c(15:19)])
lcase("ld_empty_input", character(0))
