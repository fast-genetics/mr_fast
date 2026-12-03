# Bundled answer key for clumping: a small synthetic panel, and what PLINK 1.9 `--clump`
# writes and `ieugwasr::ld_clump_local` returns on it.
#   Rscript make_golden_clump.R ../../tests/golden /usr/bin/plink1.9
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "lib.R")); suppressMessages(library(ieugwasr))
a <- commandArgs(TRUE); root <- a[1]; plink <- a[2]

# ---- the panel: 120 samples, 3 chromosomes, 900 variants in blocks of LD, missing calls ----
pdir <- file.path(root, "clump_panel"); unlink(pdir, recursive = TRUE); dir.create(pdir, recursive = TRUE)
set.seed(9001); N <- 120; chrs <- c(1, 2, 22); per <- 300
bim <- NULL; G <- NULL
for (ch in chrs) {
  pos <- cumsum(sample(c(50, 500, 5000, 40000), per, TRUE, c(0.2, 0.4, 0.3, 0.1)) + sample(50, per, TRUE))
  hap <- NULL; H <- matrix(0L, 2 * N, per)
  for (j in seq_len(per)) {
    if (j == 1 || runif(1) < 0.15) hap <- rbinom(2 * N, 1, runif(1, 0.03, 0.5))        # a new block
    else { flip <- runif(2 * N) < sample(c(0, 0.02, 0.1, 0.3), 1); hap <- ifelse(flip, 1L - hap, hap) }
    H[, j] <- hap
  }
  g <- H[seq(1, 2 * N, 2), ] + H[seq(2, 2 * N, 2), ]     # copies of A1 per sample
  G <- cbind(G, g)
  bim <- rbind(bim, data.frame(chr = ch, id = sprintf("rs%d%04d", ch, seq_len(per)), cm = 0, pos = pos,
                               a1 = sample(c("A", "C"), per, TRUE), a2 = sample(c("G", "T"), per, TRUE)))
}
M <- ncol(G)
G[sample(length(G), 600)] <- NA                           # scattered missing calls
G[sample(N, 30), 17] <- NA; G[, 40] <- 0L; G[, 41] <- 2L  # a variant with many missing calls, two without variation
G[, 45] <- G[, 44]                                        # two identical variants
code <- matrix(c(3L, 2L, 0L)[G + 1L], N, M); code[is.na(code)] <- 1L   # bits: 11 no copy of A1, 10 one, 00 two, 01 missing
con <- file(file.path(pdir, "panel.bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
for (j in seq_len(M)) {
  v <- c(code[, j], rep(0L, (4 - N %% 4) %% 4)); m <- matrix(v, nrow = 4)
  writeBin(as.raw(m[1, ] + 4L * m[2, ] + 16L * m[3, ] + 64L * m[4, ]), con)
}
close(con)
write.table(bim, file.path(pdir, "panel.bim"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(paste0("f", 1:N), paste0("i", 1:N), 0, 0, 0, -9), file.path(pdir, "panel.fam"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
bfile <- file.path(pdir, "panel")

# ---- the cases ----------------------------------------------------------------------------
ccase <- function(name, d, grid) {
  dir <- new_case(root, name); d <- write_input(d, file.path(dir, "in.tsv")); calls <- list()
  for (i in seq_len(nrow(grid))) {
    kb <- grid$kb[i]; r2 <- grid$r2[i]; p <- grid$p[i]; nm <- sprintf("kb%g_r%g_p%g", kb, r2, p)
    # PLINK's own file, with the command ld_clump_local builds
    fn <- tempfile(); write.table(data.frame(SNP = d[["rsid"]], P = d[["pval"]]), file = fn, row.names = FALSE, col.names = TRUE, quote = FALSE)
    st <- system2(plink, c("--bfile", bfile, "--clump", fn, "--clump-p1", p, "--clump-r2", r2, "--clump-kb", kb, "--out", fn), stdout = FALSE, stderr = FALSE)
    if (file.exists(paste0(fn, ".clumped"))) file.copy(paste0(fn, ".clumped"), file.path(dir, "expected", paste0(nm, ".clumped")))
    log <- readLines(paste0(fn, ".log")); keep <- grep("^Warning|^Error|clump|--clump", log, value = TRUE)
    keep <- gsub(fn, "{in}", keep, fixed = TRUE)
    writeLines(c(paste("exit_status", st), keep[!grepl("^  --", keep)]), file.path(dir, "expected", paste0(nm, ".plink_log.txt")))
    unlink(paste0(fn, "*"))
    res <- run_original(nm, ld_clump_local(d, clump_kb = kb, clump_r2 = r2, clump_p = p, bfile = bfile, plink_bin = plink)[["rsid"]])
    # the message ends with the tail of PLINK's log (host name, directory, times): not part of the key.
    # What PLINK said is in the .plink_log.txt file of the call.
    res <- sub("End of plink log:.*$", "End of plink log:{log}", res)
    writeLines(res, file.path(dir, "expected", paste0(nm, ".txt")))
    calls[[nm]] <- list(fn = "ld_clump_local", args = sprintf("clump_kb=%g;clump_r2=%g;clump_p=%g", kb, r2, p))
  }
  save_calls(dir, calls); cat(name, nrow(grid), "calls\n")
}
g1 <- function(kb = 10000, r2 = 0.001, p = 1) expand.grid(kb = kb, r2 = r2, p = p)
set.seed(9002); ids <- bim$id
pv <- function(n) r6(10^-runif(n, 0, 30))
all <- data.frame(rsid = ids, pval = pv(M), id = "e1", stringsAsFactors = FALSE)
ccase("clump_all_variants", all, rbind(g1(), g1(r2 = c(0.01, 0.1, 0.5, 0.8, 1)), g1(kb = c(1, 10, 250, 100000)),
                                       g1(p = c(5e-8, 1e-5, 0.01)), g1(kb = 250, r2 = 0.1, p = 1e-5), g1(kb = 1000, r2 = 0.01, p = 5e-8)))
ccase("clump_subset", all[sort(sample(M, 150)), ], rbind(g1(), g1(r2 = 0.1), g1(kb = 250, r2 = 0.5)))
ccase("clump_input_order_shuffled", all[sample(M), ], rbind(g1(), g1(r2 = 0.1)))
d <- all[sort(sample(M, 200)), ]; d$pval <- r6(sample(c(1e-10, 1e-8, 1e-5, 0.001), 200, TRUE))
ccase("clump_tied_pvalues", d, rbind(g1(), g1(r2 = 0.1), g1(kb = 250, r2 = 0.5)))
d <- all[sort(sample(M, 100)), ]; d$rsid[c(5, 50, 99)] <- c("rsNOTINPANEL1", "rsNOTINPANEL2", "1:12345"); ccase("clump_not_in_panel", d, rbind(g1(), g1(r2 = 0.1)))
d <- all[sort(sample(M, 100)), ]; d <- rbind(d, d[c(3, 3, 40), ]); d$pval[101:103] <- r6(c(1e-40, 0.5, 1e-3)); ccase("clump_duplicated_ids", d, rbind(g1(), g1(r2 = 0.1)))
d <- all[sort(sample(M, 100)), ]; e <- d
d$pval[1:6] <- c(0, 1, 1e-300, 4.94066e-324, 0.01, 1e-5); ccase("clump_odd_pvalues", d, rbind(g1(), g1(p = c(0.01, 1e-5)), g1(r2 = 0.1)))
d <- e; d$pval[6] <- 1.5; ccase("clump_error_pvalue_above_1", d, g1())
d <- e; d$pval[7] <- -0.01; ccase("clump_error_pvalue_negative", d, g1())
d <- e; d$pval[c(4, 9)] <- NA; ccase("clump_pvalue_na", d, g1())
ccase("clump_special_variants", all[c(15:19, 38:47), ], rbind(g1(), g1(r2 = c(0.1, 0.99, 1))))
ccase("clump_one_variant", all[123, ], g1()); ccase("clump_two_variants", all[c(123, 124), ], rbind(g1(), g1(r2 = 1)))
d <- all[1:50, ]; d$pval <- r6(runif(50, 0.2, 1)); ccase("clump_none_significant", d, g1(p = c(5e-8, 0.1)))
d <- all[1:20, ]; d$rsid <- paste0("x", 1:20); ccase("clump_none_in_panel", d, g1())
ccase("clump_empty_input", all[0, ], g1())
