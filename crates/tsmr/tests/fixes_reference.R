# SPDX-License-Identifier: GPL-3.0-only
# Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
# The reference values of crates/tsmr/tests/fixes.rs (test edited_source) and the examples of
# docs/notes/tsmr.md: TwoSampleMR 0.7.14 on small synthetic tables, as it is and with mr_steiger
# edited as the changes steiger-outcome-r, steiger-p-zero and steiger-alignment edit it.
# Run: Rscript crates/tsmr/tests/fixes_reference.R
suppressMessages(library(TwoSampleMR))
h <- function(x) paste(ifelse(is.na(x), "NA", sprintf("%a", x)), collapse = " ")
tab <- function(p_exp, p_out, n_exp, n_out, r = NULL) {
  n <- length(p_exp)
  d <- data.frame(SNP = paste0("rs", 1:n), id.exposure = "e1", exposure = "e1", id.outcome = "o1", outcome = "o1",
    pval.exposure = p_exp, pval.outcome = p_out, samplesize.exposure = n_exp, samplesize.outcome = n_out, stringsAsFactors = FALSE)
  if (!is.null(r)) { d$r.exposure <- r[[1]]; d$r.outcome <- r[[2]] }
  d
}
# the source with the changes: the mask of the variants, and the values to their own variants
src <- deparse(TwoSampleMR:::mr_steiger)
edit <- function(src, from, to) { i <- grep(from, src, fixed = TRUE); stopifnot(length(i) >= 1); gsub(from, to, src, fixed = TRUE) }
fixed <- src
fixed <- edit(fixed, "r_exp[ir_exp] <- get_r_from_pn", "r_exp[ir_exp & !ip_exp] <- get_r_from_pn")
fixed <- edit(fixed, "r_out[ir_out] <- get_r_from_pn", "r_out[ir_out & !ip_out] <- get_r_from_pn")
i <- grep("r_exp <- sqrt(sum((r_exp[!is.na(r_exp) | is.na(r_out)])^2))", fixed, fixed = TRUE); stopifnot(length(i) == 1)
fixed[i] <- "keep <- !is.na(r_exp) & !is.na(r_out); r_exp <- sqrt(sum((r_exp[keep])^2))"
i <- grep("r_out <- sqrt(sum((r_out[!is.na(r_exp) | is.na(r_out)])^2))", fixed, fixed = TRUE); stopifnot(length(i) == 1)
fixed[i] <- "r_out <- sqrt(sum((r_out[keep])^2))"
f2 <- eval(parse(text = fixed), envir = asNamespace("TwoSampleMR"))
run <- function(tag, d, changed = FALSE) {
  ns <- asNamespace("TwoSampleMR")
  if (changed) { old <- get("mr_steiger", ns); unlockBinding("mr_steiger", ns); assign("mr_steiger", f2, ns) }
  w <- character()
  res <- tryCatch(withCallingHandlers(suppressMessages(directionality_test(d)), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }), error = function(e) conditionMessage(e))
  if (changed) assign("mr_steiger", old, ns)
  for (m in w) cat(tag, "WARNING", m, "\n")
  if (is.character(res)) cat(tag, "ERROR", res, "\n") else cat(tag, h(res$snp_r2.exposure), h(res$snp_r2.outcome), res$correct_causal_direction, h(res$steiger_pval), sprintf("| %.6g %.6g %.4g", res$snp_r2.exposure, res$snp_r2.outcome, res$steiger_pval), "\n")
}
P_EXP <- c(1e-12, 3e-9, 2e-10, 5e-8); P_OUT <- c(0.03, 1e-4, 0.2, 0.01); N_EXP <- rep(30000, 4); N_OUT <- rep(50000, 4)
pe <- P_EXP; pe[2] <- 0
run("outcome_r exact", tab(pe, P_OUT, N_EXP, N_OUT)); run("outcome_r changed", tab(pe, P_OUT, N_EXP, N_OUT), TRUE); run("outcome_r without", tab(pe[-2], P_OUT[-2], N_EXP[-2], N_OUT[-2]))
po <- P_OUT; po[3] <- 0
run("p_zero exact", tab(P_EXP, po, N_EXP, N_OUT)); run("p_zero changed", tab(P_EXP, po, N_EXP, N_OUT), TRUE); run("p_zero without", tab(P_EXP[-3], po[-3], N_EXP[-3], N_OUT[-3]))
pe <- P_EXP; pe[1] <- 0
run("both changed", tab(pe, po, N_EXP, N_OUT), TRUE)
run("one variant exposure p 0, exact", tab(0, 0.01, 30000, 50000)); run("one variant outcome p 0, exact", tab(1e-9, 0, 30000, 50000)); run("one variant outcome p 0, changed", tab(1e-9, 0, 30000, 50000), TRUE)
r <- list(c(0.05, NA, NA, 0.03), c(0.01, 0.02, 0.005, 0.012)); pe <- P_EXP; pe[3] <- NA
run("alignment exact", tab(pe, P_OUT, N_EXP, N_OUT, r)); run("alignment changed", tab(pe, P_OUT, N_EXP, N_OUT, r), TRUE)
run("alignment without", tab(pe[-3], P_OUT[-3], N_EXP[-3], N_OUT[-3], list(r[[1]][-3], r[[2]][-3])))
no <- N_OUT; no[2] <- NA
run("alignment n exact", tab(P_EXP, P_OUT, N_EXP, no)); run("alignment n changed", tab(P_EXP, P_OUT, N_EXP, no), TRUE)
cat("r of variant 2:", h(get_r_from_pn(3e-9, 30000)), sprintf("%.6g", get_r_from_pn(3e-9, 30000)), "\n")

# harmonise_data
e <- data.frame(SNP = paste0("rs", 1:4), beta.exposure = c(0.1, 0.2, -0.1, 0.3), se.exposure = 0.01, effect_allele.exposure = c("A", "A", "A", "C"), other_allele.exposure = c("G", "G", "T", "G"),
  eaf.exposure = c(0.3, 0.2, 0.48, 0.1), exposure = "e1", id.exposure = "e1", stringsAsFactors = FALSE)
o <- data.frame(SNP = paste0("rs", 1:4), beta.outcome = c(0.01, 0.02, 0.03, 0.04), se.outcome = 0.005, effect_allele.outcome = c("A", "A", "A", "C"), other_allele.outcome = c("G", "C", "T", "G"),
  eaf.outcome = c(0.31, 0.2, 0.52, 0.12), outcome = "o1", id.outcome = "o1", stringsAsFactors = FALSE)
hk <- function(tag, e, o, action) { res <- tryCatch(suppressMessages(harmonise_data(e, o, action)), error = function(e) conditionMessage(e)); if (is.character(res)) cat(tag, "action", action, "ERROR", res, "\n") else cat(tag, "action", action, "mr_keep", res$mr_keep, "| names", paste(grep("remove|palin|ambig", names(res), value = TRUE), collapse = ","), "\n") }
for (a in 1:3) { hk("plain", e, o, a); e2 <- e; e2$remove <- "x"; hk("remove", e2, o, a); e2 <- e; e2$palindromic <- "x"; hk("palindromic", e2, o, a); o2 <- o; o2$ambiguous <- FALSE; hk("ambiguous", e, o2, a)
  e2 <- e; e2$remove <- "x"; o2 <- o; o2$remove <- "y"; hk("remove in both", e2, o2, a) }
e <- data.frame(SNP = paste0("rs", 1:3), beta.exposure = c(0.1, 0.2, -0.1), se.exposure = 0.01, effect_allele.exposure = c(TRUE, TRUE, TRUE), other_allele.exposure = c("C", "G", "C"),
  eaf.exposure = c(0.3, 0.2, 0.4), exposure = "e1", id.exposure = "e1", stringsAsFactors = FALSE)
o <- data.frame(SNP = paste0("rs", 1:3), beta.outcome = c(0.01, 0.02, 0.03), se.outcome = 0.005, effect_allele.outcome = c("T", "G", "A"), other_allele.outcome = c("C", "T", "G"),
  eaf.outcome = c(0.31, 0.8, 0.4), outcome = "o1", id.outcome = "o1", stringsAsFactors = FALSE)
show <- function(tag, e, o) { res <- suppressMessages(harmonise_data(e, o, 2)); cat(tag, "| A1", res$effect_allele.exposure, "| B1", res$effect_allele.outcome, "| B2", res$other_allele.outcome, "| beta.outcome", res$beta.outcome, "| mr_keep", res$mr_keep, "\n") }
show("logical", e, o); e$effect_allele.exposure <- "T"; show("text", e, o)
e$effect_allele.exposure <- c(FALSE, FALSE, FALSE); show("logical F", e, o)

# steiger-r-from-beta (test r_from_beta_against_the_original): directionality_test of the
# original on tables whose r.exposure and r.outcome are given, computed by the original's
# get_r_from_bsen from beta, se and sample size.
B_EXP <- c(0.07, 0.2, 0.06, 0.05); SE_EXP <- c(0.01, 0.004, 0.01, 0.01); B_OUT <- c(0.011, 0.02, 0.006, 0.013); SE_OUT <- rep(0.005, 4)
bsen <- TwoSampleMR:::get_r_from_bsen
rb <- function(b_exp = B_EXP, b_out = B_OUT) list(bsen(b_exp, SE_EXP, N_EXP), bsen(b_out, SE_OUT, N_OUT))
cat("r from beta, exposure:", h(rb()[[1]]), "outcome:", h(rb()[[2]]), "\n")
run("r_from_beta all", tab(P_EXP, P_OUT, N_EXP, N_OUT, rb()))
be <- B_EXP; be[3] <- NA
run("r_from_beta, rs3 without beta at the exposure", tab(P_EXP, P_OUT, N_EXP, N_OUT, rb(b_exp = be)))
bo <- B_OUT; bo[1] <- NA; po <- P_OUT; po[1] <- 0
run("r_from_beta, rs1 without beta and with p 0 at the outcome", tab(P_EXP, po, N_EXP, N_OUT, rb(b_out = bo)))
run("r_from_beta, the same, source edited", tab(P_EXP, po, N_EXP, N_OUT, rb(b_out = bo)), TRUE)

# steiger-kept-variants (test steiger_kept_variants): the original on the rows with mr_keep.
d <- tab(P_EXP, P_OUT, N_EXP, N_OUT); d$mr_keep <- c(TRUE, FALSE, TRUE, TRUE)
run("kept_variants, all rows", d)
run("kept_variants, dat[dat$mr_keep, ]", d[d$mr_keep, ])
