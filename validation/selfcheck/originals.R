# Step 3 of the port: do the originals reproduce their own output?
# Runs every in-scope computation on synthetic data with fixed seeds and writes every number
# returned with all its bits (C99 hexadecimal). Run it twice, with another BLAS, with other
# thread counts, and compare the files with cmp.
#   Rscript originals.R OUT.txt
suppressMessages({library(TwoSampleMR); library(MRPRESSO)})
out <- file(commandArgs(TRUE)[1], "w")
hex <- function(x) if (is.double(x)) sprintf("%a", x) else as.character(x)
dump <- function(tag, x) {
  if (is.null(x)) { writeLines(paste(tag, "NULL"), out); return(invisible()) }
  if (is.data.frame(x) || is.list(x)) {
    nm <- names(x); if (is.null(nm)) nm <- seq_along(x)
    for (i in seq_along(x)) dump(paste0(tag, "$", nm[i]), x[[i]])
  } else if (is.function(x) || is.environment(x) || is.language(x)) {
    invisible()
  } else writeLines(paste(tag, paste(hex(as.vector(x)), collapse = " ")), out)
}
quiet <- function(e) suppressWarnings(suppressMessages(e))
make <- function(n, seed, outliers = 0) {
  set.seed(seed)
  bx <- rnorm(n, 0, 0.1); sx <- runif(n, 0.005, 0.02); sy <- runif(n, 0.005, 0.02)
  by <- 0.3 * bx + rnorm(n, 0, sy); if (outliers) by[seq_len(outliers)] <- by[seq_len(outliers)] + 0.25
  data.frame(SNP = paste0("rs", seq_len(n)), beta.exposure = bx, se.exposure = sx,
    beta.outcome = by, se.outcome = sy, id.exposure = "e", id.outcome = "o", exposure = "e",
    outcome = "o", mr_keep = TRUE, pval.exposure = 2 * pnorm(-abs(bx / sx)),
    pval.outcome = 2 * pnorm(-abs(by / sy)), samplesize.exposure = 30000, samplesize.outcome = 50000,
    eaf.exposure = runif(n, 0.05, 0.95), eaf.outcome = NA_real_,
    effect_allele.exposure = "A", other_allele.exposure = "G",
    effect_allele.outcome = "A", other_allele.outcome = "G", stringsAsFactors = FALSE)
}
# mr_raps and mr_ivw_radial call other packages (mr.raps, RadialMR) and are out of scope.
methods <- setdiff(mr_method_list()$obj, c("mr_raps", "mr_ivw_radial"))
for (n in c(1, 2, 3, 5, 10, 50, 200)) {
  d <- make(n, 100 + n); tag <- paste0("n", n)
  set.seed(42); dump(paste0(tag, ".mr"), quiet(mr(d, method_list = methods)))
  set.seed(42); dump(paste0(tag, ".het"), quiet(mr_heterogeneity(d)))
  dump(paste0(tag, ".pleio"), quiet(mr_pleiotropy_test(d)))
  dump(paste0(tag, ".single"), quiet(mr_singlesnp(d)))
  dump(paste0(tag, ".loo"), quiet(mr_leaveoneout(d)))
  dump(paste0(tag, ".steiger"), quiet(directionality_test(d)))
}
# harmonisation: every allele configuration, the three actions
set.seed(7); n <- 400; al <- c("A", "C", "G", "T")
ea <- sample(al, n, TRUE); oa <- vapply(ea, function(a) sample(setdiff(al, a), 1), "")
comp <- c(A = "T", T = "A", C = "G", G = "C"); k <- sample(4, n, TRUE)
e <- data.frame(SNP = paste0("rs", 1:n), beta.exposure = rnorm(n), se.exposure = 0.1,
  effect_allele.exposure = ea, other_allele.exposure = oa, eaf.exposure = runif(n),
  exposure = "e", id.exposure = "e", stringsAsFactors = FALSE)
o <- data.frame(SNP = e$SNP, beta.outcome = rnorm(n), se.outcome = 0.1,
  effect_allele.outcome = ifelse(k == 1, ea, ifelse(k == 2, oa, ifelse(k == 3, comp[ea], comp[oa]))),
  other_allele.outcome = ifelse(k == 1, oa, ifelse(k == 2, ea, ifelse(k == 3, comp[oa], comp[ea]))),
  eaf.outcome = runif(n), outcome = "o", id.outcome = "o", stringsAsFactors = FALSE)
o$eaf.outcome[1:20] <- NA; o$other_allele.outcome[21:30] <- NA
for (a in 1:3) dump(paste0("harmonise.action", a), quiet(harmonise_data(e, o, action = a)))
# multivariable
set.seed(9); n <- 60; k <- 3
xb <- matrix(rnorm(n * k, 0, 0.1), n, k); xs <- matrix(runif(n * k, 0.005, 0.02), n, k)
ys <- runif(n, 0.005, 0.02); yb <- as.vector(xb %*% c(0.3, -0.2, 0)) + rnorm(n, 0, ys)
ids <- paste0("x", 1:k); dimnames(xb) <- dimnames(xs) <- list(paste0("rs", 1:n), ids)
mv <- list(exposure_beta = xb, exposure_se = xs, exposure_pval = 2 * pnorm(-abs(xb / xs)),
  expname = data.frame(id.exposure = ids, exposure = ids, stringsAsFactors = FALSE),
  outcome_beta = yb, outcome_se = ys, outcome_pval = 2 * pnorm(-abs(yb / ys)),
  outname = data.frame(id.outcome = "o", outcome = "o", stringsAsFactors = FALSE))
for (ic in c(FALSE, TRUE)) for (is in c(FALSE, TRUE)) {
  dump(paste0("mv_multiple.", ic, is), quiet(mv_multiple(mv, intercept = ic, instrument_specific = is)))
  dump(paste0("mv_residual.", ic, is), quiet(mv_residual(mv, intercept = ic, instrument_specific = is)))
}
dump("mv_ivw", quiet(mv_ivw(mv))); dump("mv_basic", quiet(mv_basic(mv)))
# MR-PRESSO
for (cfg in list(c(6, 0), c(20, 2), c(50, 3))) {
  d <- make(cfg[1], 200 + cfg[1], cfg[2])
  r <- quiet(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
    data = d, NbDistribution = 1200, SignifThreshold = 0.05, seed = 11))
  dump(paste0("presso.n", cfg[1]), r)
}
close(out)
