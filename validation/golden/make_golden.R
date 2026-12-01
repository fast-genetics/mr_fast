# Builds the bundled answer key (tier 1): small synthetic inputs and what the pinned
# originals return on them, for `cargo test` and `selftest` to check the port without R.
#   Rscript make_golden.R ../../tests/golden [mr|sens|harmonise|mv|presso]...
# Run on the platform of docs/ORIGINALS.md (R with its reference BLAS).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "lib.R"))
a <- commandArgs(TRUE); root <- a[1]; parts <- if (length(a) > 1) a[-1] else c("mr", "sens", "harmonise", "mv", "presso")
dir.create(root, showWarnings = FALSE, recursive = TRUE)

# ---- one exposure-outcome pair of n instruments -------------------------------------------
pair <- function(n, seed, kind = "plain", exposure = "e1", outcome = "o1") {
  set.seed(seed)
  bx <- rnorm(n, 0, 0.1); sx <- runif(n, 0.005, 0.02); sy <- runif(n, 0.005, 0.02)
  by <- 0.3 * bx + rnorm(n, 0, sy)
  if (kind == "outliers") { k <- max(1, n %/% 10); by[seq_len(k)] <- by[seq_len(k)] + 0.25 }
  if (kind == "null") by <- rnorm(n, 0, sy)
  if (kind == "weak") bx <- rnorm(n, 0, 0.01)
  if (kind == "positive") { by <- by * sign(bx); bx <- abs(bx) }
  if (kind == "same_ratio") by <- 0.3 * bx              # every ratio equal: the mode's bandwidth is 0
  if (kind == "tiny") { bx <- bx * 1e-140; sx <- sx * 1e-140 }
  if (kind == "huge") { by <- by * 1e120; sy <- sy * 1e120 }
  d <- data.frame(SNP = paste0("rs", seq_len(n)), beta.exposure = r6(bx), se.exposure = r6(sx),
    beta.outcome = r6(by), se.outcome = r6(sy), id.exposure = exposure, id.outcome = outcome,
    exposure = exposure, outcome = outcome, mr_keep = TRUE,
    pval.exposure = r6(2 * pnorm(-abs(bx / sx))), pval.outcome = r6(2 * pnorm(-abs(by / sy))),
    samplesize.exposure = 30000, samplesize.outcome = 50000,
    effect_allele.exposure = "A", other_allele.exposure = "G", effect_allele.outcome = "A",
    other_allele.outcome = "G", eaf.exposure = r6(runif(n, 0.05, 0.95)), eaf.outcome = NA_real_,
    stringsAsFactors = FALSE)
  if (kind == "zero_bx") d$beta.exposure[c(2, n)] <- 0
  if (kind == "zero_by") d$beta.outcome[c(1, n - 1)] <- 0
  if (kind == "na") { d$beta.exposure[2] <- NA; d$se.outcome[3] <- NA; d$beta.outcome[n] <- NA; d$se.exposure[n - 1] <- NA }
  if (kind == "keep_false") d$mr_keep[seq(2, n, by = 3)] <- FALSE
  if (kind == "none_kept") d$mr_keep <- FALSE
  if (kind == "se_zero") d$se.outcome[2] <- 0
  if (kind == "dup_snp") d$SNP[3] <- d$SNP[2]
  if (kind == "ties") { d$beta.exposure[2] <- d$beta.exposure[1]; d$beta.outcome[2] <- d$beta.outcome[1]
                        d$se.exposure[2] <- d$se.exposure[1]; d$se.outcome[2] <- d$se.outcome[1] }
  d
}
meth <- function(m) paste0("method_list=", paste(m, collapse = ","))
run_mr <- function(d, cl) {
  set.seed(cl$seed)
  p <- do.call(par_of, cl$par)
  switch(cl$fn,
    mr = mr(d, parameters = p, method_list = cl$methods),
    mr_heterogeneity = if (is.null(cl$methods)) mr_heterogeneity(d, parameters = p) else mr_heterogeneity(d, parameters = p, method_list = cl$methods),
    mr_pleiotropy_test = mr_pleiotropy_test(d),
    mr_singlesnp = mr_singlesnp(d, parameters = p, single_method = cl$single, all_method = cl$all),
    mr_leaveoneout = mr_leaveoneout(d, parameters = p, method = get(cl$method)),
    directionality_test = directionality_test(d),
    steiger_filtering = steiger_filtering(d))
}
ONLY <- Sys.getenv("GOLDEN_ONLY", "")     # a regular expression: rebuild only the mr, sens and presso cases it matches
do_case <- function(name, d, calls) {
  if (nzchar(ONLY) && !grepl(ONLY, name)) return(invisible())
  dir <- new_case(root, name); d <- write_input(d, file.path(dir, "dat.tsv"))
  for (nm in names(calls)) writeLines(run_original(nm, run_mr(d, calls[[nm]])), file.path(dir, "expected", paste0(nm, ".txt")))
  save_calls(dir, calls); cat(name, length(calls), "calls\n")
}
mrcall <- function(methods, seed = 42, ...) list(fn = "mr", seed = seed, methods = methods, par = list(...),
  args = paste(c(meth(methods), sprintf("%s=%s", names(list(...)), unlist(list(...)))), collapse = ";"))
DEFAULT <- subset(mr_method_list(), use_by_default)$obj
RANDOM <- c("mr_egger_regression_bootstrap", "mr_weighted_median", "mr_penalised_weighted_median",
            "mr_simple_mode", "mr_weighted_mode", "mr_weighted_mode_nome", "mr_simple_mode_nome")

if ("mr" %in% parts) {
  # every method at every size; the default number of bootstrap replicates at four sizes
  for (n in c(1, 2, 3, 4, 5, 7, 10, 25, 50, 200, 1000)) {
    calls <- list(all_nboot100 = mrcall(ALL_METHODS, nboot = 100), default_list = mrcall(DEFAULT, seed = 1, nboot = 100))
    if (n %in% c(3, 10, 50, 200)) calls$all_nboot1000 <- mrcall(ALL_METHODS, seed = 7)
    do_case(sprintf("mr_n%04d_plain", n), pair(n, 1000 + n), calls)
  }
  # the options of the random methods, and the order of the methods (one stream for all)
  d <- pair(12, 2001, "outliers")
  do_case("mr_options", d, c(
    setNames(lapply(c(1, 2, 3, 10, 500), function(b) mrcall(RANDOM, nboot = b)), paste0("nboot", c(1, 2, 3, 10, 500))),
    setNames(lapply(c(0.25, 0.5, 2), function(f) mrcall(RANDOM[4:7], nboot = 100, phi = f)), paste0("phi", c("025", "05", "2"))),
    setNames(lapply(c(1, 10, 100), function(k) mrcall(c("mr_penalised_weighted_median", "mr_weighted_mode"), nboot = 100, penk = k)), paste0("penk", c(1, 10, 100))),
    list(order_reversed = mrcall(rev(ALL_METHODS), nboot = 100), order_random_first = mrcall(c(RANDOM, "mr_ivw"), nboot = 100),
         seed0 = mrcall(RANDOM, seed = 0, nboot = 100), seed_big = mrcall(RANDOM, seed = 2147483647, nboot = 100),
         seed_negative = mrcall(RANDOM, seed = -5, nboot = 100), not_ported_raps = mrcall("mr_raps"),
         unknown_method = mrcall("mr_nonsense")),
    setNames(lapply(ALL_METHODS, function(m) mrcall(m, nboot = 100)), paste0("only_", ALL_METHODS))))
  # unusual and damaged input
  for (k in c("outliers", "null", "weak", "positive", "same_ratio", "tiny", "huge", "zero_bx", "zero_by", "na",
              "keep_false", "none_kept", "se_zero", "dup_snp", "ties"))
    for (n in c(4, 15)) do_case(sprintf("mr_%s_n%02d", k, n), pair(n, 3000 + n, k), list(all = mrcall(ALL_METHODS, nboot = 100)))
  # several pairs in one table: the pairs share the random stream, in order of first appearance
  multi <- rbind(pair(8, 4001, "plain", "e1", "o1"), pair(1, 4002, "plain", "e2", "o1"), pair(20, 4003, "outliers", "e3", "o1"),
                 pair(8, 4004, "null", "e1", "o2"), pair(2, 4005, "plain", "e2", "o2"), pair(5, 4006, "na", "e3", "o2"))
  do_case("mr_multi_pairs", multi, list(all = mrcall(ALL_METHODS, nboot = 100), default_list = mrcall(DEFAULT, nboot = 100)))
  set.seed(4100); do_case("mr_multi_pairs_shuffled", multi[sample(nrow(multi)), ], list(all = mrcall(ALL_METHODS, nboot = 100)))
  do_case("mr_multi_pairs_reversed", multi[rev(seq_len(nrow(multi))), ], list(default_list = mrcall(DEFAULT, nboot = 100)))
}

if ("sens" %in% parts) {
  sens_calls <- function() list(
    het_default = list(fn = "mr_heterogeneity", seed = 1, par = list(), args = ""),
    het_all = list(fn = "mr_heterogeneity", seed = 1, par = list(), methods = c("mr_two_sample_ml", "mr_egger_regression", "mr_ivw", "mr_uwr"),
                   args = meth(c("mr_two_sample_ml", "mr_egger_regression", "mr_ivw", "mr_uwr"))),
    pleiotropy = list(fn = "mr_pleiotropy_test", seed = 1, par = list(), args = ""),
    single_default = list(fn = "mr_singlesnp", seed = 1, par = list(), single = "mr_wald_ratio", all = c("mr_ivw", "mr_egger_regression"), args = ""),
    single_other = list(fn = "mr_singlesnp", seed = 1, par = list(nboot = 50), single = "mr_meta_fixed_simple", all = c("mr_ivw", "mr_weighted_median"),
                       args = "single_method=mr_meta_fixed_simple;all_method=mr_ivw,mr_weighted_median;nboot=50"),
    # mr_meta_fixed and mr_meta_random call the package meta: out of scope, the port stops with a message
    single_not_ported = list(fn = "mr_singlesnp", seed = 1, par = list(), single = "mr_meta_fixed", all = "mr_ivw",
                             args = "single_method=mr_meta_fixed;all_method=mr_ivw"),
    loo_default = list(fn = "mr_leaveoneout", seed = 1, par = list(), method = "mr_ivw", args = ""),
    loo_egger = list(fn = "mr_leaveoneout", seed = 1, par = list(), method = "mr_egger_regression", args = "method=mr_egger_regression"),
    loo_median = list(fn = "mr_leaveoneout", seed = 3, par = list(nboot = 20), method = "mr_weighted_median", args = "method=mr_weighted_median;nboot=20"),
    steiger = list(fn = "directionality_test", seed = 1, par = list(), args = ""),
    steiger_filtering = list(fn = "steiger_filtering", seed = 1, par = list(), args = ""))
  for (n in c(1, 2, 3, 4, 10, 50, 300)) do_case(sprintf("sens_n%03d_plain", n), pair(n, 5000 + n), sens_calls())
  for (k in c("outliers", "null", "na", "keep_false", "none_kept", "zero_bx", "same_ratio", "dup_snp"))
    do_case(sprintf("sens_%s", k), pair(9, 5100, k), sens_calls())
  multi <- rbind(pair(8, 5201, "plain", "e1", "o1"), pair(1, 5202, "plain", "e2", "o1"), pair(20, 5203, "outliers", "e3", "o1"),
                 pair(3, 5204, "null", "e1", "o2"), pair(2, 5205, "plain", "e2", "o2"))
  do_case("sens_multi_pairs", multi, sens_calls())
  # Steiger: correlations given, missing columns, binary-trait style input
  d <- pair(10, 5301); d$r.exposure <- r6(seq(0.02, 0.2, length.out = 10)); d$r.outcome <- r6(seq(0.01, 0.05, length.out = 10))
  do_case("sens_steiger_r_given", d, sens_calls()[c("steiger", "steiger_filtering")])
  d <- pair(10, 5302); d$samplesize.exposure <- NULL
  do_case("sens_steiger_no_samplesize", d, sens_calls()[c("steiger", "steiger_filtering")])
  d <- pair(10, 5303); d$pval.exposure[2] <- 0; d$pval.outcome[3] <- 1; d$pval.exposure[4] <- 1e-300; d$samplesize.outcome[5] <- NA
  do_case("sens_steiger_extreme_p", d, sens_calls()[c("steiger", "steiger_filtering")])
}

if ("harmonise" %in% parts) {
  hcase <- function(name, e, o, actions = 1:3) {
    dir <- new_case(root, name); e <- write_input(e, file.path(dir, "exposure.tsv")); o <- write_input(o, file.path(dir, "outcome.tsv"))
    calls <- list()
    for (a in actions) {
      nm <- paste0("action", paste(a, collapse = "_"))
      writeLines(run_original(nm, harmonise_data(e, o, action = a)), file.path(dir, "expected", paste0(nm, ".txt")))
      # the type of `action` passes into the result (its column `action`), so it is part of the call
      calls[[nm]] <- list(fn = "harmonise_data", args = paste0("action=", paste(a, collapse = ","), ";action_type=", typeof(a)))
    }
    save_calls(dir, calls); cat(name, "\n")
  }
  al <- c("A", "C", "G", "T"); comp <- c(A = "T", T = "A", C = "G", G = "C")
  tables <- function(n, seed, eid = "e1", oid = "o1") {
    set.seed(seed); ea <- sample(al, n, TRUE); oa <- vapply(ea, function(x) sample(setdiff(al, x), 1), "", USE.NAMES = FALSE)
    k <- sample(4, n, TRUE)   # outcome alleles: same, swapped, other strand, other strand and swapped
    e <- data.frame(SNP = paste0("rs", seq_len(n)), beta.exposure = r6(rnorm(n, 0, 0.1)), se.exposure = r6(runif(n, 0.005, 0.02)),
      effect_allele.exposure = ea, other_allele.exposure = oa, eaf.exposure = r6(runif(n, 0.02, 0.98)),
      exposure = eid, id.exposure = eid, stringsAsFactors = FALSE)
    o <- data.frame(SNP = e$SNP, beta.outcome = r6(rnorm(n, 0, 0.1)), se.outcome = r6(runif(n, 0.005, 0.02)),
      effect_allele.outcome = unname(ifelse(k == 1, ea, ifelse(k == 2, oa, ifelse(k == 3, comp[ea], comp[oa])))),
      other_allele.outcome = unname(ifelse(k == 1, oa, ifelse(k == 2, ea, ifelse(k == 3, comp[oa], comp[ea])))),
      eaf.outcome = r6(runif(n, 0.02, 0.98)), outcome = oid, id.outcome = oid, stringsAsFactors = FALSE)
    list(e = e, o = o)
  }
  t <- tables(300, 6001); hcase("harmonise_all_configurations", t$e, t$o)
  t <- tables(300, 6002); t$o$eaf.outcome[1:60] <- NA; t$e$eaf.exposure[41:100] <- NA; hcase("harmonise_missing_eaf", t$e, t$o)
  t <- tables(300, 6003); t$o$other_allele.outcome[1:80] <- NA; hcase("harmonise_missing_other_allele_outcome", t$e, t$o)
  t <- tables(300, 6004); t$e$other_allele.exposure[1:80] <- NA; t$o$other_allele.outcome[61:140] <- NA; hcase("harmonise_missing_other_alleles", t$e, t$o)
  t <- tables(200, 6005); t$e$eaf.exposure <- r6(runif(200, 0.40, 0.60)); t$o$eaf.outcome <- r6(runif(200, 0.40, 0.60)); hcase("harmonise_palindromes_near_half", t$e, t$o)
  t <- tables(120, 6006); i <- 1:40; t$e$effect_allele.exposure[i] <- rep(c("D", "I", "AT", "A"), 10); t$e$other_allele.exposure[i] <- rep(c("I", "D", "A", "ATT"), 10)
  t$o$effect_allele.outcome[i] <- rep(c("I", "D", "A", "ATT", "D", "I", "AT", "A"), 5); t$o$other_allele.outcome[i] <- rep(c("D", "I", "AT", "A", "I", "D", "A", "ATT"), 5)
  hcase("harmonise_indels", t$e, t$o)
  t <- tables(100, 6007); t$o$effect_allele.outcome[1:10] <- c("a", "c", "g", "t", "N", "", "0", "-", "TRUE", "T"); t$e$effect_allele.exposure[11:14] <- c("a", "t", "T", "F")
  hcase("harmonise_odd_alleles", t$e, t$o)
  t <- tables(100, 6008); t$o <- t$o[c(51:100, 1:30), ]; t$o$SNP[1:5] <- paste0("other", 1:5); hcase("harmonise_partial_overlap", t$e, t$o)
  t <- tables(60, 6009); t$o <- rbind(t$o, t$o[1:6, ]); t$e <- rbind(t$e, t$e[10:12, ]); hcase("harmonise_duplicates", t$e, t$o)
  t <- tables(40, 6010); t$o$SNP <- paste0("x", 1:40); hcase("harmonise_no_overlap", t$e, t$o, 2)
  t1 <- tables(50, 6011, "e1", "o1"); t2 <- tables(50, 6012, "e2", "o2"); t3 <- tables(30, 6013, "e3", "o1")
  hcase("harmonise_several_pairs", rbind(t1$e, t2$e, t3$e), rbind(t1$o, t2$o), list(1, 2, 3, c(1, 3), c(3, 2), c(2, 3, 1)))
  t <- tables(30, 6014); t$e$mr_keep.exposure <- rep(c(TRUE, TRUE, FALSE), 10); t$o$mr_keep.outcome <- rep(c(TRUE, FALSE), 15); hcase("harmonise_keep_columns", t$e, t$o)
  t <- tables(30, 6015); t$e$beta.exposure[1:3] <- NA; t$o$se.outcome[4:5] <- NA; t$o$beta.outcome[6] <- 0; hcase("harmonise_na_effects", t$e, t$o)
  t <- tables(20, 6016); t$o$effect_allele.outcome <- NULL; hcase("harmonise_error_missing_column", t$e, t$o, 2)
  t <- tables(20, 6017); hcase("harmonise_error_action", t$e, t$o, list(4, 0, c(1, 2, 3)))
}

if ("mv" %in% parts) {
  mvcase <- function(name, n, k, seed, change = identity) {
    set.seed(seed)
    xb <- matrix(rnorm(n * k, 0, 0.1), n, k); xs <- matrix(runif(n * k, 0.005, 0.02), n, k)
    ys <- runif(n, 0.005, 0.02); yb <- as.vector(xb %*% rep(c(0.3, -0.2, 0), length.out = k)) + rnorm(n, 0, ys)
    ids <- paste0("x", seq_len(k)); snp <- paste0("rs", seq_len(n))
    e <- data.frame(SNP = rep(snp, k), id.exposure = rep(ids, each = n), exposure = rep(paste("trait", ids), each = n),
      beta.exposure = r6(as.vector(xb)), se.exposure = r6(as.vector(xs)), stringsAsFactors = FALSE)
    e$pval.exposure <- r6(2 * pnorm(-abs(e$beta.exposure / e$se.exposure)))
    o <- data.frame(SNP = snp, id.outcome = "o1", outcome = "trait o1", beta.outcome = r6(yb), se.outcome = r6(ys), stringsAsFactors = FALSE)
    o$pval.outcome <- r6(2 * pnorm(-abs(o$beta.outcome / o$se.outcome)))
    io <- change(list(e = e, o = o))
    dir <- new_case(root, name); e <- write_input(io$e, file.path(dir, "exposures.tsv")); o <- write_input(io$o, file.path(dir, "outcome.tsv"))
    wide <- function(col) { m <- sapply(ids, function(i) e[[col]][e$id.exposure == i]); dimnames(m) <- list(snp, ids); m }
    mv <- list(exposure_beta = wide("beta.exposure"), exposure_se = wide("se.exposure"), exposure_pval = wide("pval.exposure"),
      expname = unique(e[, c("id.exposure", "exposure")]), outcome_beta = o$beta.outcome, outcome_se = o$se.outcome,
      outcome_pval = o$pval.outcome, outname = unique(o[, c("id.outcome", "outcome")]))
    calls <- list()
    add <- function(nm, fn, args, expr) { writeLines(run_original(nm, expr), file.path(dir, "expected", paste0(nm, ".txt"))); calls[[nm]] <<- list(fn = fn, args = args) }
    for (ic in c(FALSE, TRUE)) for (is in c(FALSE, TRUE)) for (pt in c(5e-8, 1e-3, 1)) {
      tag <- sprintf("i%d_s%d_p%g", ic, is, pt); ar <- sprintf("intercept=%s;instrument_specific=%s;pval_threshold=%g", ic, is, pt)
      add(paste0("multiple_", tag), "mv_multiple", ar, mv_multiple(mv, intercept = ic, instrument_specific = is, pval_threshold = pt))
      add(paste0("residual_", tag), "mv_residual", ar, mv_residual(mv, intercept = ic, instrument_specific = is, pval_threshold = pt))
    }
    for (pt in c(5e-8, 1)) { add(sprintf("ivw_p%g", pt), "mv_ivw", sprintf("pval_threshold=%g", pt), mv_ivw(mv, pval_threshold = pt))
                             add(sprintf("basic_p%g", pt), "mv_basic", sprintf("pval_threshold=%g", pt), mv_basic(mv, pval_threshold = pt)) }
    save_calls(dir, calls); cat(name, length(calls), "calls\n")
  }
  mvcase("mv_k2_n30", 30, 2, 7001); mvcase("mv_k3_n60", 60, 3, 7002); mvcase("mv_k5_n200", 200, 5, 7003)
  mvcase("mv_k1_n20", 20, 1, 7004); mvcase("mv_k3_n4", 4, 3, 7005); mvcase("mv_k3_n3", 3, 3, 7006); mvcase("mv_k4_n3", 3, 4, 7007)
  mvcase("mv_collinear", 40, 3, 7008, function(io) { io$e$beta.exposure[io$e$id.exposure == "x3"] <- io$e$beta.exposure[io$e$id.exposure == "x1"]; io })
  mvcase("mv_zero_exposure", 40, 3, 7009, function(io) { io$e$beta.exposure[io$e$id.exposure == "x2"] <- 0; io$e$pval.exposure[io$e$id.exposure == "x2"] <- 1; io })
  mvcase("mv_na", 40, 3, 7010, function(io) { io$e$beta.exposure[c(3, 50)] <- NA; io$o$beta.outcome[7] <- NA; io$o$se.outcome[9] <- NA; io })
  mvcase("mv_weak", 40, 3, 7011, function(io) { io$e$pval.exposure <- r6(runif(nrow(io$e), 0.01, 1)); io })
}

if ("presso" %in% parts) {
  pcase <- function(name, d, calls) {
    if (nzchar(ONLY) && !grepl(ONLY, name)) return(invisible())
    dir <- new_case(root, name); d <- write_input(d, file.path(dir, "dat.tsv"))
    for (nm in names(calls)) { cl <- calls[[nm]]
      lines <- run_original(nm, {
        if (!is.null(cl$global_seed)) set.seed(cl$global_seed)
        if (cl$fn == "run_mr_presso") run_mr_presso(d, NbDistribution = cl$nb, SignifThreshold = cl$thr)
        else mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure",
          OUTLIERtest = cl$outlier, DISTORTIONtest = cl$distortion, data = d, NbDistribution = cl$nb, SignifThreshold = cl$thr, seed = cl$seed) })
      writeLines(lines, file.path(dir, "expected", paste0(nm, ".txt")))
      calls[[nm]]$args <- sprintf("NbDistribution=%d;SignifThreshold=%g;OUTLIERtest=%s;DISTORTIONtest=%s;global_seed=%s", cl$nb, cl$thr,
        isTRUE(cl$outlier) || cl$fn == "run_mr_presso", isTRUE(cl$distortion) || cl$fn == "run_mr_presso", if (is.null(cl$global_seed)) "NA" else cl$global_seed)
    }
    save_calls(dir, calls); cat(name, length(calls), "calls\n")
  }
  pc <- function(nb = 1000, thr = 0.05, outlier = TRUE, distortion = TRUE, seed = 11, global_seed = NULL, fn = "mr_presso")
    list(fn = fn, nb = nb, thr = thr, outlier = outlier, distortion = distortion, seed = seed, global_seed = global_seed)
  for (cfg in list(c(4, 0), c(6, 0), c(6, 1), c(12, 0), c(20, 2), c(50, 3), c(80, 4))) {
    d <- pair(cfg[1], 8000 + cfg[1] + cfg[2]); if (cfg[2]) d$beta.outcome[seq_len(cfg[2])] <- r6(d$beta.outcome[seq_len(cfg[2])] + 0.25)
    big <- cfg[1] >= 50; nb <- if (big) 2000 else 1000   # the originals take minutes per call from 50 instruments on
    calls <- list(
      full = pc(nb), no_distortion = pc(nb, distortion = FALSE), global_only = pc(nb, outlier = FALSE, distortion = FALSE),
      distortion_without_outlier = pc(nb, outlier = FALSE), threshold_01 = pc(nb, thr = 0.1), threshold_001 = pc(nb, thr = 0.01),
      seed_null_global_3 = pc(nb, seed = NULL, global_seed = 3), wrapper = pc(nb, fn = "run_mr_presso", seed = NULL, global_seed = 5))
    pcase(sprintf("presso_n%03d_out%d", cfg[1], cfg[2]), d, if (big) calls[c("full", "threshold_01", "wrapper")] else calls)
  }
  d <- pair(20, 8100); d$beta.outcome[1:2] <- r6(d$beta.outcome[1:2] + 0.25)
  pcase("presso_options", d, c(setNames(lapply(c(21, 50, 200, 399, 400, 401, 2000), function(b) pc(b)), paste0("nb", c(21, 50, 200, 399, 400, 401, 2000))),
    list(error_nb_too_small = pc(20), error_nb_below = pc(10), error_threshold = pc(thr = 1.5), threshold_1 = pc(thr = 1), threshold_0 = pc(thr = 0),
         seed0 = pc(seed = 0), seed_big = pc(seed = 2147483647))))
  pcase("presso_error_too_few", pair(3, 8200), list(full = pc(), wrapper = pc(fn = "run_mr_presso", seed = NULL, global_seed = 5)))
  d <- pair(15, 8300, "na"); pcase("presso_na", d, list(full = pc()))
  d <- pair(15, 8301, "keep_false"); d$beta.outcome[1] <- r6(d$beta.outcome[1] + 0.3); pcase("presso_keep_false", d, list(full = pc(), wrapper = pc(fn = "run_mr_presso", seed = NULL, global_seed = 5)))
  d <- pair(10, 8302); d$beta.outcome <- r6(d$beta.outcome + rep(c(0.4, -0.4), 5)); pcase("presso_many_outliers", d, list(full = pc(), threshold_1 = pc(thr = 1)))
  d <- pair(12, 8303, "same_ratio"); pcase("presso_same_ratio", d, list(full = pc()))
  d <- pair(12, 8304, "zero_bx"); pcase("presso_zero_bx", d, list(full = pc()))
  multi <- rbind(pair(8, 8401, "plain", "e1", "o1"), pair(20, 8402, "outliers", "e2", "o1"), pair(6, 8403, "plain", "e1", "o2"))
  multi$beta.outcome[9:10] <- r6(multi$beta.outcome[9:10] + 0.2)
  pcase("presso_multi_pairs_wrapper", multi, list(wrapper = pc(fn = "run_mr_presso", seed = NULL, global_seed = 5), wrapper_nb500 = pc(500, fn = "run_mr_presso", seed = NULL, global_seed = 9)))
}
