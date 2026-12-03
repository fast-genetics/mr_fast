# Differential test of the multivariable functions: random lists `mvdat`, and what TwoSampleMR
# returns on them for mv_multiple, mv_residual, mv_ivw and mv_basic, every number with all its
# bits. The test crates/mv/tests/differential.rs reads the file and compares.
#
#   Rscript make_differential.R <output file> <number of inputs> <seed> [largest number of variants]
#
# The bundled fixture is `Rscript make_differential.R differential.txt 12 20261202 8`. The full
# run (2,000 inputs or more, up to 300 variants) is made the same way into a file outside the
# repository and given to the test in the environment variable MR_FAST_MV_DIFFERENTIAL.
suppressMessages(library(TwoSampleMR))
a <- commandArgs(TRUE)
out <- a[1]; ncase <- as.integer(a[2]); set.seed(as.integer(a[3])); maxn <- if (length(a) > 3) as.integer(a[4]) else 300L

# dump_lines and run_original of validation/golden/lib.R
hex <- function(x) if (is.double(x)) sprintf("%a", x) else as.character(x)
dump_lines <- function(tag, x) {
  if (is.null(x)) return(paste(tag, "NULL"))
  if (is.function(x) || is.environment(x) || is.language(x)) return(character(0))
  if (is.data.frame(x) || is.list(x)) {
    if (length(x) == 0) return(paste(tag, "EMPTY"))
    nm <- names(x); if (is.null(nm)) nm <- seq_along(x)
    if (is.data.frame(x) && !is.null(rn <- attr(x, "row.names")) && is.character(rn))
      return(c(paste0(tag, "$.rownames ", paste(rn, collapse = " ")),
               unlist(lapply(seq_along(x), function(i) dump_lines(paste0(tag, "$", nm[i]), x[[i]])))))
    return(unlist(lapply(seq_along(x), function(i) dump_lines(paste0(tag, "$", nm[i]), x[[i]]))))
  }
  if (is.factor(x)) x <- as.character(x)
  d <- dim(x); v <- as.vector(x)
  paste0(tag, if (!is.null(d)) paste0(" [", paste(d, collapse = "x"), "]"), " ",
         paste(ifelse(is.na(v) & !is.nan(v), "NA", hex(v)), collapse = " "))
}
run_original <- function(tag, expr) {
  warns <- character(0)
  val <- withCallingHandlers(
    tryCatch(suppressMessages(expr), error = function(e) structure(conditionMessage(e), class = "golden_error")),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  one <- function(s) gsub("\n", "\\\\n", s)
  c(if (length(warns)) paste0(tag, " WARNING ", one(warns)),
    if (inherits(val, "golden_error")) paste0(tag, " ERROR ", one(unclass(val))) else dump_lines(tag, val))
}

chance <- function(p) runif(1) < p
one_of <- function(x) x[[sample.int(length(x), 1)]]
# a typed column of the fixture: its type, then its values. A missing text is written <NA>,
# since "NA" can be a name.
column <- function(tag, v) {
  type <- if (is.character(v)) "chr" else if (is.integer(v)) "int" else if (is.logical(v)) "lgl" else "dbl"
  paste(c(tag, type, if (is.double(v)) ifelse(is.na(v) & !is.nan(v), "NA", sprintf("%a", v))
                     else ifelse(is.na(v), if (is.character(v)) "<NA>" else "NA", as.character(v))), collapse = "\t")
}
numbers <- function(tag, v) paste(tag, paste(ifelse(is.na(v) & !is.nan(v), "NA", sprintf("%a", v)), collapse = " "))

random_mvdat <- function() {
  k <- if (chance(0.04)) 1L else sample(2:6, 1)
  n <- if (chance(0.05)) sample(1:2, 1) else if (chance(0.6)) sample(3:30, 1) else if (chance(0.75)) sample(31:100, 1) else sample(101:300, 1)
  n <- min(n, maxn)
  xb <- matrix(rnorm(n * k, 0, 0.1), n, k); xs <- matrix(runif(n * k, 0.005, 0.02), n, k)
  if (chance(0.15)) xb <- round(xb, sample(1:2, 1))                 # coarse values: ties, exact zeros
  if (k > 1 && chance(0.3)) {                                       # strongly correlated or collinear exposures
    j <- sample.int(k, 1); l <- one_of(setdiff(seq_len(k), j))
    xb[, j] <- switch(sample.int(6, 1), xb[, l], 2 * xb[, l], -xb[, l] / 3,
      xb[, l] + rnorm(n, 0, 10^-sample(3:14, 1)), xb[, l] * (1 + rnorm(n, 0, 10^-sample(3:14, 1))),
      if (k > 2) rowSums(xb[, setdiff(seq_len(k), j), drop = FALSE]) else xb[, l] + 0.01)
  }
  if (chance(0.06)) xb[, sample.int(k, 1)] <- one_of(c(0, 0, 0.05, -0.02))   # an exposure without effect, or constant
  ys <- runif(n, 0.005, 0.02)
  eff <- rep(c(0.3, -0.2, 0), length.out = k)
  yb <- as.vector(xb %*% eff) + (if (chance(0.06)) 0 else rnorm(n, 0, ys)) + (if (chance(0.1)) 0.01 else 0)
  if (chance(0.03)) yb <- round(yb, 2)
  xp <- 2 * pnorm(-abs(xb / xs))
  if (chance(0.25)) xp[] <- runif(n * k, 0.01, 1)                    # weak instruments everywhere
  if (chance(0.25)) xp[, sample.int(k, 1)] <- runif(n, 1e-3, 1)      # an exposure with no significant variant
  if (chance(0.25)) xp[] <- 10^-runif(n * k, 0, 12)                  # p-values spread around the thresholds
  if (chance(0.1)) xp[sample.int(n * k, min(n * k, 3))] <- one_of(c(5e-8, 1e-3, 1, 0))
  yp <- 2 * pnorm(-abs(yb / ys))
  holes <- function(m, p, values = c(NA, NA, NaN)) { if (chance(p)) m[sample.int(length(m), sample.int(min(3, length(m)), 1))] <- one_of(values); m }
  xb <- holes(xb, 0.08); xp <- holes(xp, 0.08); xs <- holes(xs, 0.03)
  yb <- holes(yb, 0.06); ys <- holes(ys, 0.06, c(NA, NaN, 0, Inf, -0.01)); yp <- holes(yp, 0.03)
  if (chance(0.01)) xb <- holes(xb, 1, c(Inf, -Inf))
  ids <- if (chance(0.7)) paste0("x", sample.int(12, k)) else if (chance(0.5)) sample(c(letters, LETTERS, "NA", "x 1", "10", "9"), k) else NULL
  id_values <- if (!is.null(ids)) ids else if (chance(0.6)) sample.int(200L, k) else one_of(list(c(1, 2.5, 1e5, 1e15, 0.1 + 0.2, 1e-5), c(3, 2, 1, 1/3, 123456.7, 100)))[seq_len(k)]
  ids <- as.character(id_values)
  snp <- paste0("rs", seq_len(n))
  if (chance(0.04)) snp[sample.int(n, 1)] <- one_of(c("NA", "", snp[1]))
  if (chance(0.02)) snp <- rep("", n)
  if (chance(0.05)) snp <- NULL
  dimnames(xb) <- dimnames(xp) <- dimnames(xs) <- list(snp, ids)
  expname <- data.frame(id.exposure = id_values, exposure = paste("trait", ids), stringsAsFactors = FALSE)
  if (chance(0.5)) expname <- expname[sample.int(k), , drop = FALSE]
  if (chance(0.04)) expname$exposure <- one_of(list(seq_len(k), c(NA, paste("t", ids))[seq_len(k)], seq_len(k) / 4, rep(c(TRUE, NA, FALSE), 2)[seq_len(k)]))
  if (chance(0.04)) expname <- expname[-sample.int(k, 1), , drop = FALSE]
  if (chance(0.04)) expname <- rbind(expname, expname[sample.int(nrow(expname), min(nrow(expname), 2)), , drop = FALSE], expname[0, ])
  if (chance(0.03) && nrow(expname) > 0) {                             # a row for an exposure that is not in the matrices
    extra <- expname[1, , drop = FALSE]
    extra$id.exposure <- if (is.character(id_values)) one_of(c("zz", NA)) else if (is.integer(id_values)) one_of(c(999L, NA)) else one_of(c(7.25, NA, NaN))
    expname <- if (chance(0.5)) rbind(expname, extra) else rbind(extra, expname)
  }
  m <- if (chance(0.93)) 1L else one_of(c(2L, k, 2L * k, 3L))
  outname <- data.frame(id.outcome = paste0("o", seq_len(m)), outcome = paste("trait o", seq_len(m)), stringsAsFactors = FALSE)
  if (chance(0.03)) outname$id.outcome <- seq_len(m) + 10L
  if (chance(0.02)) outname$outcome <- NA_character_
  rownames(expname) <- NULL
  list(exposure_beta = xb, exposure_pval = xp, exposure_se = xs, outcome_beta = yb, outcome_pval = yp, outcome_se = ys, expname = expname, outname = outname)
}

con <- file(out, "w")
ncall <- 0L
for (case in seq_len(ncase)) {
  mv <- random_mvdat()
  snp <- rownames(mv$exposure_beta)
  writeLines(c(paste("CASE", case), paste("DIM", nrow(mv$exposure_beta), ncol(mv$exposure_beta)),
    if (is.null(snp)) "NOSNP" else paste(c("SNP", snp), collapse = "\t"), paste(c("IDS", colnames(mv$exposure_beta)), collapse = "\t"),
    column("EXPNAME_ID", mv$expname$id.exposure), column("EXPNAME_NAME", mv$expname$exposure),
    column("OUTNAME_ID", mv$outname$id.outcome), column("OUTNAME_NAME", mv$outname$outcome),
    numbers("BETA", mv$exposure_beta), numbers("PVAL", mv$exposure_pval), numbers("SE", mv$exposure_se),
    numbers("OBETA", mv$outcome_beta), numbers("OPVAL", mv$outcome_pval), numbers("OSE", mv$outcome_se)), con)
  thresholds <- c(5e-8, 1e-3, 1)
  if (chance(0.2)) thresholds[sample.int(3, 1)] <- one_of(c(0.05, 1e-5, 0, 2, NA, as.vector(mv$exposure_pval)[1]))
  add <- function(fn, ic, is, pt, expr) {
    lines <- run_original("r", expr)
    writeLines(c(paste("CALL", fn, ic, is, if (is.na(pt)) "NA" else sprintf("%a", pt), length(lines)), lines), con)
    ncall <<- ncall + 1L
  }
  for (ic in c(FALSE, TRUE)) for (is in c(FALSE, TRUE)) for (pt in thresholds) {
    add("mv_multiple", ic, is, pt, mv_multiple(mv, intercept = ic, instrument_specific = is, pval_threshold = pt))
    add("mv_residual", ic, is, pt, mv_residual(mv, intercept = ic, instrument_specific = is, pval_threshold = pt))
  }
  for (pt in thresholds[c(1, 3)]) {
    add("mv_ivw", FALSE, FALSE, pt, mv_ivw(mv, pval_threshold = pt))
    add("mv_basic", FALSE, FALSE, pt, mv_basic(mv, pval_threshold = pt))
  }
}
close(con)
cat(ncase, "inputs,", ncall, "calls\n")
