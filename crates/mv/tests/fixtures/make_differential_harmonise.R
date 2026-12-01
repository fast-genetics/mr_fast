# Differential test of mv_harmonise_data: random exposure tables (several exposures) and outcome
# tables, and what TwoSampleMR returns on them, every number with all its bits. The test
# crates/mv/tests/differential_harmonise.rs reads the file and compares.
#
#   Rscript make_differential_harmonise.R <output file> <number of inputs> <seed> [largest number of variants] [all]
#
# Each input is run with one strictness drawn at random, or with `all` with each of 1, 2 and 3.
# The bundled fixture is `Rscript make_differential_harmonise.R differential_harmonise.txt 140 20261203 5`.
# The full run (3,000 inputs, up to 40 variants, the three strictnesses) is made the same way
# into a file outside the repository:
# `Rscript make_differential_harmonise.R <file> 3000 20261204 40 all`, and given to the test in
# the environment variable MR_FAST_MVH_DIFFERENTIAL.
#
# Most numbers are fractions with a power of two below (few digits in hexadecimal: the result
# of mv_harmonise_data holds numbers of the input, their negatives and 1 - frequency only);
# one input in ten has numbers with all their digits.
suppressMessages(library(TwoSampleMR))
a <- commandArgs(TRUE)
out <- a[1]; ncase <- as.integer(a[2]); set.seed(as.integer(a[3])); maxn <- if (length(a) > 3) as.integer(a[4]) else 40L
all_strictness <- length(a) > 4 && a[5] == "all"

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
# the names of the rows and columns of each matrix, as validation/golden/make_golden.R adds them
mvh_names <- function(r) {
  out <- list()
  for (nm in names(r)) {
    out[nm] <- list(r[[nm]])
    if (is.matrix(r[[nm]])) { out[paste0(nm, ".rownames")] <- list(rownames(r[[nm]])); out[paste0(nm, ".colnames")] <- list(colnames(r[[nm]])) }
  }
  out
}

chance <- function(p) runif(1) < p
one_of <- function(x) x[[sample.int(length(x), 1)]]
some <- function(n, most = 3L) sample.int(n, min(n, sample.int(most, 1)))
# a table of the fixture: its numbers of columns and rows and whether it has character row
# names; then one line per column (name, type, values; a missing text is written <NA>, since
# "NA" can be a name) and the line of the row names
table_lines <- function(tag, d) {
  rn <- attr(d, "row.names"); has <- is.character(rn)
  column <- function(nm) { v <- d[[nm]]
    type <- if (is.character(v)) "chr" else if (is.integer(v)) "int" else if (is.logical(v)) "lgl" else "dbl"
    paste(c(nm, type, if (is.double(v)) ifelse(is.na(v) & !is.nan(v), "NA", sprintf("%a", v))
                      else ifelse(is.na(v), if (is.character(v)) "<NA>" else "NA", as.character(v))), collapse = "\t") }
  c(paste(tag, ncol(d), nrow(d), as.integer(has)), vapply(names(d), column, ""), if (has) paste(c("RN", rn), collapse = "\t"))
}

al <- c("A", "C", "G", "T"); comp <- c(A = "T", T = "A", C = "G", G = "C")
random_tables <- function() {
  k <- if (chance(0.03)) 1L else sample(2:6, 1, prob = c(5, 4, 2, 1, 1))
  n <- if (chance(0.1)) 1L else sample.int(maxn, 1)
  fine <- chance(0.1)                                   # numbers with all their digits
  frac <- function(lo, hi, den, m = n) if (fine) runif(m, lo / den, hi / den) else sample(lo:hi, m, TRUE) / den
  snp <- paste0("s", seq_len(n))
  if (n <= 9 && chance(0.05)) snp <- sample(c("rs10", "rs1", "RS1", "rs2", "a b", "NA", "1", "01", "TRUE", "s_1"), n)
  snp_int <- chance(0.05); if (snp_int) snp <- sample.int(50L, n)
  ids <- switch(sample(c("text", "int", "lgl", "odd"), 1, prob = c(0.55, 0.3, 0.03, 0.12)),
    text = paste0("x", sample.int(12, k)), int = sample(c(-3:20, 100L, 1000L), k),
    lgl = if (k <= 2) sample(c(TRUE, FALSE), k) else paste0("x", sample.int(12, k)),
    odd = sample(c("SNP", "dat", "", "NA", "b", "B", "a", "x 1", "10", "9", "é", "Z"), k))
  enames <- paste("t", ids)
  if (chance(0.05)) enames <- one_of(list(rep("same", k), seq_len(k), rep(NA_character_, k)))
  ea <- sample(al, n, TRUE); oa <- vapply(ea, function(x) sample(setdiff(al, x), 1), "", USE.NAMES = FALSE)
  if (chance(0.3)) { i <- some(n, 4L); oa[i] <- comp[ea[i]] }                                       # palindromic
  if (chance(0.08)) { i <- some(n); j <- sample.int(4, 1); ea[i] <- c("I", "D", "AT", "A")[j]; oa[i] <- c("D", "I", "A", "ATT")[j] }
  f <- if (chance(0.3)) frac(100, 156, 256) else frac(1, 255, 256)
  e <- do.call(rbind, lapply(seq_len(k), function(j) {
    x <- data.frame(SNP = snp, exposure = enames[j], id.exposure = ids[j], effect_allele.exposure = ea, other_allele.exposure = oa,
      eaf.exposure = if (chance(0.7)) f else frac(1, 255, 256), beta.exposure = frac(-300, 300, 1024), se.exposure = frac(4, 40, 2048),
      pval.exposure = if (fine) runif(n) else 2^-sample(0:80, n, TRUE), stringsAsFactors = FALSE)
    if (j > 1 && chance(0.05)) { i <- some(n); t <- x$effect_allele.exposure[i]; x$effect_allele.exposure[i] <- x$other_allele.exposure[i]; x$other_allele.exposure[i] <- t }
    x }))
  hole <- function(d, col, p, value = NA) { if (col %in% names(d) && nrow(d) > 0 && chance(p)) d[[col]][some(nrow(d))] <- value; d }
  if (is.character(ids) && "NA" %in% ids && k > 1 && chance(0.5)) e$id.exposure[e$id.exposure == one_of(setdiff(ids, "NA"))] <- NA   # an id "NA" and a missing id
  for (col in c("beta.exposure", "se.exposure", "pval.exposure", "eaf.exposure", "other_allele.exposure")) e <- hole(e, col, 0.08)
  for (col in c("effect_allele.exposure", "SNP", "id.exposure")) e <- hole(e, col, 0.03)
  e <- hole(e, "effect_allele.exposure", 0.03, one_of(c("a", "t", "", "N")))
  if (chance(0.25)) e <- e[-some(nrow(e)), , drop = FALSE]
  if (chance(0.2)) { d <- e[some(nrow(e)), , drop = FALSE]; d$beta.exposure <- d$beta.exposure + 0.5; e <- rbind(e, d) }
  if (chance(0.3) && nrow(e) > 1) e <- e[sample.int(nrow(e)), , drop = FALSE]
  if (chance(0.1)) e$mr_keep.exposure <- sample(c(TRUE, TRUE, FALSE, if (chance(0.2)) NA), nrow(e), TRUE)
  if (chance(0.05)) e$samplesize.exposure <- rep(1000L, nrow(e))
  if (chance(0.03)) e$keepsnp <- sample(c(as.character(snp), NA), nrow(e), TRUE)
  if (chance(0.01)) e$exposure_dat <- rep(1L, nrow(e))
  if (chance(0.03)) e$pval.exposure <- rep(NA, nrow(e))
  if (chance(0.04)) e[[one_of(c("SNP", "id.exposure", "exposure", "effect_allele.exposure", "beta.exposure", "se.exposure", "pval.exposure", "other_allele.exposure", "eaf.exposure"))]] <- NULL

  m <- if (chance(0.85)) 1L else sample(2:3, 1)
  oids <- if (chance(0.8)) paste0("o", sample.int(9, m)) else sample.int(30L, m)
  o <- do.call(rbind, lapply(seq_len(m), function(j) {
    i <- if (chance(0.6)) seq_len(n) else sort(sample.int(n, sample(0:n, 1)))
    conf <- sample(5, length(i), TRUE, prob = c(4, 2, 2, 1, 1)); swap <- conf %in% c(2, 4)
    a1 <- ea[i]; a2 <- oa[i]; ok <- a1 %in% al & a2 %in% al; flip <- conf %in% c(3, 4) & ok
    a1[flip] <- comp[a1[flip]]; a2[flip] <- comp[a2[flip]]
    b1 <- ifelse(swap, a2, a1); b2 <- ifelse(swap, a1, a2); bad <- conf == 5; b1[bad] <- sample(al, sum(bad), TRUE)
    x <- data.frame(SNP = snp[i], beta.outcome = frac(-300, 300, 1024, length(i)), se.outcome = frac(4, 40, 2048, length(i)),
      eaf.outcome = ifelse(swap, 1 - f[i], f[i]), effect_allele.outcome = unname(b1), other_allele.outcome = unname(b2),
      pval.outcome = if (fine) runif(length(i)) else 2^-sample(0:80, length(i), TRUE), id.outcome = rep(oids[j], length(i)),
      outcome = rep(paste("out", oids[j]), length(i)), stringsAsFactors = FALSE)
    if (chance(0.15) && nrow(x) > 0) {                                                   # variants that no exposure has
      q <- x[rep(1, sample.int(2, 1)), , drop = FALSE]; q$SNP <- if (snp_int) 900L + seq_len(nrow(q)) else paste0("q", seq_len(nrow(q))); x <- rbind(x, q) }
    x }))
  for (col in c("beta.outcome", "se.outcome", "pval.outcome", "eaf.outcome", "other_allele.outcome")) o <- hole(o, col, 0.08)
  for (col in c("effect_allele.outcome", "SNP")) o <- hole(o, col, 0.03)
  o <- hole(o, "id.outcome", 0.01)
  if (chance(0.15) && nrow(o) > 0) { d <- o[some(nrow(o)), , drop = FALSE]; d$beta.outcome <- d$beta.outcome + 0.5; o <- rbind(o, d) }
  if (chance(0.3) && nrow(o) > 1) o <- o[sample.int(nrow(o)), , drop = FALSE]
  if (snp_int && chance(0.5)) o$SNP <- as.character(o$SNP)
  if (chance(0.1)) o$mr_keep.outcome <- sample(c(TRUE, TRUE, FALSE), nrow(o), TRUE)
  if (chance(0.03)) o$pval.outcome <- rep(NA, nrow(o))
  if (chance(0.05)) o$pval.outcome <- NULL
  if (chance(0.04)) o[[one_of(c("SNP", "id.outcome", "outcome", "effect_allele.outcome", "beta.outcome", "se.outcome", "other_allele.outcome", "eaf.outcome"))]] <- NULL
  rownames(e) <- NULL; rownames(o) <- NULL
  if (chance(0.03) && nrow(e) > 0) rownames(e) <- paste0("r", seq_len(nrow(e)))
  if (chance(0.03) && nrow(o) > 0) rownames(o) <- paste0("w", seq_len(nrow(o)))
  list(e = e, o = o)
}

con <- file(out, "w")
ncall <- 0L
for (case in seq_len(ncase)) {
  t <- random_tables()
  writeLines(c(paste("CASE", case), table_lines("E", t$e), table_lines("O", t$o)), con)
  strict <- if (all_strictness) c(1, 2, 3) else if (chance(0.05)) one_of(c(0, 4)) else sample(3, 1)
  if (all_strictness && chance(0.03)) strict <- c(strict, one_of(c(0, 4)))
  for (s in strict) {
    lines <- run_original("r", mvh_names(mv_harmonise_data(t$e, t$o, harmonise_strictness = s)))
    writeLines(c(paste("CALL", s, length(lines)), lines), con)
    ncall <- ncall + 1L
  }
}
close(con)
cat(ncase, "inputs,", ncall, "calls\n")
