# mr_fast from R: thin wrappers that write the table, run the binary and read the result.
#
#   source("mr_fast.R")
#   res <- mr_fast(dat)                          # in place of TwoSampleMR::mr(dat)
#   dat <- mr_fast_harmonise(exposure_dat, outcome_dat)
#   pr  <- mr_fast_presso(dat, OUTLIERtest = TRUE, DISTORTIONtest = TRUE)
#   ins <- mr_fast_clump(data.frame(rsid = , pval = , id = ), bfile = "panel", clump_r2 = 0.1)
#
# Needs data.table and the binary: on the PATH, or options(mr_fast.bin = "/path/to/mr_fast"),
# or the environment variable MR_FAST. Arguments have the names and defaults of the R
# functions. Two things differ from them, on purpose (see the README of the repository):
#
# * The default mode of mr_fast is on: every pair has its own random stream (the column
#   `seed` of the result states its seed), a pair on which the original stops does not stop
#   the others, and the named corrections are made. `exact = TRUE` gives the originals as
#   they are: mr_fast(dat, exact = TRUE, seed = 42) is set.seed(42); mr(dat).
# * Warnings and errors of single pairs do not arrive as R conditions. They are the
#   attribute "messages" of the result (a table with the pair, the kind and the text), and
#   one warning says how many there are.
#
# Numbers go to the binary with 17 significant digits, so it computes on the doubles R
# holds. The tables it writes hold every bit; they are read back with fread(), which for a
# few decimal texts returns the neighbouring double (a difference in the last bit). Where
# that matters, keep the files (`keep = "prefix"`) and read them with an exact parser.

mr_fast_bin <- function() {
  b <- getOption("mr_fast.bin", Sys.getenv("MR_FAST", "mr_fast"))
  if (Sys.which(b) == "" && !file.exists(b)) stop("mr_fast: the binary '", b, "' was not found; set options(mr_fast.bin = ...)")
  b
}

.mrf_write <- function(d, path) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  for (j in seq_along(d)) {
    x <- d[[j]]
    if (is.factor(x)) d[[j]] <- as.character(x)
    else if (is.double(x)) { s <- sprintf("%.17g", x); s[is.na(x) & !is.nan(x)] <- NA_character_; d[[j]] <- s }
  }
  data.table::fwrite(d, path, sep = "\t", na = "NA", quote = "auto")
}

.mrf_read <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)
  as.data.frame(data.table::fread(path, sep = "\t", na.strings = "NA"), stringsAsFactors = FALSE)
}

.mrf_flag <- function(name, value) c(paste0("--", name), if (is.logical(value)) tolower(as.character(value)) else format(value, scientific = FALSE, digits = 17, trim = TRUE))

# Runs one command. Returns the prefix of its output files.
.mrf_run <- function(command, args, exact, seed, threads, without, keep) {
  prefix <- if (is.null(keep)) tempfile("mr_fast_") else keep
  a <- c(command, args, "--out", prefix)
  if (exact) a <- c(a, "--exact")
  if (!is.null(seed)) a <- c(a, "--seed", format(as.integer(seed)))
  if (!is.null(threads)) a <- c(a, "--threads", format(as.integer(threads)))
  if (!is.null(without)) a <- c(a, "--without", paste(without, collapse = ","))
  err <- tempfile("mr_fast_err_")
  status <- system2(mr_fast_bin(), shQuote(a), stdout = FALSE, stderr = err)
  said <- readLines(err, warn = FALSE); unlink(err)
  if (!status %in% c(0L, 1L)) stop(paste(c(paste0("mr_fast ", command, " ended with status ", status), said), collapse = "\n"), call. = FALSE)
  if (exact) for (w in sub("^Warning: ", "", grep("^Warning: ", said, value = TRUE))) warning(w, call. = FALSE)
  prefix
}

.mrf_messages <- function(x, prefix) {
  m <- .mrf_read(paste0(prefix, ".messages.tsv"))
  if (!is.null(m) && nrow(m)) {
    n <- table(factor(m$kind, c("error", "warning", "changed")))
    warning(sprintf("mr_fast: %d errors, %d warnings and %d corrections of single pairs; see attr(result, \"messages\")", n[1], n[2], n[3]), call. = FALSE)
  }
  attr(x, "messages") <- m
  x
}

.mrf_clean <- function(prefix, keep, inputs) {
  unlink(inputs)
  if (is.null(keep)) unlink(Sys.glob(paste0(prefix, ".*")))
}

# TwoSampleMR::mr(dat, parameters, method_list). `method_list` as in mr(), or "all".
# `analyses`: any of "mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout",
# "directionality", "steiger_filtering"; with one analysis its table is returned, with
# several a named list of tables.
mr_fast <- function(dat, parameters = list(), method_list = NULL, analyses = "mr",
                    exact = FALSE, seed = NULL, threads = NULL, without = NULL, keep = NULL) {
  known <- c("mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger_filtering")
  stopifnot(length(analyses) > 0, all(analyses %in% known))
  input <- tempfile("mr_fast_dat_", fileext = ".tsv"); .mrf_write(dat, input)
  a <- c("--dat", input)
  if (!is.null(method_list)) a <- c(a, "--method-list", paste(method_list, collapse = ","))
  for (p in intersect(names(parameters), c("nboot", "phi", "penk", "alpha"))) a <- c(a, .mrf_flag(p, parameters[[p]]))
  if (!"mr" %in% analyses) a <- c(a, "--mr", "false")
  for (x in setdiff(analyses, "mr")) a <- c(a, paste0("--", gsub("_", "-", x)))
  prefix <- .mrf_run("mr", a, exact, seed, threads, without, keep)
  out <- lapply(stats::setNames(analyses, analyses), function(x) .mrf_read(paste0(prefix, ".", x, ".tsv")))
  out <- if (length(out) == 1) out[[1]] else out
  out <- if (exact) out else .mrf_messages(out, prefix)
  .mrf_clean(prefix, keep, input)
  out
}

# TwoSampleMR::harmonise_data(exposure_dat, outcome_dat, action)
mr_fast_harmonise <- function(exposure_dat, outcome_dat, action = 2,
                              exact = FALSE, threads = NULL, without = NULL, keep = NULL) {
  fe <- tempfile("mr_fast_exp_", fileext = ".tsv"); fo <- tempfile("mr_fast_out_", fileext = ".tsv")
  .mrf_write(exposure_dat, fe); .mrf_write(outcome_dat, fo)
  prefix <- .mrf_run("harmonise", c("--exposure", fe, "--outcome", fo, "--action", paste(action, collapse = ",")), exact, NULL, threads, without, keep)
  out <- .mrf_read(paste0(prefix, ".harmonised.tsv"))
  out <- if (exact) out else .mrf_messages(out, prefix)
  .mrf_clean(prefix, keep, c(fe, fo))
  out
}

# MRPRESSO::mr_presso() on every pair of a harmonised table. Returns a list of three tables:
# `main` (two rows per pair), `global` (global and distortion test, one row per pair) and
# `outliers` (the outlier test, one row per variant).
mr_fast_presso <- function(dat, OUTLIERtest = FALSE, DISTORTIONtest = FALSE, NbDistribution = 1000, SignifThreshold = 0.05,
                           exact = FALSE, seed = NULL, threads = NULL, without = NULL, keep = NULL) {
  input <- tempfile("mr_fast_dat_", fileext = ".tsv"); .mrf_write(dat, input)
  a <- c("--dat", input, .mrf_flag("OUTLIERtest", OUTLIERtest), .mrf_flag("DISTORTIONtest", DISTORTIONtest),
         .mrf_flag("NbDistribution", NbDistribution), .mrf_flag("SignifThreshold", SignifThreshold))
  prefix <- .mrf_run("presso", a, exact, seed, threads, without, keep)
  out <- list(main = .mrf_read(paste0(prefix, ".presso.tsv")), global = .mrf_read(paste0(prefix, ".presso_global.tsv")),
              outliers = .mrf_read(paste0(prefix, ".presso_outliers.tsv")))
  out <- if (exact) out else .mrf_messages(out, prefix)
  .mrf_clean(prefix, keep, input)
  out
}

# ieugwasr::ld_clump(dat, clump_kb, clump_r2, clump_p, bfile): `dat` has rsid, pval and id;
# one clumping per id, the panel read once. Other columns come back with the rows kept.
mr_fast_clump <- function(dat, clump_kb = 10000, clump_r2 = 0.001, clump_p = 0.99, bfile,
                          exact = FALSE, threads = NULL, without = NULL, keep = NULL) {
  input <- tempfile("mr_fast_in_", fileext = ".tsv"); .mrf_write(dat, input)
  a <- c("--bfile", bfile, "--in", input, .mrf_flag("clump-kb", clump_kb), .mrf_flag("clump-r2", clump_r2), .mrf_flag("clump-p", clump_p))
  prefix <- .mrf_run("clump", a, exact, NULL, threads, without, keep)
  out <- .mrf_read(paste0(prefix, ".clumped.tsv"))
  out <- if (exact) out else .mrf_messages(out, prefix)
  .mrf_clean(prefix, keep, input)
  out
}
