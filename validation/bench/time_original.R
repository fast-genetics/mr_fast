# Step 8, the originals: CPU time, wall time and peak memory of each call, measured around
# the computation (not around loading the packages or reading the tables).
#   Rscript time_original.R OUT.tsv KIND [ARGS]
# Paths come from the environment: DATA_DIR (trait campaign), QTL_DIR (gene expression
# campaign), WORK_DIR (inputs made by make_inputs.py), PLINK (the PLINK 1.9 binary).
# One process is one unit of work on one thread. KIND:
#   trait PAIR           harmonise_data, mr() with every method, the sensitivity analyses
#   presso PAIR          mr_presso on the kept rows of a trait pair (1,000 simulations)
#   gene CHUNK           one table of the gene expression campaign: harmonise_data, mr()
#                        (every method on chromosomes 19 to 22, the default ones elsewhere),
#                        the sensitivity analyses, mr_presso per pair of four instruments or more
#   gene_default CHUNK   mr() with the default methods alone (for the chromosomes 19 to 22)
#   sub FILE [presso]    a table of WORK_DIR/sub: mr() with every method, and mr_presso if asked
#   clump_trait ACC      ld_clump_local on the stored input of one trait, full panel
#   clump_genes FILE     ld_clump on a clumping table of WORK_DIR/clump (one PLINK run per id)
# A row per timed call is appended to OUT.tsv:
#   kind unit stage pairs pairs3 rows cpu_s wall_s hwm_kb status
# cpu_s is user + system time of the R process and of its children (PLINK); hwm_kb is the
# peak resident memory of the R process so far (the packages included; PLINK not included).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
GOLDEN_DIR <- normalizePath(file.path(here, "..", "golden")); source(file.path(GOLDEN_DIR, "lib.R")); suppressMessages(library(ieugwasr))
a <- commandArgs(TRUE); OUT <- a[1]; kind <- a[2]; unit <- a[3]
D <- Sys.getenv("DATA_DIR"); Q <- Sys.getenv("QTL_DIR"); WK <- Sys.getenv("WORK_DIR"); plink <- Sys.getenv("PLINK", "/usr/bin/plink1.9")
NUM <- c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome",
         "samplesize.exposure", "samplesize.outcome")
cpu <- function() sum(proc.time()[c(1, 2, 4, 5)], na.rm = TRUE)
hwm <- function() as.numeric(gsub("[^0-9]", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE)))
rows <- list()
note <- function(stage, pairs, pairs3, n, cpu_s, wall_s, status)
  rows[[length(rows) + 1]] <<- data.frame(kind = kind, unit = unit, stage = stage, pairs = pairs, pairs3 = pairs3, rows = n,
    cpu_s = sprintf("%.3f", cpu_s), wall_s = sprintf("%.3f", wall_s), hwm_kb = hwm(), status = status)
# Time one call as the campaign scripts make it: messages and warnings silenced, an error caught.
timed <- function(stage, d, expr) {
  k <- if (is.null(d) || !nrow(d)) integer(0) else if ("mr_keep" %in% names(d)) table(paste(d$id.exposure, d$id.outcome)[d$mr_keep]) else nrow(d)
  np <- if (!is.null(d) && "id.exposure" %in% names(d) && "id.outcome" %in% names(d)) length(unique(paste(d$id.exposure, d$id.outcome))) else 1L
  c0 <- cpu(); w0 <- proc.time()[[3]]
  val <- withCallingHandlers(tryCatch(suppressMessages(expr), error = function(e) structure(conditionMessage(e), class = "bench_error")),
    warning = function(w) invokeRestart("muffleWarning"))
  note(stage, np, sum(k >= 3), sum(k), cpu() - c0, proc.time()[[3]] - w0, if (inherits(val, "bench_error")) "error" else "ok")
  val
}
note("loaded", 0, 0, 0, cpu(), proc.time()[[3]], "ok")       # what the process cost before any table was read
sens <- function(d) {
  timed("heterogeneity", d, mr_heterogeneity(d)); timed("pleiotropy", d, mr_pleiotropy_test(d)); timed("singlesnp", d, mr_singlesnp(d))
  timed("leaveoneout", d, mr_leaveoneout(d)); timed("steiger", d, directionality_test(d))
}
presso <- function(stage, k) timed(stage, k, mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome",
  SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = k, NbDistribution = 1000, SignifThreshold = 0.05, seed = 42))

if (kind == "trait") {
  P <- file.path(D, "work", "pairs")
  ed <- read_exact(file.path(P, paste0(unit, ".exposure.tsv")), NUM); od <- read_exact(file.path(P, paste0(unit, ".outcome.tsv")), NUM)
  h <- timed("harmonise", NULL, harmonise_data(ed, od, action = 2))
  d <- read_exact(file.path(P, paste0(unit, ".tsv")), NUM)
  rows[[length(rows)]]$rows <- sum(d$mr_keep)
  set.seed(42); timed("mr_all", d, mr(d, method_list = ALL_METHODS)); sens(d)
}
if (kind == "presso") {
  d <- read_exact(file.path(D, "work", "pairs", paste0(unit, ".tsv")), NUM)
  r <- presso("presso", subset(d, mr_keep))
  if (length(a) > 3) writeLines(dump_lines("presso", r), a[4])       # the result with every bit, to compare with the port
}
if (kind %in% c("gene", "gene_default")) {
  P <- file.path(Q, "work", "pairs"); full <- as.integer(sub("chr([0-9]+)_.*", "\\1", unit)) %in% 19:22
  if (kind == "gene") {
    ed <- read_exact(file.path(P, paste0(unit, ".exposure.tsv")), NUM); od <- read_exact(file.path(P, paste0(unit, ".outcome.tsv")), NUM)
    timed("harmonise", NULL, harmonise_data(ed, od, action = 2))
  }
  d <- read_exact(file.path(P, paste0(unit, ".tsv")), NUM)
  if (kind == "gene") rows[[length(rows)]][c("pairs", "rows")] <- list(length(unique(d$id.exposure)), sum(d$mr_keep))
  set.seed(42)
  if (full && kind == "gene") timed("mr_all", d, mr(d, method_list = ALL_METHODS)) else timed("mr_default", d, mr(d))
  if (kind == "gene") { sens(d)
    if (full) { k <- d[d$mr_keep, ]; for (g in names(which(table(k$id.exposure) >= 4))) presso("presso", k[k$id.exposure == g, ]) }
  }
}
if (kind == "sub") {
  d <- read_exact(file.path(WK, "sub", paste0(unit, ".tsv")), NUM)
  set.seed(42); timed("mr_all", d, mr(d, method_list = ALL_METHODS))
  set.seed(42); timed("mr_default", d, mr(d))
  if (length(a) > 3 && a[4] == "presso") presso("presso", subset(d, mr_keep))
}
if (kind == "clump_trait") {
  x <- as.data.frame(fread(file.path(D, "work", "clumped", paste0(unit, ".in.tsv")), sep = "\t")); x$pval <- as.numeric(x$pval)
  r <- timed("ld_clump_local", NULL, ld_clump_local(data.frame(rsid = x$rsid, pval = x$pval, id = unit), clump_kb = 10000, clump_r2 = 0.001,
    clump_p = 1, bfile = file.path(D, "panel", "EUR"), plink_bin = plink))
  rows[[length(rows)]][c("pairs", "rows")] <- list(1L, nrow(x))
}
if (kind == "clump_genes") {
  x <- as.data.frame(fread(file.path(WK, "clump", paste0(unit, ".tsv")), sep = "\t")); x$pval <- as.numeric(x$pval)
  r <- timed("ld_clump", NULL, suppressWarnings(ld_clump(data.frame(rsid = x$rsid, pval = x$pval, id = x$id), clump_kb = 10000, clump_r2 = 0.1,
    clump_p = 1, bfile = file.path(Q, "panel"), plink_bin = plink)))
  rows[[length(rows)]][c("pairs", "rows")] <- list(length(unique(x$id)), nrow(x))
}
fwrite(rbindlist(rows), OUT, sep = "\t", append = file.exists(OUT), quote = FALSE)
