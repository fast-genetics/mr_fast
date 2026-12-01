# Shared by the scripts that make the fixtures of crates/rstats (stats_gen_*.R, linalg_gen_*.R):
# reference values computed by R 4.3.3 with the reference BLAS and LAPACK 3.12.0, every number
# written with all its bits (C99 hexadecimal). Run a script with `Rscript <script>` from this
# directory; it rewrites its fixture. With FIXTURE_FULL=1 nothing is thinned out and the
# fixture is written to the directory named by FIXTURE_OUT (for verification on the complete
# output before the thinned fixture is committed).
#
# Format of a fixture, read by tests/stats_fixture/mod.rs:
#   THIN <limit> <stride>      a vector of the results longer than <limit> is stored as every
#                              <stride>-th element (from the first) and the last one
#   CASE <id>                  a set of inputs
#   IN <name> HEX [dims] <values>          an input, given in full
#   IN <name> GEN <kind> <seed> <n>        an input that both sides generate (gen() below)
#   CALL <function> [name=value ...]       a call on these inputs
#   OUT <line>                 what R returned for the call: `WARNING <text>`, `ERROR <text>`,
#                              or `<name> [dims] <values>`
# Consecutive calls on the same inputs share one CASE. The complete set of cases is larger
# than what is kept in the repository: without FIXTURE_FULL the vectors are thinned as said
# above and, when a fixture would exceed its budget, only one CASE in k is written (chosen by
# a fixed pseudo-random sequence; k is the smallest that fits). The complete set was compared before the fixture was reduced.
FULL <- nzchar(Sys.getenv("FIXTURE_FULL"))
THIN_LIMIT <- if (FULL) 1e9 else 48
THIN_STRIDE <- 61
.id <- 0L

hexv <- function(v) {
  if (is.double(v)) ifelse(is.na(v) & !is.nan(v), "NA", sprintf("%a", v))
  else if (is.logical(v)) ifelse(is.na(v), "NA", ifelse(v, "TRUE", "FALSE"))
  else ifelse(is.na(v), "NA", as.character(v))
}
thin <- function(v) {
  n <- length(v)
  if (n > THIN_LIMIT) v[unique(c(seq(1, n, by = THIN_STRIDE), n))] else v
}
out_line <- function(name, x) {
  d <- dim(x); v <- as.vector(x)
  if (length(v) > THIN_LIMIT) paste0(name, " THIN ", length(v), " ", paste(hexv(thin(v)), collapse = " "))
  else paste0(name, if (!is.null(d)) paste0(" [", paste(d, collapse = "x"), "]"), " ", paste(hexv(v), collapse = " "))
}

# A generator that R and Rust can both run with identical bits: the Lehmer sequence
# x <- 16807 x mod (2^31 - 1), exact in doubles, and only +, -, *, /, floor and powers of two.
lehmer <- function(seed, n) {
  x <- numeric(n); s <- seed
  for (i in seq_len(n)) { s <- (16807 * s) %% 2147483647; x[i] <- s }
  x
}
gen <- function(kind, seed, n) {
  u <- lehmer(seed, n) / 2147483647
  switch(kind,
    unif = u,                                             # (0, 1)
    sym = u - 0.5,                                        # (-0.5, 0.5)
    bell = {                                              # sum of four uniforms, centred
      v <- lehmer(seed + 1000003, 3 * n) / 2147483647
      i <- 3 * seq_len(n); (u + v[i - 2] + v[i - 1] + v[i]) - 2 },
    wide = {                                              # magnitudes from 2^-996 to 2^996
      k <- floor(lehmer(seed + 7919, n) / 2147483647 * 1993) - 996
      (u - 0.5) * 2^k },
    mid = {                                               # magnitudes from 2^-40 to 2^40
      k <- floor(lehmer(seed + 7919, n) / 2147483647 * 81) - 40
      (u - 0.5) * 2^k },
    ties = floor(u * 7) / 4,                              # seven distinct values
    pos = u + 0.015625,                                   # positive, away from 0
    wwide = {                                             # positive, from 2^-45 to 2^39
      k <- floor(lehmer(seed + 7919, n) / 2147483647 * 81) - 40
      abs((u - 0.5) * 2^k) + 2^-45 },
    wzero = { w <- u + 0.015625; w[seq_len(n) %% 3 == 1] <- 0; w },   # every third is zero
    stop("unknown kind"))
}

.blocks <- list()      # one character vector per CASE
.last_in <- NULL
case <- function(fn, ..., inputs = list(), expr) {
  args <- list(...)
  a <- if (length(args)) paste0(" ", paste0(names(args), "=", vapply(args, function(v) as.character(v), ""), collapse = " ")) else ""
  ins <- character(0)
  for (nm in names(inputs)) {
    x <- inputs[[nm]]
    if (is.list(x)) ins <- c(ins, paste("IN", nm, "GEN", x$kind, x$seed, x$n))
    else { d <- dim(x); ins <- c(ins, paste0("IN ", nm, " HEX", if (!is.null(d)) paste0(" [", paste(d, collapse = "x"), "]"), " ", paste(hexv(as.vector(x)), collapse = " "))) }
  }
  l <- paste0("CALL ", fn, a)
  warns <- character(0)
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(conditionMessage(e), class = "fixture_error")),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  one <- function(s) gsub("\n", "\\\\n", s)
  if (length(warns)) l <- c(l, paste0("OUT WARNING ", one(warns)))
  if (inherits(val, "fixture_error")) l <- c(l, paste0("OUT ERROR ", one(unclass(val))))
  else if (is.list(val)) for (nm in names(val)) l <- c(l, if (is.null(val[[nm]])) paste("OUT", nm, "NULL") else paste("OUT", out_line(nm, val[[nm]])))
  else l <- c(l, paste("OUT", out_line("value", val)))
  if (!is.null(.last_in) && identical(.last_in, ins)) {
    .blocks[[length(.blocks)]] <<- c(.blocks[[length(.blocks)]], l)
  } else {
    .id <<- .id + 1L
    .blocks[[length(.blocks) + 1L]] <<- c(paste("CASE", .id), ins, l)
    .last_in <<- ins
  }
  invisible(NULL)
}
# an input that both sides generate: G("wide", 7, 1000) is listed in `inputs`, g(...) is its value
G <- function(kind, seed, n) list(kind = kind, seed = seed, n = n)
g <- function(s) gen(s$kind, s$seed, s$n)

finish <- function(name, budget = 300000) {
  dir <- Sys.getenv("FIXTURE_OUT", ".")
  path <- file.path(dir, paste0(name, ".txt"))
  size <- vapply(.blocks, function(b) sum(nchar(b, "bytes") + 1), 0)
  keep <- rep(TRUE, length(.blocks)); k <- 1
  # a fixed pseudo-random choice, so that the cases kept do not follow the loops that made them
  u <- lehmer(20261201, length(.blocks)) / 2147483647
  if (!FULL) while (sum(size[keep]) > budget) { k <- k + 1; keep <- u < 1 / k }
  writeLines(c(paste("THIN", if (FULL) "999999999" else THIN_LIMIT, THIN_STRIDE), unlist(.blocks[keep])), path)
  cat(name, ":", sum(keep), "of", length(.blocks), "cases (one in", k, "),", sum(vapply(.blocks[keep], function(b) sum(startsWith(b, "CALL ")), 0)), "calls,", file.size(path), "bytes\n")
  # a script may write several fixtures one after the other
  .blocks <<- list(); .last_in <<- NULL
}
