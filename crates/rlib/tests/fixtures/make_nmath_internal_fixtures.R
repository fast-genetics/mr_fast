# Makes nmath_internal.tsv: functions of R's maths library that R code cannot call directly but
# that libR exports (Rmath.h), called through a small C file compiled here with R CMD SHLIB.
# Each line: the name, the arguments (doubles as 64 bits in hexadecimal, integers in decimal)
# and the result or results.
#
#   Rscript make_nmath_internal_fixtures.R <output directory> [scale]
#
# scale 0.5 gives the file kept in the repository; the port was verified with scale 40 as well.
args <- commandArgs(TRUE)
out <- if (length(args) >= 1) args[1] else "."
scale <- if (length(args) >= 2) as.numeric(args[2]) else 1
set.seed(20261202)
N <- function(n) ceiling(n * scale)
src <- '
#include <Rmath.h>
void s_pow_di(double *x, int *n, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = R_pow_di(x[i], n[i]); }
void s_log1pmx(double *x, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = log1pmx(x[i]); }
void s_lgamma1p(double *x, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = lgamma1p(x[i]); }
void s_ls_add(double *x, double *y, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = logspace_add(x[i], y[i]); }
void s_ls_sub(double *x, double *y, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = logspace_sub(x[i], y[i]); }
void s_fmax2(double *x, double *y, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = fmax2(x[i], y[i]); }
void s_fmin2(double *x, double *y, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = fmin2(x[i], y[i]); }
void s_pnorm_both(double *x, int *lg, int *len, double *c, double *cc) { for (int i = 0; i < *len; i++) pnorm_both(x[i], c + i, cc + i, 2, lg[i]); }
void s_dpois_raw(double *x, double *l, int *lg, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = dpois_raw(x[i], l[i], lg[i]); }
void s_dbinom_raw(double *x, double *n, double *p, int *lg, int *len, double *r) { for (int i = 0; i < *len; i++) r[i] = dbinom_raw(x[i], n[i], p[i], 1 - p[i], lg[i]); }
'
dir <- tempfile("shim"); dir.create(dir); writeLines(src, file.path(dir, "shim.c"))
stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", "-o", shQuote(file.path(dir, "shim.so")), shQuote(file.path(dir, "shim.c"))), stdout = FALSE) == 0)
dyn.load(file.path(dir, "shim.so"))
bits <- function(x) {
  m <- matrix(as.character(writeBin(as.double(x), raw(), endian = "big")), nrow = 8)
  do.call(paste0, lapply(1:8, function(i) m[i, ]))
}
lu <- function(n, lo, hi) 10^runif(n, lo, hi)
pm <- function(x) x * sample(c(-1, 1), length(x), TRUE)
pick <- function(v, n) v[sample.int(length(v), n, TRUE)]
sp <- c(NA, NaN, Inf, -Inf, 0, -0)
lines <- character(0)
add <- function(name, ...) lines <<- c(lines, paste(name, ..., sep = "\t"))
# .C must not turn NA into an error or copy it away
C <- function(...) .C(..., NAOK = TRUE)

x <- pick(c(pm(lu(N(300), -3, 3)), pm(lu(N(50), -200, 200)), 0:5, -(1:5), 0.5, 1, sp), N(1500))
n <- pick(c(-30:30, 100, -100, 1000, 2147483647L, -2147483647L), N(1500))
add("pow_di", bits(x), n, bits(C("s_pow_di", x, as.integer(n), length(x), r = double(length(x)))$r))
x <- c(runif(N(300), -1, 2), pm(lu(N(300), -300, 0)), lu(N(100), 0, 300), -1, -0.79149064, 1, 0.01, -0.01, sp)
add("log1pmx", bits(x), bits(C("s_log1pmx", x, length(x), r = double(length(x)))$r))
x <- c(runif(N(300), -1, 3), pm(lu(N(300), -300, 0)), lu(N(100), 0, 300), 0.5, -0.5, sp)
add("lgamma1p", bits(x), bits(C("s_lgamma1p", x, length(x), r = double(length(x)))$r))
x <- pick(c(-lu(N(200), -5, 5), lu(N(50), -5, 3), 0, sp), N(700)); y <- pick(c(-lu(N(200), -5, 5), lu(N(50), -5, 3), 0, sp), N(700))
add("logspace_add", bits(x), bits(y), bits(C("s_ls_add", x, y, length(x), r = double(length(x)))$r))
add("logspace_sub", bits(x), bits(y), bits(C("s_ls_sub", x, y, length(x), r = double(length(x)))$r))
x <- pick(c(rnorm(20), sp), N(400)); y <- pick(c(rnorm(20), sp), N(400))
add("fmax2", bits(x), bits(y), bits(C("s_fmax2", x, y, length(x), r = double(length(x)))$r))
add("fmin2", bits(x), bits(y), bits(C("s_fmin2", x, y, length(x), r = double(length(x)))$r))
x <- c(rnorm(N(300)), runif(N(400), -40, 40), pm(lu(N(200), -300, 300)), sp); lg <- sample(0:1, length(x), TRUE)
r <- C("s_pnorm_both", x, lg, length(x), c = double(length(x)), cc = double(length(x)))
add("pnorm_both", bits(x), lg, bits(r$c), bits(r$cc))
x <- pick(c(lu(N(200), -320, 308), lu(N(200), -2, 3), 0:20, 0.5, 2.5, 0, Inf), N(1500)); l <- pick(c(lu(N(200), -320, 308), lu(N(200), -2, 3), 0:20, 0, Inf), N(1500))
l[1:200] <- x[1:200] * (1 + rnorm(200, 0, 0.01)); lg <- sample(0:1, length(x), TRUE)
add("dpois_raw", bits(x), bits(l), lg, bits(C("s_dpois_raw", x, l, lg, length(x), r = double(length(x)))$r))
n <- pick(c(0:30, 100, 1e4, 1e9, 7.5, 0.3), N(1500)); x <- pmin(n, round(n * pick(c(0, 1, runif(50)), N(1500)))); x[1:100] <- n[1:100] * runif(100)
p <- pick(c(runif(100), lu(50, -300, 0), 0, 1, 0.5), N(1500)); lg <- sample(0:1, length(x), TRUE)
add("dbinom_raw", bits(x), bits(n), bits(p), lg, bits(C("s_dbinom_raw", x, n, p, lg, length(x), r = double(length(x)))$r))
lines <- unique(lines)
writeLines(lines, file.path(out, "nmath_internal.tsv"))
print(table(sub("\t.*", "", lines)))
