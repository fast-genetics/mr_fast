# Makes the fixtures nmath_<function>.tsv: arguments chosen to reach every branch of R's C code,
# and what R 4.3.3 returns for them. Every double is written as its 64 bits in hexadecimal,
# logical arguments as T or F; the last column is the result.
#
#   Rscript make_nmath_fixtures.R <output directory> [scale]
#
# scale 1 (the default) gives the files kept in the repository, a few thousand lines each.
# The port was verified with scale 40 as well (the same generators, forty times the cases).
args <- commandArgs(TRUE)
out <- if (length(args) >= 1) args[1] else "."
scale <- if (length(args) >= 2) as.numeric(args[2]) else 1
set.seed(20261201)
N <- function(n) ceiling(n * scale)

bits <- function(x) {
  m <- matrix(as.character(writeBin(as.double(x), raw(), endian = "big")), nrow = 8)
  do.call(paste0, lapply(1:8, function(i) m[i, ]))
}
emit <- function(name, d, res) {
  cols <- lapply(d, function(v) if (is.logical(v)) ifelse(v, "T", "F") else bits(v))
  lines <- do.call(paste, c(cols, list(bits(res), sep = "\t")))
  lines <- unique(lines)
  writeLines(lines, file.path(out, paste0("nmath_", name, ".tsv")))
  cat(sprintf("%-10s %7d lines, %d NaN/NA results\n", name, length(lines), sum(is.na(res))))
}
sp <- c(NA, NaN, Inf, -Inf, 0, -0)                       # the special values
lu <- function(n, lo, hi) 10^runif(n, lo, hi)             # log-uniform
pm <- function(x) x * sample(c(-1, 1), length(x), TRUE)
near <- function(v) as.vector(outer(v, 1 + c(-4, -2, -1, 0, 1, 2, 4) * 2^-52))   # a value and its neighbours
tf <- function(n) sample(c(TRUE, FALSE), n, TRUE)
pick <- function(v, n) v[sample.int(length(v), n, TRUE)]
# n rows: each column drawn independently from its pool
draw <- function(.k, ...) as.data.frame(lapply(list(...), function(v) pick(v, .k)), stringsAsFactors = FALSE)
# every combination of a few values (for the special values)
cross <- function(...) expand.grid(..., KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
q <- function(expr) suppressWarnings(expr)
L <- c(TRUE, FALSE)
# R uses only the first element of lower.tail and of log.p, so a table with these as columns is
# computed in up to four calls, each with scalar flags
byf <- function(d, f) {
  res <- numeric(nrow(d))
  lw <- if (is.null(d$lower)) rep(TRUE, nrow(d)) else d$lower
  for (a in L) for (b in L) {
    i <- which(lw == a & d$log == b)
    if (length(i)) res[i] <- q(f(d[i, , drop = FALSE], a, b))
  }
  res
}
# every combination of the special values and three ordinary ones in the numeric arguments,
# with flags at random, is added to the table of each function
spv <- c(sp, 0.5, 1, 3)
spx <- function(d) {
  num <- names(d)[!vapply(d, is.logical, TRUE)]
  e <- do.call(cross, setNames(rep(list(spv), length(num)), num))
  for (f in setdiff(names(d), num)) e[[f]] <- tf(nrow(e))
  rbind(d, e[names(d)])
}
emitf <- function(name, d, f) { d <- spx(d); emit(name, d, byf(d, f)) }
prob <- function(n) c(runif(n), lu(n, -320, 0), 1 - lu(n, -17, 0), near(c(0.5, 0.075, 0.925, exp(-25), 1e-100, 1 - 1e-14)), 0, 1)
logprob <- function(n) -c(lu(n, -20, 20), lu(n, -3, 3), near(c(log(2), 25, 729, 3025, 11881, 705600, 1.296e9, 4.096e17)))

## pnorm, dnorm, qnorm
xs <- c(pm(near(c(0.67448975, sqrt(32), 37.5193, 8.2924, 5, 38.58601, 2^-53, 1e170))), rnorm(N(150)), runif(N(200), -40, 40),
        pm(lu(N(120), -320, 308)), pm(lu(N(80), -1, 2)), 1:40 + 0.5, sp)
d <- rbind(cross(x = xs, mean = 0, sd = 1, lower = L, log = L),
           draw(N(200), x = xs, mean = c(0, 1, -3.7, sp, rnorm(50, 0, 10)), sd = c(1, 0, -1, sp, lu(50, -3, 3)), lower = L, log = L))
emitf("pnorm", d, function(s, lower, log) pnorm(s$x, s$mean, s$sd, lower, log))
d <- rbind(cross(x = xs, mean = 0, sd = 1, log = L),
           draw(N(600), x = xs, mean = c(0, 1, -3.7, sp, rnorm(50, 0, 10)), sd = c(1, 0, -1, sp, lu(50, -3, 3)), log = L))
emitf("dnorm", d, function(s, lower, log) dnorm(s$x, s$mean, s$sd, log))
ps <- c(prob(N(220)), sp, -0.1, 1.1)
d <- rbind(cross(p = ps, mean = 0, sd = 1, lower = L, log = FALSE),
           cross(p = c(logprob(N(220)), sp, 0.5), mean = 0, sd = 1, lower = L, log = TRUE),
           draw(N(300), p = ps, mean = c(0, 1, sp, rnorm(20, 0, 10)), sd = c(1, 0, -1, sp, lu(20, -3, 3)), lower = L, log = FALSE))
emitf("qnorm", d, function(s, lower, log) qnorm(s$p, s$mean, s$sd, lower, log))

## pt
xs <- c(rnorm(N(200)), pm(lu(N(300), -3, 3)), pm(lu(N(200), -300, 300)), pm(lu(N(100), 40, 160)), sp, 1, -1)
dfs <- c(1:30, 50, 100, 1000, 1e4, 1e5, 1e6, 0.5, 1.5, 2.5, lu(N(100), -5, 7), runif(N(100), 0, 200), 1e10, 1e300, sp, -1, near(c(8, 40, 100)))
d <- rbind(draw(N(3300), x = xs, df = dfs, lower = L, log = L),
           within(draw(N(300), x = 1, df = dfs, lower = L, log = L), x <- pm(sqrt(abs(df)) * (1 + rnorm(length(df), 0, 1e-3)))))
emitf("pt", d, function(s, lower, log) pt(s$x, s$df, lower.tail = lower, log.p = log))

## pchisq, pgamma, dgamma
dfs <- c(1:40, 100, 1000, 1e5, 1e6, lu(N(150), -10, 8), runif(N(100), 0, 150), 0.5, 1.5, sp, -1, near(c(1, 2)))
xs <- c(lu(N(300), -320, 10), lu(N(300), -2, 3), runif(N(200), 0, 200), lu(N(30), 70, 300), sp, -1, near(1))
d <- rbind(draw(N(2500), x = xs, df = dfs, lower = L, log = L),
           within(draw(N(1000), x = 1, df = dfs, lower = L, log = L), x <- abs(df) * pick(c(1, 1 + rnorm(50, 0, 0.05), 1 + rnorm(50, 0, 0.5), 0.8, 1.25), length(df))))
emitf("pchisq", d, function(s, lower, log) pchisq(s$x, s$df, lower.tail = lower, log.p = log))
shs <- c(dfs / 2, lu(N(50), -12, -8), 1e-11)
d <- rbind(draw(N(2000), x = xs, shape = shs, scale = c(1, 1, 1, 2, 0.5, lu(20, -3, 3), sp, -1), lower = L, log = L),
           within(draw(N(1000), x = 1, shape = shs, scale = 1, lower = L, log = L), x <- abs(shape) * pick(c(1, 1 + rnorm(50, 0, 0.05), 1 + rnorm(50, 0, 0.5)), length(shape))))
emitf("pgamma", d, function(s, lower, log) pgamma(s$x, s$shape, scale = s$scale, lower.tail = lower, log.p = log))
d <- rbind(draw(N(2000), x = xs, shape = c(shs, 1, 1), scale = c(1, 1, 1, 2, 0.5, lu(20, -3, 3), sp, -1), log = L),
           within(draw(N(1000), x = 1, shape = shs, scale = 1, log = L), x <- abs(shape) * pick(c(1, 1 + rnorm(50, 0, 0.05), 1 + rnorm(50, 0, 0.5)), length(shape))))
emitf("dgamma", d, function(s, lower, log) dgamma(s$x, s$shape, scale = s$scale, log = log))

## pbeta: every route of bratio
ab <- c(lu(N(150), -20, 6), lu(N(150), -2, 3), runif(N(100), 0, 3), 1:20, 40, 100, 0.5, 1.5, near(c(1, 8, 15, 40, 100)), 1e-18, sp, -1)
xs <- c(runif(N(200)), lu(N(100), -320, 0), 1 - lu(N(100), -17, 0), near(c(0.1, 0.29, 0.3, 0.375, 0.5, 0.7)), sp, -0.1, 1.1, 1)
d <- draw(N(1700), x = xs, a = ab, b = ab, lower = L, log = L)
big <- draw(N(1000), a = c(lu(100, 0, 6), 41:60, 100, 150, 1e3, 1e5, 1e8), b = c(lu(100, 0, 6), 41:60, 100, 150, 1e3, 1e5, 1e8), lower = L, log = L)
big$x <- pmin(pmax(big$a / (big$a + big$b) * pick(c(1, 1 + rnorm(100, 0, 0.01), 1 + rnorm(100, 0, 0.1), 1 + rnorm(100, 0, 0.5)), nrow(big)), 0), 1)
d <- rbind(d, big[names(d)],
           draw(N(60), x = runif(50, 0.1, 0.29), a = lu(50, -320, -300), b = c(4:15, runif(20, 1, 15)), lower = L, log = L),   # bup, then bgrat on the log scale
           draw(N(40), x = runif(50), a = c(1e308, 1.7e308, 1e200), b = c(1e308, 1.7e308, 1e200), lower = L, log = L),          # a + b overflows
           within(draw(N(100), x = c(runif(50, 0, 0.5), lu(50, -10, 0)), a = 0, b = lu(100, -18, -9), lower = L, log = L), a <- b * 1e-16 * runif(length(b))),  # apser with psi of a tiny b
           within(draw(N(100), x = c(runif(50, 0.5, 1), 1 - lu(50, -10, 0)), a = lu(100, -18, -9), b = 0, lower = L, log = L), b <- a * 1e-16 * runif(length(a))))
emitf("pbeta", d, function(s, lower, log) pbeta(s$x, s$a, s$b, lower.tail = lower, log.p = log))

## pf
dfs <- c(1:20, 50, 100, 1e3, 1e5, 4e5, 4.1e5, 1e7, lu(N(100), -3, 7), 0.5, 2.5, sp, -1)
xs <- c(lu(N(200), -3, 3), lu(N(100), -300, 300), runif(N(100), 0, 5), sp, -1, 1)
d <- draw(N(2900), x = xs, df1 = dfs, df2 = dfs, lower = L, log = L)
emitf("pf", d, function(s, lower, log) pf(s$x, s$df1, s$df2, lower.tail = lower, log.p = log))

## dbinom, pbinom
ns <- c(0:30, 50, 100, 500, 1000, 1e5, 1e9, 2^31, 10.0000000001, 10.5, sp, -1)
ps <- c(runif(N(100)), lu(N(50), -300, 0), 1 - lu(N(50), -17, 0), near(0.1), 0.5, 0.5, 0.5, 0, 1, sp, -0.1, 1.1)
d <- draw(N(2600), x = 0, n = ns, p = ps, log = L)
d$x <- pick(c(0, 1, 0.25, 0.5, 0.75, runif(20), 1.0000000001, 0.3 + 1e-9, -0.1, 1.1, sp), nrow(d))
d$x <- ifelse(is.finite(d$x) & is.finite(d$n) & d$x >= 0 & d$x <= 1 & d$x != 0.3 + 1e-9, round(d$x * d$n), d$x * ifelse(is.finite(d$n), d$n, 1))
d$x[sample.int(nrow(d), 30)] <- c(2.5, 3.0000000001, 7 + 1e-6)
emitf("dbinom", d, function(s, lower, log) dbinom(s$x, s$n, s$p, log))
d2 <- cbind(d[c("x", "n", "p")], lower = tf(nrow(d)), log = d$log)
d2$x[sample.int(nrow(d2), 100)] <- runif(100, -1, 30)
emitf("pbinom", d2, function(s, lower, log) pbinom(s$x, s$n, s$p, lower, log))

## dpois (the integer route of dpois_raw; dgamma above covers the rest)
d <- rbind(draw(N(1500), x = c(0:50, 100, 1e3, 1e5, 1e10, 1e300, 2.5, sp, -1), lambda = c(lu(N(100), -320, 300), lu(N(100), -2, 3), 0:20, sp, -1), log = L),
           draw(N(60), x = 1:5, lambda = lu(100, 304.5, 308.2), log = L), draw(N(60), x = lu(100, 304.5, 308.2), lambda = c(1:5, 0.01), log = L))
emitf("dpois", d, function(s, lower, log) dpois(s$x, s$lambda, log))

## gamma, lgamma, beta, lbeta
xs <- c(pm(lu(N(600), -320, 3)), pm(runif(N(900), 0, 180)), pm(lu(N(200), 2, 308)), -(0:200), (1:400) / 2, -(1:400) / 2 + 0.25,
        near(c(10, 50, 171.61447887182298, 4934720, 1e17, 1e-306, 2.5327372760800758e305, 15, 35, 80, 500)), -near(c(10, 170.5674972726612)), sp)
xs <- c(xs, spv)
emit("gammafn", data.frame(x = xs), q(gamma(xs)))
emit("lgammafn", data.frame(x = xs), q(lgamma(xs)))
ab <- c(lu(N(150), -320, 3), lu(N(150), -3, 3), runif(N(100), 0, 200), 1:30, near(c(10, 171.61447887182298 / 2, 1e-306)), sp, -1)
d <- spx(rbind(draw(N(2700), a = ab, b = ab), draw(N(60), a = c(10, 20, 1e5, 1e300), b = lu(60, 306, 308.2))))
emit("beta", d, q(beta(d$a, d$b)))
emit("lbeta", d, q(lbeta(d$a, d$b)))

## qgamma, qchisq
ps <- c(prob(N(60)), sp, -0.1, 1.1)
lps <- c(-lu(N(100), -20, 5), sp, 0.5)
shs <- c(1:20 / 2, 50, 1e3, 1e6, lu(N(80), -12, 6), 0.16, 0.1, 1e-11, sp, -1)
d <- rbind(draw(N(1700), p = ps, shape = shs, scale = c(1, 1, 1, 2, 0.5, lu(10, -3, 3), sp, -1), lower = L, log = FALSE),
           draw(N(900), p = lps, shape = shs, scale = c(1, 1, 2, lu(5, -3, 3)), lower = L, log = TRUE))
emitf("qgamma", d, function(s, lower, log) qgamma(s$p, s$shape, scale = s$scale, lower.tail = lower, log.p = log))
d <- rbind(draw(N(1700), p = ps, df = shs * 2, lower = L, log = FALSE), draw(N(900), p = lps, df = shs * 2, lower = L, log = TRUE))
emitf("qchisq", d, function(s, lower, log) qchisq(s$p, s$df, lower.tail = lower, log.p = log))

## qbeta, qf
ab <- c(lu(N(60), -8, 5), lu(N(60), -2, 2), 1:10, 0.5, 1.5, 100, 1e4, sp, -1)
d <- rbind(draw(N(1800), p = ps, a = ab, b = ab, lower = L, log = FALSE), draw(N(900), p = lps, a = ab, b = ab, lower = L, log = TRUE))
emitf("qbeta", d, function(s, lower, log) qbeta(s$p, s$a, s$b, lower.tail = lower, log.p = log))
dfs <- c(1, 1, 1, 2:10, 30, 100, 1e3, 1e5, 4e5, 4.1e5, 1e7, lu(N(60), -3, 7), 0.5, 2.5, sp, -1)
d <- rbind(draw(N(1500), p = ps, df1 = dfs, df2 = dfs, lower = L, log = FALSE), draw(N(600), p = lps, df1 = dfs, df2 = dfs, lower = L, log = TRUE),
           # what TwoSampleMR::get_r_from_pn asks: qf(p, 1, n - 1, lower.tail = FALSE)
           data.frame(p = lu(N(700), -320, 0), df1 = 1, df2 = round(lu(N(700), 1, 6.5)) - 1, lower = FALSE, log = FALSE))
emitf("qf", d, function(s, lower, log) qf(s$p, s$df1, s$df2, lower.tail = lower, log.p = log))

## x ^ y (R_pow)
xs <- c(pm(lu(N(100), -5, 5)), pm(lu(N(50), -300, 300)), 0:10, -(1:10), 0.5, 2, 10, sp)
ys <- c(pm(lu(N(100), -3, 3)), -5:5, 0.5, 1 / 3, 2, 3, 1e3, sp)
xs <- c(pm(lu(N(100), -5, 5)), lu(N(100), -5, 5), lu(N(50), -300, 300), 0:10, -(1:10), 0.5, 2, 10, sp)
d <- rbind(draw(N(2800), x = xs, y = ys), cross(x = c(spv, -1, -3, 2, -0.5), y = c(spv, -1, -3, 2, 4, -0.5, 1e300, 5e-324)))
emit("r_pow", d, q(d$x^d$y))

## stats::binom.test (p-value and estimate) and psych::r.test (z and p)
d <- rbind(cross(x = 0:60, n = c(1:60, 100, 137)), draw(N(600), x = 0, n = c(200:400, 1000, 12345, 1e5)), cross(x = c(-1, 0, 3, 5, 2.5, 3 + 1e-9, NA), n = c(0, 5, 4.5, NA)))
d$x <- ifelse(d$n > 137 & !is.na(d$n), round(d$n * pick(c(runif(200), 0.5, 0.5, 0.45, 0.55, 0, 1), nrow(d))), d$x)
d$p <- pick(c(rep(0.5, 12), 0.1, 0.3, 0.75, 0, 1), nrow(d))
d$p[sample.int(nrow(d), 12)] <- c(-0.1, 1.1, NA, NaN)
d <- d[d$n > 137 | is.na(d$x) | is.na(d$n) | d$x <= d$n | runif(nrow(d)) < 0.02, ]
r <- lapply(seq_len(nrow(d)), function(i) tryCatch({ b <- binom.test(d$x[i], d$n[i], d$p[i]); c(b$p.value, b$estimate) }, error = function(e) conditionMessage(e)))
ok <- vapply(r, is.numeric, TRUE)
lines <- paste(bits(d$x), bits(d$n), bits(d$p), ifelse(ok, vapply(r, function(v) if (is.numeric(v)) paste(bits(v), collapse = "\t") else "", ""), paste0("ERROR\t", vapply(r, function(v) as.character(v[1]), ""))), sep = "\t")
writeLines(unique(lines), file.path(out, "nmath_binom_test.tsv")); cat("binom_test", length(unique(lines)), "lines,", sum(!ok), "errors\n")
suppressMessages(library(psych))
d <- data.frame(n = round(lu(N(900), 0.5, 6)), n2 = round(lu(N(900), 0.5, 6)), r12 = c(runif(N(600)), lu(N(300), -8, 0)), r34 = c(lu(N(300), -8, 0), runif(N(600))))
d$r12[1:20] <- c(0, 1, 1, 0.5, -0.3, NA, NaN, 1.5, rep(0.2, 12)); d$r34[1:8] <- c(0, 0, 1, 0.5, 0.3, 0.1, 0.1, 0.1); d$n[9:14] <- c(3, 2, NA, 4, 3, 1e7)
r <- q(t(vapply(seq_len(nrow(d)), function(i) { v <- r.test(n = d$n[i], n2 = d$n2[i], r12 = d$r12[i], r34 = d$r34[i]); c(v$z, v$p) }, c(0, 0))))
r1 <- q(t(vapply(seq_len(nrow(d)), function(i) { v <- r.test(n = d$n[i], r12 = d$r12[i], r34 = d$r34[i], twotailed = FALSE); c(v$z, v$p) }, c(0, 0))))
lines <- c(paste("n2", bits(d$n), bits(d$n2), bits(d$r12), bits(d$r34), bits(r[, 1]), bits(r[, 2]), sep = "\t"),
           paste("one", bits(d$n), bits(d$n), bits(d$r12), bits(d$r34), bits(r1[, 1]), bits(r1[, 2]), sep = "\t"),
           paste("fisherz", bits(d$r12), bits(fisherz(d$r12)), bits(q(fisherz2r(d$r12 * 30 - 15))), sep = "\t"))
writeLines(unique(lines), file.path(out, "nmath_r_test.tsv")); cat("r_test", length(unique(lines)), "lines\n")
