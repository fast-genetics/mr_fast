# Fixture of lm, summary.lm and predict.lm.
# Rscript stats_gen_lm.R   (writes stats_lm_1.txt, stats_lm_2.txt and stats_lm_3.txt)
source("stats_lib.R")
fit_of <- function(X, y, w, int) {
  if (int) { if (is.null(w)) lm(y ~ X) else lm(y ~ X, weights = w) }
  else { if (is.null(w)) lm(y ~ 0 + X) else lm(y ~ 0 + X, weights = w) }
}
lm_out <- function(m) list(coefficients = unname(coef(m)), residuals = unname(resid(m)), fitted = unname(fitted(m)),
  effects = if (is.null(m$effects)) NULL else unname(m$effects), weights = m$weights, rank = m$rank, df.residual = m$df.residual,
  qr = if (is.null(m$qr)) NULL else unname(m$qr$qr), qraux = m$qr$qraux, pivot = m$qr$pivot, na.action = if (is.null(m$na.action)) NULL else as.integer(m$na.action))
sum_out <- function(s) list(residuals = unname(s$residuals), coefficients = unname(s$coefficients[, 1:3, drop = FALSE]),
  rows = match(rownames(s$coefficients), names(s$aliased)), aliased = unname(s$aliased), sigma = s$sigma, df = s$df,
  r.squared = s$r.squared, adj.r.squared = s$adj.r.squared, fstatistic = if (is.null(s$fstatistic)) NULL else unname(s$fstatistic),
  cov.unscaled = unname(s$cov.unscaled), weights = s$weights)
# X: a matrix, or a generator spec with p columns; y, w: vectors or generator specs
lmcase <- function(X, y, w = NULL, int = TRUE, p = NULL, newX = NULL) {
  inp <- list(x = X, y = y); if (!is.null(w)) inp$w <- w
  if (!is.null(newX)) inp$newx <- newX
  Xv <- if (is.list(X) && !is.null(X$kind)) matrix(g(X), ncol = p) else X
  if (is.list(newX)) newX <- matrix(g(newX), ncol = p)
  yv <- if (is.list(y)) g(y) else y
  wv <- if (is.list(w)) g(w) else w
  a <- list(intercept = int); if (!is.null(p)) a$p <- p
  do.call(case, c(list("lm"), a, list(inputs = inp, expr = quote(lm_out(fit_of(Xv, yv, wv, int))))), envir = environment())
  do.call(case, c(list("summary"), a, list(inputs = inp, expr = quote(sum_out(summary(fit_of(Xv, yv, wv, int)))))), envir = environment())
  if (!is.null(newX)) {
    do.call(case, c(list("predict"), a, list(inputs = inp, expr = quote({ pr <- predict(fit_of(Xv, yv, wv, int), newdata = list(X = newX))
      list(fit = as.vector(unname(pr)), nonestim = if (is.null(attr(pr, "non-estim"))) NULL else as.integer(attr(pr, "non-estim"))) }))), envir = environment())
  }
}
M <- function(kind, seed, n, p) matrix(gen(kind, seed, n * p), n, p)
seed <- 500
wkinds <- list(none = function(n, s) NULL,
               pos = function(n, s) gen("pos", s, n),
               wide = function(n, s) gen("wwide", s, n),                    # 1e-12 to 1e12
               zeros = function(n, s) gen("wzero", s, n))
wspec <- c(none = NA, pos = "pos", wide = "wwide", zeros = "wzero")
# ---- full rank, 1 to 6 regressors, with and without intercept, every kind of weights
# (the inputs are generated on both sides, which keeps the fixture small)
for (p in 1:6) for (n in c(p, p + 1, p + 2, 2 * p + 3, 25, 60)) for (int in c(TRUE, FALSE)) for (wk in names(wkinds)) for (kind in c("bell", "mid")) {
  seed <- seed + 1
  lmcase(G(kind, seed, n * p), G("bell", seed + 11, n), if (wk == "none") NULL else G(wspec[[wk]], seed + 12, n), int, p = p, newX = G(kind, seed + 13, 3 * p))
}
# ---- large n (inputs generated on both sides)
for (n in c(1000, 10007)) for (p in c(1, 2, 3, 6)) for (int in c(TRUE, FALSE)) {
  seed <- seed + 1
  lmcase(G("bell", seed, n * p), G("sym", seed + 1, n), NULL, int, p = p)
  lmcase(G("mid", seed + 2, n * p), G("bell", seed + 3, n), G("pos", seed + 4, n), int, p = p)
  lmcase(G("ties", seed + 5, n * p), G("ties", seed + 6, n), G("ties", seed + 7, n), int, p = p)   # ties, and weights with zeros
}
finish("stats_lm_1")

# ---- rank deficient designs
for (n in c(3, 4, 7, 20)) for (int in c(TRUE, FALSE)) for (wk in c("none", "wide", "zeros")) {
  seed <- seed + 1
  y <- gen("bell", seed, n); w <- wkinds[[wk]](n, seed + 1); X <- M("bell", seed + 2, n, 3); nx <- M("bell", seed + 3, 2, 3)
  X1 <- X; X1[, 2] <- X1[, 1]; lmcase(X1, y, w, int, newX = nx)                      # two equal columns
  X2 <- X; X2[, 3] <- X2[, 1] + X2[, 2]; lmcase(X2, y, w, int, newX = nx)            # a sum of two
  X3 <- X; X3[, 1] <- 2.5; lmcase(X3, y, w, int, newX = nx)                          # a constant column
  X4 <- X; X4[, 2] <- 0; lmcase(X4, y, w, int, newX = nx)                            # a zero column
  X5 <- X; X5[, 1] <- X5[, 2] * 3; X5[, 3] <- X5[, 2] / 7; lmcase(X5, y, w, int, newX = nx)   # rank 1
  X6 <- X; X6[, 2] <- X6[, 1] * (1 + 2^-30); lmcase(X6, y, w, int, newX = nx)        # nearly collinear, below the tolerance
  X7 <- X; X7[, 2] <- X7[, 1] * (1 + 2^-10); lmcase(X7, y, w, int, newX = nx)        # nearly collinear, above it
  X8 <- X; X8[] <- 0; lmcase(X8, y, w, int, newX = nx)                               # all zero
  lmcase(X[, c(1, 1, 2, 2, 3, 3)], y, w, int, newX = nx[, c(1, 1, 2, 2, 3, 3)])
  lmcase(cbind(X, X %*% c(1, -1, 2)), y, w, int, newX = cbind(nx, nx %*% c(1, -1, 2)))
}
# more regressors than rows, one row, one regressor special cases
for (int in c(TRUE, FALSE)) for (wk in c("none", "pos")) {
  seed <- seed + 1
  for (d in list(c(1, 1), c(1, 2), c(2, 3), c(2, 5), c(3, 6), c(1, 4))) {
    lmcase(M("bell", seed, d[1], d[2]), gen("bell", seed + 1, d[1]), wkinds[[wk]](d[1], seed + 2), int, newX = M("sym", seed + 3, 2, d[2]))
  }
  lmcase(matrix(0, 4, 1), gen("bell", seed, 4), wkinds[[wk]](4, seed + 2), int, newX = matrix(c(0, 1.5), 2, 1))
  lmcase(matrix(c(1, 1, 1, 1), 4, 1), gen("bell", seed, 4), wkinds[[wk]](4, seed + 2), int, newX = matrix(c(0, 1.5), 2, 1))
  lmcase(matrix(c(1, 2, 3, 4), 4, 1), rep(0, 4), wkinds[[wk]](4, seed + 2), int)                      # y = 0
  lmcase(matrix(c(1, 2, 3, 4), 4, 1), rep(2, 4), wkinds[[wk]](4, seed + 2), int)                      # y constant
  lmcase(matrix(c(1, 2, 3, 4), 4, 1), c(3, 5, 7, 9), wkinds[[wk]](4, seed + 2), int)                  # an exact line
  lmcase(matrix(c(1, 2, 3, 4), 4, 1), c(2, 4, 6, 8), wkinds[[wk]](4, seed + 2), int)                  # an exact line through 0
  lmcase(matrix(c(1, 2, 3, 4) / 7, 4, 1), c(1, 2, 3, 4) / 7 * 1.1 + 0.3, wkinds[[wk]](4, seed + 2), int)   # nearly exact
  lmcase(M("wide", seed, 12, 2) * 2^-400, gen("wide", seed + 1, 12) * 2^-400, wkinds[[wk]](12, seed + 2), int)   # huge range of scales
  lmcase(M("bell", seed, 12, 2) * 2^-520, gen("bell", seed + 1, 12) * 2^-520, wkinds[[wk]](12, seed + 2), int)   # tiny numbers
  lmcase(M("bell", seed, 12, 2) * 2^500, gen("bell", seed + 1, 12) * 2^500, wkinds[[wk]](12, seed + 2), int)     # large numbers
  lmcase(M("bell", seed, 12, 2) * 2^600, gen("bell", seed + 1, 12), wkinds[[wk]](12, seed + 2), int)
}
finish("stats_lm_2")

# ---- missing values: rows are dropped
for (n in c(6, 15)) for (int in c(TRUE, FALSE)) {
  seed <- seed + 1
  X <- M("bell", seed, n, 2); y <- gen("bell", seed + 1, n); w <- gen("pos", seed + 2, n); nx <- M("bell", seed + 3, 2, 2)
  y1 <- y; y1[2] <- NA; lmcase(X, y1, NULL, int, newX = nx); lmcase(X, y1, w, int)
  X1 <- X; X1[3, 2] <- NaN; X1[1, 1] <- NA; lmcase(X1, y, NULL, int); lmcase(X1, y1, w, int)
  w1 <- w; w1[n] <- NA; w1[4] <- 0; lmcase(X, y, w1, int); lmcase(X1, y1, w1, int)
  nx1 <- nx; nx1[1, 2] <- NA; lmcase(X, y, w, int, newX = nx1)
  y2 <- y; y2[] <- NA; lmcase(X, y2, NULL, int); lmcase(X, y2, w, int)                 # nothing left
  y3 <- y; y3[-(1:2)] <- NA; lmcase(X, y3, NULL, int); lmcase(X, y3, w, int)           # two rows left
}
# ---- what stops lm
for (int in c(TRUE, FALSE)) {
  seed <- seed + 1
  X <- M("bell", seed, 8, 2); y <- gen("bell", seed + 1, 8); w <- gen("pos", seed + 2, 8); nx <- M("bell", seed + 3, 2, 2)
  X1 <- X; X1[2, 1] <- Inf; lmcase(X1, y, NULL, int); lmcase(X1, y, w, int)
  y1 <- y; y1[5] <- -Inf; lmcase(X, y1, NULL, int); lmcase(X, y1, w, int)
  w1 <- w; w1[3] <- -1; lmcase(X, y, w1, int)
  w2 <- w; w2[3] <- Inf; lmcase(X, y, w2, int)
  w3 <- w; w3[] <- 0; lmcase(X, y, w3, int, newX = nx)                                 # all weights zero
  w4 <- w; w4[-1] <- 0; lmcase(X, y, w4, int, newX = nx)                               # one weight left
  w5 <- w; w5[c(1, 2)] <- 2^1000; lmcase(X, y, w5, int)                                # weights so large that x * sqrt(w) is still finite
  lmcase(X * 2^1000, y, w5, int)                                                       # and not
  lmcase(X, y, w * 2^-1040, int)                                                       # subnormal weights
  X2 <- X; X2[1, 1] <- Inf; w6 <- w; w6[1] <- 0; lmcase(X2, y, w6, int, newX = nx)     # Inf in a row of weight zero
}
# ---- the regressions of the MR methods: Egger (intercept, weights 1/se^2) and IVW (no intercept)
for (n in c(2, 3, 4, 5, 10, 50, 200, 1000)) for (r in 1:3) {
  if (n >= 200 && r > 1) next                      # the inputs are written in full
  seed <- seed + 1
  bx <- abs(gen("bell", seed, n)) / 10 + 0.01; se <- gen("pos", seed + 1, n) / 50; by <- 0.4 * bx + gen("bell", seed + 2, n) * se
  X <- matrix(bx, n, 1)
  lmcase(X, by, 1 / se^2, TRUE, newX = matrix(bx[1:2], 2, 1)); lmcase(X, by, 1 / se^2, FALSE, newX = matrix(bx[1], 1, 1)); lmcase(X, by, NULL, FALSE)
  # MR-GRIP
  lmcase(matrix(bx^2, n, 1), by * bx, 1 / (bx^2 * se^2), TRUE)
}
finish("stats_lm_3")
