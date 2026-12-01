# Fixture of the summaries: sum, mean, cumsum, max, min, range, which.max, which.min, rowSums,
# colSums, rowMeans, colMeans, weighted.mean, var, sd, cov, cor, order, sort, median, mad,
# quantile (type 7), IQR.
# Rscript stats_gen_summary.R   (writes stats_summary_1.txt and stats_summary_2.txt)
source("stats_lib.R")
h <- function(x) sprintf("%a", x)
one <- function(x, big = FALSE) {
  # x is either a generator spec (large inputs) or explicit values
  inp <- list(x = x); v <- if (is.list(x)) g(x) else x
  for (narm in c(FALSE, TRUE)) {
    case("sum", na.rm = narm, inputs = inp, expr = sum(v, na.rm = narm))
    case("mean", na.rm = narm, inputs = inp, expr = mean(v, na.rm = narm))
    case("max", na.rm = narm, inputs = inp, expr = max(v, na.rm = narm))
    case("min", na.rm = narm, inputs = inp, expr = min(v, na.rm = narm))
    case("range", na.rm = narm, inputs = inp, expr = range(v, na.rm = narm))
    case("var", na.rm = narm, inputs = inp, expr = var(v, na.rm = narm))
    case("sd", na.rm = narm, inputs = inp, expr = sd(v, na.rm = narm))
    case("median", na.rm = narm, inputs = inp, expr = median(v, na.rm = narm))
    case("mad", na.rm = narm, inputs = inp, expr = mad(v, na.rm = narm))
    case("quantile", na.rm = narm, inputs = inp, expr = quantile(v, na.rm = narm, names = FALSE))
    case("quantile9", na.rm = narm, inputs = inp, expr = quantile(v, c(0, 0.1, 0.25, 1/3, 0.5, 0.9, 0.99, 1), na.rm = narm, names = FALSE))
    case("quantile21", na.rm = narm, inputs = inp, expr = quantile(v, (0:20) / 20, na.rm = narm, names = FALSE))
    case("IQR", na.rm = narm, inputs = inp, expr = IQR(v, na.rm = narm))
  }
  case("cumsum", inputs = inp, expr = cumsum(v))
  case("which.max", inputs = inp, expr = which.max(v))
  case("which.min", inputs = inp, expr = which.min(v))
  for (dec in c(FALSE, TRUE)) {
    case("order", decreasing = dec, inputs = inp, expr = order(v, decreasing = dec))
    case("sort", decreasing = dec, inputs = inp, expr = sort(v, decreasing = dec))
  }
}
seed <- 0
for (n in c(0, 1, 2, 3, 4, 5, 10, 11, 100, 1000, 10007)) {
  for (kind in c("unif", "sym", "bell", "wide", "mid", "ties", "pos")) {
    seed <- seed + 1
    if (n > 100) one(G(kind, seed, n)) else one(gen(kind, seed, n))
  }
}
# missing values, infinities, signed zeros, overflow
sp <- list(NA_real_, NaN, Inf, -Inf, c(NA, NaN), c(NaN, NA), c(Inf, -Inf), c(Inf, NA), c(-Inf, NaN), c(Inf, Inf))
for (n in c(1, 2, 3, 6, 9, 30)) for (s in sp) for (pos in c("first", "last", "mid")) {
  seed <- seed + 1
  x <- gen("bell", seed, n)
  at <- switch(pos, first = seq_along(s), last = n + 1 - seq_along(s), mid = (n %/% 2) + seq_along(s))
  at <- at[at >= 1 & at <= n]; x[at] <- s[seq_along(at)]
  one(x)
}
one(c(0, -0, 0, 1, -0, -1, 0, -0, 2, -2, -0, 0, 0, -0, 3, -0, 0, -3, 0, 0, -0, -0, 0, 4, -0, 0, -0, -4, 0, -0, 0, 0, -0)); one(rep(c(0, -0, -0, 0, 0), 9)); one(c(rep(c(-0, 0), 30), 1, -1))
one(c(0, -0)); one(c(-0, 0)); one(c(-0, 0, -0, 0, 1, -1)); one(c(1, -0, 0, -1, 0)); one(c(0, -0, 0)); one(c(-0, -0)); one(rep(-0, 5))
one(c(1e308, 1e308)); one(c(1e308, 1e308, -1e308)); one(c(-1e308, -1e308, 3)); one(rep(1.7e308, 7)); one(c(1.7976931348623157e308, 9.9e291)); one(c(1.7976931348623157e308, 1e292))
one(c(1.7976931348623157e308, 1.7976931348623157e308, -1.7976931348623157e308)); one(c(5e-324, 5e-324, 1e-320)); one(c(1e-300, 1e300, -1e300, 1e-300)); one(rep(1e-310, 12)); one(c(1, 1e100, 1, -1e100))
one(rep(3.3, 9)); one(rep(0.1, 10)); one(c(1, 2)); one(c(2, 1)); one(c(1, 1, 2, 2, 3, 3)); one(c(NA_real_, NA)); one(c(NaN, NaN, NaN)); one(rep(NA_real_, 4))
one(c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7) * 3); one(1:20 / 7); one(c(Inf, 1, 2)); one(c(-Inf, Inf, 1)); one(c(Inf, Inf, Inf))

finish("stats_summary_1")

# two vectors: cov, cor with every `use`, weighted.mean
two <- function(x, y) {
  inp <- list(x = x, y = y); vx <- if (is.list(x)) g(x) else x; vy <- if (is.list(y)) g(y) else y
  for (use in c("all.obs", "complete.obs", "pairwise.complete.obs", "everything", "na.or.complete")) {
    case("cov", use = use, inputs = inp, expr = cov(vx, vy, use = use))
    case("cor", use = use, inputs = inp, expr = cor(vx, vy, use = use))
  }
  for (narm in c(FALSE, TRUE)) case("weighted.mean", na.rm = narm, inputs = inp, expr = weighted.mean(vx, vy, na.rm = narm))
  case("weighted.mean", na.rm = FALSE, inputs = list(x = x, y = abs(vy)), expr = weighted.mean(vx, abs(vy)))
}
for (n in c(0, 1, 2, 3, 10, 100, 1000, 10007)) for (kinds in list(c("sym", "bell"), c("wide", "wide"), c("mid", "pos"), c("ties", "ties"), c("unif", "mid"))) {
  seed <- seed + 1
  if (n > 100) two(G(kinds[1], seed, n), G(kinds[2], seed + 99991, n)) else two(gen(kinds[1], seed, n), gen(kinds[2], seed + 99991, n))
}
for (n in c(2, 3, 5, 12)) for (s in sp) for (where in c("x", "y", "both", "apart")) {
  seed <- seed + 1
  x <- gen("bell", seed, n); y <- gen("sym", seed + 5, n)
  if (where %in% c("x", "both")) x[1] <- s[1]
  if (where %in% c("y", "both")) y[1] <- s[length(s)]
  if (where == "apart") { x[1] <- s[1]; y[n] <- s[length(s)] }
  two(x, y)
}
two(rep(1, 5), 1:5 / 3); two(1:5 / 3, rep(2, 5)); two(rep(1, 4), rep(2, 4)); two(c(1, 2, 3), c(2, 4, 6)); two(c(1, 2, 3), c(-2, -4, -6)); two(c(1, 2, 3) / 7, c(1, 2, 3) / 7)
two(c(1, 2, NA, 4), c(NA, 1, 2, 3)); two(c(1, NA), c(NA, 1)); two(c(1, 1, NA, 3), c(2, 5, 7, NA)); two(c(1e200, -1e200, 3), c(1e200, 2, -1e200)); two(c(1e-200, 2e-200, 5e-200), c(3e-200, 1e-200, 4e-200))
two(c(1, 2, 3), c(0, 0, 0)); two(c(1, 2, 3), c(0, 1, -1)); two(c(1, 2, 3), c(NA, 0, 1)); two(c(1, 2, 3, 4), c(1, 0, 0, NaN)); two(c(3, 3, 3, 1), c(1, 2, 3, NA))
case("cov", use = "everything", inputs = list(x = c(1, 2, 3), y = c(1, 2)), expr = cov(c(1, 2, 3), c(1, 2)))
case("weighted.mean", na.rm = FALSE, inputs = list(x = c(1, 2, 3), y = c(1, 2)), expr = weighted.mean(c(1, 2, 3), c(1, 2)))

# matrices: var(x), cor(x), cov(x, y), cor(x, y) with every `use`; rowSums and friends
mat <- function(x, y) {
  uses <- c("all.obs", "complete.obs", "pairwise.complete.obs", "everything", "na.or.complete")
  for (use in uses) {
    case("covm1", use = use, inputs = list(x = x), expr = cov(x, use = use))
    case("corm1", use = use, inputs = list(x = x), expr = cor(x, use = use))
  }
  for (narm in c(FALSE, TRUE)) {
    case("rowSums", na.rm = narm, inputs = list(x = x), expr = rowSums(x, na.rm = narm))
    case("colSums", na.rm = narm, inputs = list(x = x), expr = colSums(x, na.rm = narm))
    case("rowMeans", na.rm = narm, inputs = list(x = x), expr = rowMeans(x, na.rm = narm))
    case("colMeans", na.rm = narm, inputs = list(x = x), expr = colMeans(x, na.rm = narm))
  }
  for (use in uses) {
    case("covm2", use = use, inputs = list(x = x, y = y), expr = cov(x, y, use = use))
    case("corm2", use = use, inputs = list(x = x, y = y), expr = cor(x, y, use = use))
  }
}
for (d in list(c(1, 1, 1), c(2, 2, 1), c(3, 1, 2), c(5, 3, 2), c(10, 4, 4), c(50, 6, 3), c(0, 2, 2), c(4, 0, 1))) for (kind in c("bell", "wide", "ties")) {
  seed <- seed + 1
  x <- matrix(gen(kind, seed, d[1] * d[2]), d[1], d[2]); y <- matrix(gen(kind, seed + 31, d[1] * d[3]), d[1], d[3])
  mat(x, y)
  if (d[1] >= 3 && d[2] >= 1) {
    x2 <- x; x2[2, 1] <- NA; mat(x2, y)
    y2 <- y; y2[d[1], d[3]] <- NaN; mat(x, y2); mat(x2, y2)
    x3 <- x; x3[, d[2]] <- 2.5; mat(x3, y)                      # a constant column
    x4 <- x; x4[1, ] <- NA; mat(x4, y); x4[, 1] <- NA; mat(x4, y)
    x5 <- x; x5[3, d[2]] <- Inf; mat(x5, y)
  }
}
finish("stats_summary_2")
