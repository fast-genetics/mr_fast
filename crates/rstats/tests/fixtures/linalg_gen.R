# Fixture of the linear algebra routines: %*%, crossprod, t, diag, solve, eigen of 1 x 1.
# Rscript linalg_gen.R   (writes linalg_prod.txt and linalg_solve.txt)
source("stats_lib.R")
M <- function(kind, seed, nr, nc) matrix(gen(kind, seed, nr * nc), nr, nc)
seed <- 100

# ---- %*% and crossprod: BLAS paths (finite operands)
for (d in list(c(1,1,1), c(1,5,1), c(5,1,1), c(1,4,3), c(3,4,1), c(2,2,2), c(3,5,4), c(7,3,6), c(12,12,12), c(40,17,23), c(1,1,6), c(6,1,6))) {
  for (kind in c("sym", "wide", "mid")) {
    seed <- seed + 1
    x <- M(kind, seed, d[1], d[2]); y <- M(kind, seed + 500, d[2], d[3])
    if (kind == "wide") { x <- x * 2^-200; y <- y * 2^-200 }
    case("matprod", inputs = list(x = x, y = y), expr = x %*% y)
    y2 <- M(kind, seed + 900, d[1], d[3]); if (kind == "wide") y2 <- y2 * 2^-200
    case("crossprod", inputs = list(x = x, y = y2), expr = crossprod(x, y2))
    case("crossprod1", inputs = list(x = x), expr = crossprod(x))
    case("t", inputs = list(x = x), expr = t(x))
    case("diag", inputs = list(x = x), expr = diag(x))
  }
}
# zeros and signed zeros, zero rows
x <- matrix(c(0, -0, 1, -1, 0, 0, -0, 2, 3), 3, 3); y <- matrix(c(-0, 0, -0, 1, -1, 0), 3, 2)
case("matprod", inputs = list(x = x, y = y), expr = x %*% y)
case("crossprod", inputs = list(x = x, y = y), expr = crossprod(x, y))
case("crossprod1", inputs = list(x = x), expr = crossprod(x))
case("matprod", inputs = list(x = matrix(c(-0, -0), 1, 2), y = matrix(c(0, 5), 2, 1)), expr = matrix(c(-0, -0), 1, 2) %*% matrix(c(0, 5), 2, 1))
case("matprod", inputs = list(x = matrix(c(-0, -0), 2, 1), y = matrix(c(-0, 5), 1, 2)), expr = matrix(c(-0, -0), 2, 1) %*% matrix(c(-0, 5), 1, 2))
# NaN, NA, Inf: the plain loop
for (bad in list(NA_real_, NaN, Inf, -Inf, c(NA, NaN), c(NaN, NA), c(Inf, -Inf))) {
  for (d in list(c(1,3,1), c(3,3,3), c(4,2,5), c(1,1,1))) {
    seed <- seed + 1
    x <- M("sym", seed, d[1], d[2]); y <- M("sym", seed + 500, d[2], d[3])
    x[1] <- bad[1]; if (length(bad) > 1) y[length(y)] <- bad[2]
    case("matprod", inputs = list(x = x, y = y), expr = x %*% y)
    case("matprod", inputs = list(x = t(y), y = t(x)), expr = t(y) %*% t(x))
    y2 <- M("sym", seed + 900, d[1], d[3]); if (length(bad) > 1) y2[1] <- bad[2]
    case("crossprod", inputs = list(x = x, y = y2), expr = crossprod(x, y2))
    case("crossprod1", inputs = list(x = x), expr = crossprod(x))
  }
}
# two large finite numbers next to each other: R takes the plain loop although nothing is infinite
x <- matrix(c(1e308, 1e308, 1, 2), 2, 2); y <- matrix(c(1e-10, 2e-10, 3, 4), 2, 2)
case("matprod", inputs = list(x = x, y = y), expr = x %*% y)
case("crossprod1", inputs = list(x = x), expr = crossprod(x))
case("matprod", inputs = list(x = y, y = x), expr = y %*% x)
# overflow inside the BLAS
x <- matrix(c(1e200, 1, -1e200, 1), 2, 2); y <- matrix(c(1e200, 1e200, 1, 1e200), 2, 2)
case("matprod", inputs = list(x = x, y = y), expr = x %*% y)
case("crossprod", inputs = list(x = x, y = y), expr = crossprod(x, y))
case("crossprod1", inputs = list(x = x), expr = crossprod(x))
# not conformable
case("matprod", inputs = list(x = matrix(1, 2, 3), y = matrix(1, 2, 3)), expr = matrix(1, 2, 3) %*% matrix(1, 2, 3))
case("crossprod", inputs = list(x = matrix(1, 2, 3), y = matrix(1, 3, 3)), expr = crossprod(matrix(1, 2, 3), matrix(1, 3, 3)))

finish("linalg_prod")

# ---- solve
hilbert <- function(n) outer(1:n, 1:n, function(i, j) 1 / (i + j - 1))
slv <- function(a, b = NULL) {
  if (is.null(b)) case("solve1", inputs = list(a = a), expr = solve(a))
  else case("solve", inputs = list(a = a, b = b), expr = solve(a, b))
}
for (n in 1:12) {
  for (kind in c("sym", "bell", "mid", "ties")) {
    seed <- seed + 1
    a <- M(kind, seed, n, n)
    slv(a); slv(a, M("sym", seed + 77, n, 1)); slv(a, M("mid", seed + 78, n, 3))
  }
  seed <- seed + 1
  a <- M("wide", seed, n, n) * 2^-300; slv(a); slv(a, M("sym", seed + 77, n, 2))
  h <- hilbert(n); slv(h); slv(h, M("sym", seed, n, 1))
  slv(h %*% h); slv(h * 2^-600); slv(h * 2^600, M("wide", seed, n, 2) * 2^-400)
  # symmetric positive definite, as a hessian is
  x <- M("bell", seed + 5, n + 3, n); slv(crossprod(x)); slv(crossprod(x) * 2^40)
  # graded: columns of very different scales
  s <- 2^(seq(-30, 30, length.out = n) %/% 1); slv(t(t(M("sym", seed + 6, n, n)) * s)); slv(M("sym", seed + 6, n, n) * s, M("sym", seed + 9, n, 2))
  # exactly singular: a zero column, two equal rows, a zero matrix
  a <- M("sym", seed + 7, n, n); a[, n] <- 0; slv(a)
  a <- M("sym", seed + 7, n, n); a[, 1] <- 0; slv(a, M("sym", seed, n, 1))
  if (n > 1) { a <- M("ties", seed + 8, n, n); a[n, ] <- a[1, ]; slv(a); a[, 2] <- a[, 1]; slv(a) }
  slv(matrix(0, n, n))
  # nearly singular
  a <- M("sym", seed + 10, n, n); if (n > 1) { a[, n] <- a[, 1] * (1 + 2^-40) ; slv(a); a[, n] <- a[, 1] + 2^-52 * M("sym", seed + 11, n, 1); slv(a) }
  # triangular, diagonal, permutation
  a <- M("sym", seed + 12, n, n); a[lower.tri(a)] <- 0; slv(a)
  a <- M("sym", seed + 12, n, n); a[upper.tri(a)] <- 0; slv(a, M("sym", seed + 13, n, 2))
  slv(diag(gen("mid", seed + 14, n), n)); slv(diag(n)[, n:1, drop = FALSE]); slv(diag(n)[c(seq_len(n)[-1], 1), , drop = FALSE])
  # pivots below the safe minimum, and subnormal matrices
  a <- M("sym", seed + 15, n, n) * 2^-1040; slv(a); slv(a, M("sym", seed + 16, n, 1) * 2^-1040)
  a <- M("sym", seed + 15, n, n); a[, 1] <- a[, 1] * 2^-1060; slv(a)
  # NaN, NA, Inf in a or in b
  for (bad in list(NA_real_, NaN, Inf, -Inf)) {
    a <- M("sym", seed + 17, n, n); a[(seed %% (n * n)) + 1] <- bad; slv(a); slv(a, M("sym", seed + 18, n, 1))
    a <- M("sym", seed + 17, n, n); b <- M("sym", seed + 18, n, 2); b[n] <- bad; slv(a, b)
  }
  # zeros and signed zeros in b, sparse a
  a <- M("ties", seed + 19, n, n); a[a < 0.75] <- 0; diag(a) <- 1 + diag(a); b <- M("ties", seed + 20, n, 3); b[b < 1] <- 0; b[1] <- -0
  slv(a, b); slv(-a, b); slv(a)
  # huge entries: the 1-norm overflows, or the factorisation does
  a <- M("sym", seed + 21, n, n) * 2^1023; slv(a); slv(a, M("sym", seed + 22, n, 1))
  a <- M("sym", seed + 21, n, n) * 2^1000; slv(a)
  a <- M("sym", seed + 21, n, n); a[1, ] <- a[1, ] * 2^1010; slv(a); a[, 1] <- a[, 1] * 2^-1010; slv(a)
  a <- M("sym", seed + 23, n, n); a[n, n] <- 2^1023; a[1, 1] <- 2^-1022; slv(a)
}
# the blocked factorisation (more than 64 columns), and larger ill-conditioned systems
for (n in c(63, 64, 65, 70, 100, 129, 200)) {
  seed <- seed + 1
  A <- G("bell", seed, n * n); B <- G("sym", seed + 1, n * 2)
  case("solve", inputs = list(a = A, b = B), n = n, expr = solve(matrix(g(A), n, n), matrix(g(B), n, 2)))
  case("solve1", inputs = list(a = A), n = n, expr = solve(matrix(g(A), n, n)))
  A <- G("mid", seed + 2, n * n)
  case("solve1", inputs = list(a = A), n = n, expr = solve(matrix(g(A), n, n)))
  A <- G("ties", seed + 3, n * n)
  case("solve1", inputs = list(a = A), n = n, expr = solve(matrix(g(A), n, n)))
  A <- G("wide", seed + 4, n * n)
  case("solve1", inputs = list(a = A), n = n, scale = 1, expr = solve(matrix(g(A), n, n) * 2^-300))
}
for (n in c(13, 20, 30)) { h <- hilbert(n); slv(h); slv(h + diag(2^-30, n)); slv(h + diag(2^-45, n), M("sym", n, n, 1)) }
# dimension errors
case("solve", inputs = list(a = matrix(1, 2, 3), b = matrix(1, 2, 1)), expr = solve(matrix(1, 2, 3), matrix(1, 2, 1)))
case("solve", inputs = list(a = matrix(c(1, 2, 3, 5), 2, 2), b = matrix(1, 3, 1)), expr = solve(matrix(c(1, 2, 3, 5), 2, 2), matrix(1, 3, 1)))
case("solve1", inputs = list(a = matrix(1, 3, 2)), expr = solve(matrix(1, 3, 2)))
# tolerance other than the default
h <- hilbert(10)
case("solve1", inputs = list(a = h), tol = sprintf("%a", 0), expr = solve(h, tol = 0))
case("solve1", inputs = list(a = h), tol = sprintf("%a", 1e-10), expr = solve(h, tol = 1e-10))
h <- hilbert(14); case("solve1", inputs = list(a = h), tol = sprintf("%a", 0), expr = solve(h, tol = 0))

# ---- eigen of a 1 x 1 matrix, as MR-PRESSO calls it with one exposure
for (v in c(3.5, -2.25, 0, 1e-300, 1e300, -0, NA, NaN, Inf)) {
  a <- matrix(v, 1, 1)
  case("eigen1", inputs = list(a = a), expr = { e <- eigen(a); list(values = e$values, vectors = e$vectors) })
}
finish("linalg_solve")
