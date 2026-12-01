# Fixture of density (gaussian kernel), bw.nrd0, fft and approx.
# Rscript stats_gen_density.R   (writes stats_density.txt and stats_fft.txt)
source("stats_lib.R")
h <- function(x) sprintf("%a", x)
dens_out <- function(d) list(x = d$x, y = d$y, bw = d$bw, n = d$n)
# x, w: vectors or generator specs; bw: "nrd0" or a number
dcase <- function(x, bw = "nrd0", w = NULL, n = 512, cut = 3) {
  inp <- list(x = x); if (!is.null(w)) inp$w <- w
  xv <- if (is.list(x)) g(x) else x; wv <- if (is.list(w)) g(w) else w
  a <- list(bw = if (is.character(bw)) bw else h(bw), n = n, cut = h(cut))
  ex <- if (is.null(wv)) quote(dens_out(density(xv, bw = bw, n = n, cut = cut))) else quote(dens_out(density(xv, bw = bw, weights = wv, n = n, cut = cut)))
  do.call(case, c(list("density"), a, list(inputs = inp, expr = ex)), envir = environment())
}
# the bandwidth of the mode estimators of TwoSampleMR (mr_mode.R)
mode_bw <- function(b, phi) { s <- 0.9 * (min(sd(b), mad(b))) / length(b)^(1 / 5); max(0.00000001, s * phi) }
seed <- 900
for (n in c(2, 3, 4, 5, 7, 10, 25, 100, 511, 512, 513, 1000, 5000, 20000)) for (kind in c("bell", "unif", "mid", "ties")) {
  seed <- seed + 1
  x <- if (n > 100) G(kind, seed, n) else gen(kind, seed, n)
  xv <- if (is.list(x)) g(x) else x
  dcase(x)                                                       # the default rule
  for (phi in c(1, 0.5)) dcase(x, mode_bw(xv, phi))              # numeric, as mr_mode.R computes it, no weights
  # weights as in mr_mode.R: standardised inverse variances
  se <- gen("pos", seed + 50, n); wn <- se^-2 / sum(se^-2)
  wspec <- if (n > 100) NULL else wn
  if (n <= 100) {
    for (phi in c(1, 0.75, 0.25)) dcase(x, mode_bw(xv, phi), w = wn)
    dcase(x, "nrd0", w = wn)                                     # warns: bandwidth not using weights
    dcase(x, mode_bw(xv, 1), w = se^-2)                          # weights that do not sum to 1
    dcase(x, mode_bw(xv, 1), w = rep(1 / n, n))                  # equal weights
  } else {
    wg <- G("pos", seed + 50, n)                                 # not standardised: warns, and is a sub-density
    dcase(x, mode_bw(xv, 1), w = wg); dcase(x, "nrd0", w = wg)
  }
}
# other n and cut
for (n in c(1, 2, 100, 511, 513, 600, 1024, 1025, 3000)) { seed <- seed + 1; x <- gen("bell", seed, 40); dcase(x, n = n); dcase(x, 0.3, n = n, w = rep(1 / 40, 40)) }
for (cut in c(0, 1, 2.5, 10)) { seed <- seed + 1; x <- gen("bell", seed, 30); dcase(x, cut = cut); dcase(x, 0.11, cut = cut) }
# bandwidths from tiny to huge, also relative to the size of x
for (bw in c(1e-8, 1e-5, 1e-3, 0.02, 1, 50, 1e6, 1e150, 1e-150, 1e-300, 1e300, 1e307, 2^-1074)) for (sc in c(1, 2^40, 2^-40)) {
  seed <- seed + 1; x <- gen("bell", seed, 12) * sc; dcase(x, bw); dcase(x, bw, w = gen("pos", seed, 12) / sum(gen("pos", seed, 12)))
}
for (sc in c(2^-900, 2^-300, 2^300, 2^900, 2^1020)) { seed <- seed + 1; x <- gen("bell", seed, 15) * sc; dcase(x); dcase(x, 2^-20 * sc); dcase(x + sc * 2^20, 2^-40 * sc) }
# far from zero with a small bandwidth: the grid collapses
for (off in c(1e3, 1e6, 1e9, 1e12, 1e15, -1e10)) { seed <- seed + 1; x <- gen("bell", seed, 9) + off; dcase(x); dcase(x, 1e-8); dcase(x, 1e-4); dcase(x * 1e-8 + off, 1e-8) }
# ties and degenerate samples
dcase(rep(1.5, 2)); dcase(rep(1.5, 10)); dcase(rep(0, 6)); dcase(rep(-2, 3), 0.1); dcase(c(0, 0, 0, 1)); dcase(c(1, 1, 1, 1, 2, 2, 2, 2)); dcase(c(0, 1)); dcase(c(-1, 1), 1e-8)
dcase(c(1, 1, 1, 1, 1, 1, 1, 7)); dcase(c(0, 0)); dcase(c(3, 3, 3), "nrd0", w = c(0.2, 0.3, 0.5)); dcase(c(1, 2, 3), "nrd0", w = c(1, 1, 1) / 3); dcase(c(1, 2, 3), 0.5, w = c(0, 0, 1)); dcase(c(1, 2, 3), 0.5, w = c(0, 0, 0))
# non-finite values, missing values, bad arguments
dcase(c(1, 2, Inf, 4)); dcase(c(1, 2, -Inf, 4), 0.3); dcase(c(1, 2, Inf, 4), 0.3, w = c(0.25, 0.25, 0.25, 0.25)); dcase(c(1, Inf, -Inf, 4, 5), "nrd0", w = c(0.1, 0.2, 0.3, 0.2, 0.2))
dcase(c(Inf, Inf), 1); dcase(c(Inf, 1)); dcase(c(1, NA, 3)); dcase(c(1, NaN, 3), 0.5); dcase(numeric(0)); dcase(numeric(0), 1); dcase(1); dcase(1, 0.5); dcase(5, 0.5, w = 1); dcase(5, 0.5, w = 0.4)
dcase(c(1, 2, 3), 0); dcase(c(1, 2, 3), -1); dcase(c(1, 2, 3), Inf); dcase(c(1, 2, 3), NaN); dcase(c(1, 2, 3), 0.5, w = c(1, 2)); dcase(c(1, 2, 3), 0.5, w = c(0.5, -0.1, 0.6)); dcase(c(1, 2, 3), 0.5, w = c(0.5, NA, 0.5)); dcase(c(1, 2, 3), 0.5, w = c(0.5, Inf, 0.5))
dcase(c(1, 2, 3), 0.5, w = c(0.5, 0.25, 0.25) * (1 + 1e-9)); dcase(c(1, 2, 3), 0.5, w = c(0.5, 0.25, 0.25) * (1 + 1e-7)); dcase(c(1, 2, 3), 0.5, w = c(0.5, 0.25, 0.25) * (1 - 2e-8)); dcase(c(1, 2, 3), 0.5, w = c(1e308, 1e308, 1e308))
dcase(c(1e308, -1e308)); dcase(c(1e308, -1e308), 1); dcase(c(1e308, 1.7e308), 1e305); dcase(c(1.79e308, 1), 1e300); dcase(c(-1.79e308, 1), 1e306)
dcase(c(1e-320, 3e-320, 5e-322)); dcase(c(1e-320, 3e-320, 5e-322), 1e-321); dcase(c(0, 5e-324)); dcase(c(0, 5e-324), 5e-324)

# ---- bw.nrd0
for (n in c(1, 2, 3, 4, 9, 30, 1000)) for (kind in c("bell", "ties", "wide", "mid")) { seed <- seed + 1; x <- gen(kind, seed, n); case("bw.nrd0", inputs = list(x = x), expr = bw.nrd0(x)) }
for (x in list(rep(2, 5), rep(0, 4), c(0, 0, 0, 0, 1), c(-3, -3, -3, -3, 5), c(0, 0, 0, 0, 0, 7), c(1e308, -1e308, 1e308), c(1, 1, 1, 2, 2, 2))) case("bw.nrd0", inputs = list(x = x), expr = bw.nrd0(x))

finish("stats_density")

# ---- fft: every length up to 64, lengths with large prime factors, powers and mixed products
fcase <- function(re, im, inverse) {
  zr <- if (is.list(re)) g(re) else re; zi <- if (is.list(im)) g(im) else im
  case("fft", inverse = inverse, inputs = list(re = re, im = im), expr = { z <- fft(complex(real = zr, imaginary = zi), inverse = inverse); list(re = Re(z), im = Im(z)) })
}
for (n in c(0:64, 81, 96, 100, 121, 125, 127, 128, 169, 210, 243, 256, 289, 343, 360, 361, 500, 512, 625, 729, 1000, 1001, 1024, 2048, 2187, 2310, 4096, 4199, 5040, 6561, 10007, 16384, 30030)) {
  seed <- seed + 1
  if (n <= 64) { fcase(gen("bell", seed, n), gen("sym", seed + 1, n), FALSE); fcase(gen("mid", seed + 2, n), rep(0, n), TRUE) }
  else { fcase(G("bell", seed, n), G("sym", seed + 1, n), FALSE); fcase(G("mid", seed + 2, n), G("unif", seed + 3, n), TRUE) }
}
fcase(c(1, NA, 3, 4), c(0, 0, 0, 0), FALSE); fcase(c(1, Inf, 3, 4, 5, 6), c(0, 0, 1, 0, 0, 0), TRUE); fcase(c(1e308, 1e308, -1e308, 1e308), c(1e308, 0, 0, 0), FALSE)

# ---- seq.int(from, to, length.out = n), as density calls it
for (a in list(c(0, 1, 5), c(-1.5e308, 1.5e308, 7), c(-1.7e308, 1.7e308, 3), c(1e308, -1e308, 10), c(0.1, 0.7, 4), c(3, 3, 5), c(-2, 7, 1), c(-2, 7, 2), c(1, 10, 10), c(5e-324, 1e-320, 9), c(1e300, 1.7e308, 6)))
  case("seq", from = h(a[1]), to = h(a[2]), n = a[3], expr = seq.int(a[1], a[2], length.out = a[3]) + 0)

# ---- approx(x, y, xout)
acase <- function(x, y, xout) case("approx", inputs = list(x = x, y = y, xout = xout), expr = approx(x, y, xout)$y)
for (n in c(2, 3, 10, 200)) for (kind in c("bell", "ties", "mid")) {
  seed <- seed + 1
  x <- gen(kind, seed, n); y <- gen("bell", seed + 1, n); xo <- c(gen(kind, seed + 2, 30), x[1], x[n], min(x), max(x), min(x) - 1, max(x) + 1, NA, NaN, Inf, -Inf, 0, -0)
  acase(x, y, xo); acase(sort(x), y, xo)
  if (n > 2) { y2 <- y; y2[2] <- NA; acase(x, y2, xo); x2 <- x; x2[n] <- NaN; acase(x2, y, xo) }
}
acase(c(1, 1), c(2, 3), c(1, 2)); acase(1, 2, 1); acase(c(1, NA), c(2, 3), 1); acase(numeric(0), numeric(0), 1); acase(c(0, -0, 1), c(1, 2, 3), c(0, 0.5)); acase(c(1, 2, 3), c(1, 2), 1.5)
acase(c(1, 2, 3), c(Inf, 2, 3), c(1, 1.5, 2.5)); acase(c(1, 2, 3), c(-Inf, Inf, 3), c(1.5, 2.5)); acase(c(-1e308, 1e308), c(1, 2), c(0, 1e307)); acase(c(1, 2, 2, 2, 3), c(1, 5, 6, 8, 2), c(1.5, 2, 2.5))
finish("stats_fft")
