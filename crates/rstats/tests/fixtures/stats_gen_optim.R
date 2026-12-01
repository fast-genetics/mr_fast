# Fixture of optim (Nelder-Mead, with and without the hessian). The objective functions are
# written twice, here and in tests/stats_optim.rs, with the same operations in the same order.
# Rscript stats_gen_optim.R   (writes stats_optim.txt)
source("stats_lib.R")
h <- function(x) sprintf("%a", x)
fns <- list(
  rosenbrock = function(x) 100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2,
  sphere = function(x) sum(x^2),
  quad3 = function(x) (x[1] - 1)^2 + 2 * (x[2] + 0.5)^2 + 3 * (x[3] - 0.25)^2 + x[1] * x[2] - 0.5 * x[2] * x[3],
  absdev = function(x) sum(abs(x - c(0.3, -1.2, 2.5)[seq_along(x)])),
  powell = function(x) (x[1] + 10 * x[2])^2 + 5 * (x[3] - x[4])^2 + ((x[2] - 2 * x[3])^2)^2 + 10 * ((x[1] - x[4])^2)^2,
  beale = function(x) (1.5 - x[1] + x[1] * x[2])^2 + (2.25 - x[1] + x[1] * x[2] * x[2])^2 + (2.625 - x[1] + x[1] * x[2] * x[2] * x[2])^2,
  booth = function(x) (x[1] + 2 * x[2] - 7)^2 + (2 * x[1] + x[2] - 5)^2,
  himmelblau = function(x) (x[1] * x[1] + x[2] - 11)^2 + (x[1] + x[2] * x[2] - 7)^2,
  parabola = function(x) (x[1] - 0.7)^2 + 0.1,
  wall = function(x) if (x[1] < 0) NaN else (x[1] - 0.25)^2 + (x[2] - 1)^2 + x[1] * x[2],
  flat = function(x) 3.5,
  steps = function(x) floor(x[1])^2 + floor(x[2] * 2)^2 + 1,
  expsum = function(x) exp(x[1]) + exp(-x[1]) + exp(0.5 * x[2]) + exp(-0.25 * x[2]) + x[1] * x[2] * 0.1,
  logcos = function(x) log(1 + x[1] * x[1]) + (1 - cos(x[2])) + 0.01 * x[2] * x[2],
  negpeak = function(x) -1 / (1 + (x[1] - 0.5)^2 + 2 * (x[2] + 0.25)^2),          # maximised with fnscale = -1
  tiny = function(x) 2^-600 * ((x[1] - 1)^2 + (x[2] - 2)^2),
  huge = function(x) 2^600 * ((x[1] - 1)^2 + (x[2] - 2)^2) + 2^640,
  infwall = function(x) if (x[1] * x[1] + x[2] * x[2] > 4) Inf else (x[1] - 1.9)^2 + (x[2] - 1)^2)
ocase <- function(name, par, hessian = TRUE, maxit = NULL, parscale = NULL, fnscale = NULL, ndeps = NULL, reltol = NULL, abstol = NULL) {
  con <- list(); a <- list(obj = name, hessian = hessian)
  if (!is.null(maxit)) { con$maxit <- maxit; a$maxit <- maxit }
  if (!is.null(fnscale)) { con$fnscale <- fnscale; a$fnscale <- h(fnscale) }
  if (!is.null(reltol)) { con$reltol <- reltol; a$reltol <- h(reltol) }
  if (!is.null(abstol)) { con$abstol <- abstol; a$abstol <- h(abstol) }
  inp <- list(par = par)
  if (!is.null(parscale)) { con$parscale <- parscale; inp$parscale <- parscale }
  if (!is.null(ndeps)) { con$ndeps <- ndeps; inp$ndeps <- ndeps }
  f <- fns[[name]]
  do.call(case, c(list("optim"), a, list(inputs = inp, expr = quote({ o <- optim(par, f, control = con, hessian = hessian)
    list(par = o$par, value = o$value, counts = unname(o$counts), convergence = o$convergence, hessian = if (hessian) o$hessian else NULL) }))), envir = environment())
}
npar <- c(rosenbrock = 2, sphere = 5, quad3 = 3, absdev = 3, powell = 4, beale = 2, booth = 2, himmelblau = 2, parabola = 1, wall = 2, flat = 2, steps = 2,
          expsum = 2, logcos = 2, negpeak = 2, tiny = 2, huge = 2, infwall = 2)
seed <- 3000
for (name in names(fns)) for (r in 1:6) {
  seed <- seed + 1
  par <- gen(if (r <= 4) "sym" else "mid", seed, npar[[name]]) * if (r <= 4) 4 else 2^-10
  if (name == "wall") par[1] <- abs(par[1]) + 0.1
  if (name == "infwall") par <- par / 8
  fs <- if (name == "negpeak") -1 else NULL
  ocase(name, par, TRUE, fnscale = fs)
  ocase(name, par, FALSE, maxit = 60, fnscale = fs)                 # stops at maxit
  ocase(name, par, TRUE, maxit = 25000, reltol = 1e-12, fnscale = fs)
  if (r == 1) {
    ocase(name, rep(0, npar[[name]]) + if (name == "wall") 0.5 else 0, TRUE, fnscale = fs)    # start at 0: the step is 0.1
    ocase(name, par, TRUE, parscale = 2^(seq_len(npar[[name]]) - 2) * 1.5, ndeps = rep(1e-4, npar[[name]]) * seq_len(npar[[name]]), fnscale = fs)
    ocase(name, par, TRUE, fnscale = if (is.null(fs)) 3 else -0.25)
    ocase(name, par, FALSE, abstol = if (name == "negpeak") -0.9 else 0.2, fnscale = fs)
    ocase(name, par, FALSE, maxit = 1, fnscale = fs); ocase(name, par, FALSE, maxit = 3, fnscale = fs)
  }
}
# sphere in many dimensions (as the likelihood of mr_two_sample_ml has many parameters)
for (n in c(1, 2, 8, 20, 60)) { seed <- seed + 1; ocase("sphere", gen("sym", seed, n) * 3, TRUE, maxit = 25000); ocase("absdev", gen("sym", seed, min(n, 3)), TRUE) }
# what stops optim
ocase("rosenbrock", c(NaN, 1), TRUE); ocase("rosenbrock", c(1, Inf), TRUE); ocase("wall", c(-1, 1), TRUE); ocase("infwall", c(3, 3), TRUE)
ocase("rosenbrock", c(1, 2), TRUE, parscale = c(1, 2, 3)); ocase("rosenbrock", c(1, 2), TRUE, ndeps = c(1e-3, 1e-3, 1e-3)); ocase("wall", c(1e-4, 1), TRUE, maxit = 2)
ocase("rosenbrock", c(1e300, 1e300), TRUE); ocase("rosenbrock", c(1e150, -1e150), FALSE); ocase("sphere", c(1e-300, 1e-310, 0), TRUE); ocase("huge", c(1, 2), TRUE); ocase("flat", c(0, 0), TRUE)

# ---- the likelihood of mr_two_sample_ml (TwoSampleMR/R/mr.R) on random data, called as there
mlcase <- function(b_exp, b_out, se_exp, se_out) {
  loglikelihood <- function(param) {
    return(1 / 2 * sum((b_exp - param[seq_along(b_exp)])^2 / se_exp^2) + 1 / 2 * sum((b_out - param[length(b_exp) + 1] * param[seq_along(b_exp)])^2 / se_out^2))
  }
  case("ml", inputs = list(b_exp = b_exp, b_out = b_out, se_exp = se_exp, se_out = se_out), expr = {
    o <- optim(c(b_exp, sum(b_exp * b_out / se_out^2) / sum(b_exp^2 / se_out^2)), loglikelihood, hessian = TRUE, control = list(maxit = 25000))
    list(par = o$par, value = o$value, counts = unname(o$counts), convergence = o$convergence, hessian = o$hessian) })
}
for (n in c(2, 3, 4, 5, 7, 10, 15, 25, 40, 70, 100)) for (r in 1:3) {
  seed <- seed + 1
  bx <- gen("bell", seed, n) / 10 + 0.15; sx <- gen("pos", seed + 1, n) / 40; sy <- gen("pos", seed + 2, n) / 30
  by <- c(0.5, -0.3, 0)[r] * bx + gen("bell", seed + 3, n) * sy
  mlcase(bx, by, sx, sy)
}
mlcase(c(0.1, 0.2), c(0.05, 0.1), c(0.01, 0.01), c(0.02, 0.02)); mlcase(c(0.1, 0.1, 0.1), c(0.2, 0.2, 0.2), c(0.01, 0.01, 0.01), c(0.01, 0.01, 0.01))
mlcase(c(1e-5, 2e-5, -1e-5), c(3e-5, 1e-5, 2e-5), c(1e-6, 1e-6, 2e-6), c(1e-6, 3e-6, 1e-6)); mlcase(c(0, 0, 0.1), c(0.1, 0, -0.1), c(0.1, 0.2, 0.1), c(0.1, 0.1, 0.3))
mlcase(c(0.1, 0.2, 0.3), c(0.1, 0.2, 0.3), c(0, 0.1, 0.1), c(0.1, 0.1, 0.1)); mlcase(c(0.1, NA, 0.3), c(0.1, 0.2, 0.3), c(0.1, 0.1, 0.1), c(0.1, 0.1, 0.1)); mlcase(c(0, 0), c(0, 0), c(1, 1), c(1, 1))
finish("stats_optim")
