suppressMessages(library(TwoSampleMR))
for (n in c(3, 10, 50, 200)) {
  set.seed(1); bx <- rnorm(n, 0, 0.1); sx <- runif(n, 0.005, 0.02); sy <- runif(n, 0.005, 0.02); by <- 0.3*bx + rnorm(n, 0, sy)
  p <- default_parameters()
  for (m in c("mr_ivw","mr_egger_regression","mr_weighted_median","mr_simple_mode","mr_weighted_mode","mr_egger_regression_bootstrap","mr_penalised_weighted_median","mr_sign","mr_ivw_radial")) {
    f <- get(m); reps <- if (m %in% c("mr_ivw","mr_egger_regression","mr_sign","mr_ivw_radial")) 50 else 2
    t <- system.time(for (i in seq_len(reps)) suppressWarnings(f(bx, by, sx, sy, p)))[["elapsed"]] / reps
    cat(sprintf("%s\t%d\t%.2f\n", m, n, 1000 * t))
  }
}
