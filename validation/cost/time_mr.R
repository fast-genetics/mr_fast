# Step 1 cost measurement: TwoSampleMR on synthetic harmonised data.
suppressMessages({library(TwoSampleMR); library(data.table)})
set.seed(1)
make <- function(npairs, nsnp) {
  n <- npairs * nsnp
  bx <- rnorm(n, 0, 0.1); sx <- runif(n, 0.005, 0.02)
  sy <- runif(n, 0.005, 0.02); by <- 0.3 * bx + rnorm(n, 0, sy)
  pair <- rep(seq_len(npairs), each = nsnp)
  data.frame(SNP = paste0("rs", rep(seq_len(nsnp), npairs)),
    beta.exposure = bx, se.exposure = sx, beta.outcome = by, se.outcome = sy,
    id.exposure = paste0("e", pair), id.outcome = "o1",
    exposure = paste0("e", pair), outcome = "o1", mr_keep = TRUE,
    effect_allele.exposure = "A", other_allele.exposure = "G",
    effect_allele.outcome = "A", other_allele.outcome = "G",
    eaf.exposure = 0.3, eaf.outcome = 0.3, stringsAsFactors = FALSE)
}
tm <- function(expr) { t <- system.time(expr)[["elapsed"]]; t }
res <- list()
for (cfg in list(c(200, 1), c(200, 3), c(200, 10), c(100, 50), c(50, 200))) {
  d <- make(cfg[1], cfg[2])
  t_all  <- tm(suppressMessages(r <- mr(d)))
  t_ivw  <- tm(suppressMessages(mr(d, method_list = c("mr_wald_ratio", "mr_ivw"))))
  t_het  <- if (cfg[2] > 1) tm(suppressMessages(mr_heterogeneity(d))) else NA
  t_ple  <- if (cfg[2] > 2) tm(suppressMessages(mr_pleiotropy_test(d))) else NA
  d1 <- d[d$id.exposure %in% paste0("e", 1:10), ]
  t_loo  <- if (cfg[2] > 2) tm(suppressMessages(mr_leaveoneout(d1))) / 10 else NA
  res[[length(res) + 1]] <- data.frame(pairs = cfg[1], nsnp = cfg[2],
    ms_mr_default = 1000 * t_all / cfg[1], ms_mr_ivw_only = 1000 * t_ivw / cfg[1],
    ms_heterogeneity = 1000 * t_het / cfg[1], ms_pleiotropy = 1000 * t_ple / cfg[1],
    ms_leaveoneout = 1000 * t_loo)
  print(res[[length(res)]])
}
out <- rbindlist(res); fwrite(out, "time_mr.tsv", sep = "\t")
# harmonise_data
for (n in c(10, 1000, 100000)) {
  al <- c("A","C","G","T")
  e <- data.frame(SNP = paste0("rs", 1:n), beta.exposure = rnorm(n), se.exposure = 0.1,
    effect_allele.exposure = sample(al, n, TRUE), eaf.exposure = runif(n), exposure = "e", id.exposure = "e", stringsAsFactors = FALSE)
  e$other_allele.exposure <- sapply(e$effect_allele.exposure, function(a) sample(setdiff(al, a), 1))
  o <- data.frame(SNP = e$SNP, beta.outcome = rnorm(n), se.outcome = 0.1,
    effect_allele.outcome = e$other_allele.exposure, other_allele.outcome = e$effect_allele.exposure,
    eaf.outcome = runif(n), outcome = "o", id.outcome = "o", stringsAsFactors = FALSE)
  cat("harmonise_data n =", n, "seconds =", tm(suppressMessages(harmonise_data(e, o))), "\n")
}
