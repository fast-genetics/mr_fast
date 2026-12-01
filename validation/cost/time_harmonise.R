suppressMessages({library(TwoSampleMR)}); set.seed(1); tm <- function(expr) system.time(expr)[["elapsed"]]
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
