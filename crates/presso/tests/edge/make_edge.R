# Cases beyond the bundled answer key: what mr_presso does on degenerate input.
#   Rscript make_edge.R <validation/golden/lib.R> <output directory>
# Writes <case>.tsv (the input, six significant digits) and <case>.txt (what the original returned).
a <- commandArgs(TRUE); source(a[1]); out <- a[2]
run <- function(name, d, thr, nb, outlier = TRUE, distortion = TRUE) {
  d <- write_input_plain(d, file.path(out, paste0(name, ".tsv")))
  writeLines(c(sprintf("# SignifThreshold=%s NbDistribution=%s OUTLIERtest=%s DISTORTIONtest=%s seed=3", thr, nb, outlier, distortion),
    run_original(name, mr_presso("by", "bx", "sy", "sx", d, outlier, distortion, thr, nb, seed = 3))), file.path(out, paste0(name, ".txt")))
}
write_input_plain <- function(d, path) {
  for (nm in names(d)) d[[nm]] <- r6(d[[nm]])
  fwrite(d, path, sep = "\t", na = "NA", quote = FALSE)
  back <- as.data.frame(fread(path, sep = "\t", colClasses = "numeric"))
  ref <- system2("python3", c(file.path(dirname(a[1]), "parse_exact.py"), shQuote(path), shQuote(names(d))), stdout = TRUE)
  for (j in seq_along(d)) stopifnot(identical(back[[j]], suppressWarnings(as.numeric(strsplit(ref[j], " ", fixed = TRUE)[[1]]))))
  back
}
set.seed(1); n <- 8
base <- data.frame(bx = rnorm(n, 0, .1), sx = runif(n, .01, .02), by = rnorm(n, 0, .02), sy = runif(n, .01, .02))
d <- base; d$bx <- 0;                       run("all_bx_zero", d, 0.05, 20)        # every regression has rank 0
d <- base; d$bx <- c(0.1, rep(0, n - 1)); d$by[1] <- 1; run("one_bx_nonzero", d, 0.05, 30)
d <- base; d$sy[2] <- 0;                    run("se_outcome_zero", d, 0.05, 30)    # an infinite weight
d <- base; d$sx[3] <- -1;                   run("se_exposure_negative", d, 0.05, 30)
d <- base; d$sx[3] <- 0;                    run("se_exposure_zero", d, 0.05, 30)   # rnorm draws nothing for this variant
d <- base; d$by[1:3] <- c(1, -1, 1);        run("fractional_nb", d, 0.5, 100.5)    # NbDistribution not a whole number
d <- base; d$by <- 0.3 * d$bx;              run("perfect_fit", d, 0.5, 100)
d <- base; d$bx <- abs(d$bx); d$by <- 0.3 * d$bx + c(0.5, 0.6, 0.7, 0.8, 0.9, 0, 0, 0) * d$bx; run("most_outliers", d, 0.2, 400)   # more outliers than other variants
d <- base; d$bx <- abs(d$bx); d$by <- 0.3 * d$bx + c(0.5, 0.6, 0, 0, 0, 0, 0, 0); d$bx[3:8] <- 0; run("non_outliers_bx_zero", d, 1, 200)
d <- base; run("threshold_negative", d, -1, 50); run("global_only", d, 0.05, 50, FALSE, TRUE); run("too_few_simulations", d, 0.05, 8)
run("too_few_variants", base[1:3, ], 0.05, 50)
d <- base; d$bx <- c(rep(0.05, 5), 1, 1.2, 0.9); d$by <- 0.3 * d$bx + c(0.5, -0.5, 0.6, -0.7, 0.4, 0.001, -0.002, 0.001); run("more_outliers_than_others", d, 0.05, 400)
