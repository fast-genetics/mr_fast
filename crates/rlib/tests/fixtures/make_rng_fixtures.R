# Makes the fixtures rng_unif.tsv, rng_norm.tsv and rng_sample.tsv: what R 4.3.3 draws after
# set.seed(seed) in its default configuration (Mersenne-Twister, Inversion, Rejection).
# Doubles are written as their 64 bits in hexadecimal, integers in decimal.
#
#   Rscript make_rng_fixtures.R <output directory> [n]
#
# n is the number of runif and of rnorm values per seed: 2000 (the default) for the files kept
# in the repository; the port was verified with 1,000,000 as well.
args <- commandArgs(TRUE)
out <- if (length(args) >= 1) args[1] else "."
n <- if (length(args) >= 2) as.numeric(args[2]) else 2000
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
bits <- function(x) {
  m <- matrix(as.character(writeBin(as.double(x), raw(), endian = "big")), nrow = 8)
  do.call(paste0, lapply(1:8, function(i) m[i, ]))
}
seeds <- c(1L, 42L, 2147483647L, 0L, -1L, 123456789L)
line <- function(seed, what, v) paste(c(seed, what, v), collapse = "\t")
int <- function(v) format(v, scientific = FALSE, trim = TRUE)

unif <- character(0); norm <- character(0); smp <- character(0)
for (s in seeds) {
  set.seed(s); unif <- c(unif, line(s, "runif", bits(runif(n))))
  set.seed(s); norm <- c(norm, line(s, "rnorm", bits(rnorm(n))))
  set.seed(s); smp <- c(smp, line(s, "sample(10)", int(sample(10))))
  set.seed(s); smp <- c(smp, line(s, "sample(1000)", int(sample(1000))))
  set.seed(s); smp <- c(smp, line(s, "sample(5,50,TRUE)", int(sample(5, 50, TRUE))))
  set.seed(s); smp <- c(smp, line(s, "sample(2^31-1,5)", int(sample(2^31 - 1, 5))))
  # more of sample: a size below n, n beyond the integers (with and without the hash table),
  # a vector to sample from, a vector of one number (which R takes as 1:x), a non-integer n
  set.seed(s); smp <- c(smp, line(s, "sample(100,7)", int(sample(100, 7))))
  set.seed(s); smp <- c(smp, line(s, "sample(1,1)", int(sample(1, 1))))
  set.seed(s); smp <- c(smp, line(s, "sample(2e7,2000)", int(sample(2e7, 2000))))
  set.seed(s); smp <- c(smp, line(s, "sample(2e7,2000,TRUE)", int(sample(2e7, 2000, TRUE))))
  set.seed(s); smp <- c(smp, line(s, "sample(4e15,6)", int(sample(4e15, 6))))
  set.seed(s); smp <- c(smp, line(s, "sample(2^40,6,TRUE)", int(sample(2^40, 6, TRUE))))
  set.seed(s); smp <- c(smp, line(s, "sample(c(2.5,7,11,13))", bits(sample(c(2.5, 7, 11, 13)))))
  set.seed(s); smp <- c(smp, line(s, "sample(c(7))", bits(sample(c(7)))))
  set.seed(s); smp <- c(smp, line(s, "sample(c(0.5))", bits(sample(c(0.5)))))
  set.seed(s); smp <- c(smp, line(s, "sample(6.7)", int(sample(6.7))))
  # a mixed sequence: every kind of draw from one stream
  set.seed(s)
  a <- rnorm(5); b <- sample(20); c1 <- runif(3); d <- rnorm(4, mean = c(1, -2), sd = c(0.5, 0, 3)); e <- sample(7, 3)
  f <- runif(4, min = c(0, 2, 5, 5), max = c(1, 2, 9, 9)); g <- sample(3, 10, TRUE); h <- rnorm(3, c(10, Inf, -1), 2); i <- runif(2)
  norm <- c(norm, line(s, "mixed", c(bits(a), bits(b), bits(c1), bits(d), bits(e), bits(f), bits(g), bits(h), bits(i))))
  # the bootstrap of TwoSampleMR: rnorm(nboot * nsnp, mean = rep(b, each = nboot), sd = rep(se, each = nboot))
  set.seed(s); norm <- c(norm, line(s, "boot", bits(rnorm(50 * 6, mean = rep(c(0.1, -0.2, 0.05, 0, 3, -1e-3), each = 50), sd = rep(c(0.01, 0.02, 0.5, 1, 0, 1e-4), each = 50)))))
}
# invalid parameters: NaN and no draw
set.seed(7); v <- suppressWarnings(c(rnorm(3, c(0, NA, 1), c(1, 1, -1)), runif(3, c(0, 1, 0), c(1, 0, Inf)), runif(1)))
norm <- c(norm, line(7, "invalid", bits(v)))
writeLines(unif, file.path(out, "rng_unif.tsv"))
writeLines(norm, file.path(out, "rng_norm.tsv"))
writeLines(smp, file.path(out, "rng_sample.tsv"))
