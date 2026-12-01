suppressMessages(library(MRPRESSO))
args <- commandArgs(TRUE); n <- as.integer(args[1]); nb <- as.integer(args[2])
set.seed(1)
bx <- rnorm(n, 0, 0.1); sx <- runif(n, 0.005, 0.02); sy <- runif(n, 0.005, 0.02)
by <- 0.3 * bx + rnorm(n, 0, sy); if (n >= 10) by[1:3] <- by[1:3] + 0.2
d <- data.frame(bx, by, sx, sy)
t <- system.time(r <- suppressWarnings(mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy",
  SdExposure = "sx", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = d, NbDistribution = nb, SignifThreshold = 0.05)))[["elapsed"]]
cat(sprintf("presso\t%d\t%d\t%.2f\n", n, nb, t))
