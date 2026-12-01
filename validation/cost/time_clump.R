suppressMessages({library(ieugwasr); library(data.table)})
args <- commandArgs(TRUE); panel <- args[1]; plink <- args[2]   # panel prefix (EUR of 1kg.v3.tgz), PLINK 1.9 binary
bim <- fread(paste0(panel, ".bim"), select = c(1, 2, 4), col.names = c("chr", "rsid", "pos"))
set.seed(1)
for (cfg in list(c(5, 4), c(20, 25), c(100, 50))) {   # loci, SNPs per locus
  ts <- c()
  for (rep in 1:3) {
    start <- sort(sample(nrow(bim) - 1000, cfg[1]))
    idx <- unlist(lapply(start, function(s) s + sort(sample(1000, cfg[2]))))
    d <- data.frame(rsid = bim$rsid[idx], pval = 10^-runif(length(idx), 8, 40), id = "e1")
    t <- system.time(r <- suppressMessages(ld_clump_local(d, clump_kb = 10000, clump_r2 = 0.001, clump_p = 1,
      bfile = panel, plink_bin = plink)))[["elapsed"]]
    ts <- c(ts, t)
  }
  cat(sprintf("clump\t%d\t%d\t%.2f\t%.2f\t%d\n", length(idx), cfg[1], median(ts), max(ts), nrow(r)))
}
