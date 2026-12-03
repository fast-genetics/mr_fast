# Checks one gene of the example against TwoSampleMR itself.
# Needs R with TwoSampleMR 0.7.14 and data.table; run it after run.sh, in this directory.
#
# In the default mode every pair has its own random stream, and the tables state its seed:
# a pair's rows are what R gives for the rows of that pair alone after set.seed(seed).
suppressMessages({ library(TwoSampleMR); library(data.table) })
gene <- "ENSG00000100266"                                  # three instruments, so every default method runs
dat  <- as.data.frame(fread("out/2_harmonise/platelet.harmonised.tsv", sep = "\t"))
fast <- as.data.frame(fread("out/3_mr/platelet.mr.tsv", sep = "\t"))
fast <- fast[fast$id.exposure == gene, ]

set.seed(fast$seed[1])
r <- suppressMessages(mr(dat[dat$id.exposure == gene, ]))

stopifnot(identical(r$method, fast$method), all(r$nsnp == fast$nsnp))
print(data.frame(method = r$method, b = r$b, se = r$se, pval = r$pval))
d <- max(abs(c(r$b - fast$b, r$se - fast$se, r$pval - fast$pval)))
cat("largest difference between TwoSampleMR and mr_fast:", d, "\n")
