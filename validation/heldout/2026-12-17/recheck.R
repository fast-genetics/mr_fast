# Secondary check, after the lock. Keep the first comparison intact.
args2 <- commandArgs(TRUE)
sys.source("original.R", envir=environment())
readtab <- function(path) data.table::fread(path, data.table=FALSE)
for (k in c("parallel","check_pairs")) run(k,calls$cmd[calls$name==k])
