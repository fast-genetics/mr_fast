# Public campaign, step 2: instruments, harmonised tables, and what the originals return.
#   Rscript 02_run_originals.R DATA_DIR PLINK STAGE [THREADS]
# Stages, in order:
#   instruments   per trait: variants with p < 5e-8, clumped with ld_clump_local (10,000 kb, r2 0.001)
#   harmonise     per ordered pair of traits: the exposure's instruments in the outcome, harmonise_data
#   originals     per pair: mr() with every method in scope, the sensitivity analyses, MR-PRESSO
# Everything is written under DATA_DIR/work; the inputs of the port are DATA_DIR/work/pairs/*.tsv
# and the answers DATA_DIR/work/expected/*.txt (the format of tests/golden).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
GOLDEN_DIR <- normalizePath(file.path(here, "..", "golden")); source(file.path(GOLDEN_DIR, "lib.R")); suppressMessages({library(ieugwasr); library(parallel)})
a <- commandArgs(TRUE); D <- a[1]; plink <- a[2]; stage <- a[3]; threads <- if (length(a) > 3) as.integer(a[4]) else 1L
studies <- fread(file.path(here, "studies.tsv"), sep = "\t")
if (nzchar(Sys.getenv("PUBLIC_STUDIES"))) studies <- studies[accession %in% strsplit(Sys.getenv("PUBLIC_STUDIES"), ",")[[1]]]   # a subset, for a trial
W <- file.path(D, "work"); for (s in c("instruments", "outcome", "pairs", "expected", "clumped")) dir.create(file.path(W, s), recursive = TRUE, showWarnings = FALSE)
read_trait <- function(acc) {
  d <- fread(cmd = paste("zcat", shQuote(file.path(D, "sumstats", paste0(acc, ".h.tsv.gz")))), sep = "\t", na.strings = "NA", showProgress = FALSE,
    select = c("hm_rsid", "hm_chrom", "hm_pos", "hm_other_allele", "hm_effect_allele", "hm_beta", "hm_effect_allele_frequency", "standard_error", "p_value", "n"),
    colClasses = list(character = c("hm_rsid", "hm_chrom", "hm_other_allele", "hm_effect_allele", "p_value")))
  d[, p_value := as.numeric(p_value)]      # p-values below the smallest double become 0, as R reads them
  d <- d[!is.na(hm_rsid) & !is.na(hm_beta) & !is.na(standard_error) & standard_error > 0 & hm_chrom %in% as.character(1:22)]
  d[!duplicated(hm_rsid)]
}
fmt <- function(d, acc, trait, type) {
  x <- data.frame(SNP = d$hm_rsid, beta = d$hm_beta, se = d$standard_error, effect_allele = d$hm_effect_allele,
    other_allele = d$hm_other_allele, eaf = d$hm_effect_allele_frequency, pval = d$p_value, samplesize = d$n, stringsAsFactors = FALSE)
  names(x)[-1] <- paste0(names(x)[-1], ".", type); x[[type]] <- trait; x[[paste0("id.", type)]] <- acc; x
}

if (stage == "instruments") {
  for (i in seq_len(nrow(studies))) { acc <- studies$accession[i]
    d <- read_trait(acc); top <- d[p_value < 5e-8]
    cl <- suppressMessages(ld_clump_local(data.frame(rsid = top$hm_rsid, pval = top$p_value, id = acc), clump_kb = 10000, clump_r2 = 0.001,
      clump_p = 1, bfile = file.path(D, "panel", "EUR"), plink_bin = plink))
    # 17 significant digits: fwrite does not write numbers below the smallest normal double correctly
    fwrite(data.frame(rsid = top$hm_rsid, pval = sprintf("%.17g", top$p_value), id = acc), file.path(W, "clumped", paste0(acc, ".in.tsv")), sep = "\t")
    writeLines(cl$rsid, file.path(W, "clumped", paste0(acc, ".kept.txt")))
    fwrite(fmt(top[hm_rsid %in% cl$rsid], acc, studies$trait[i], "exposure"), file.path(W, "instruments", paste0(acc, ".tsv")), sep = "\t")
    cat(acc, nrow(d), "variants,", nrow(top), "below 5e-8,", nrow(cl), "instruments\n")
    # the rows of every trait at the instruments of this one are needed in the next stage
    saveRDS(d[, .(hm_rsid, hm_beta, standard_error, hm_effect_allele, hm_other_allele, hm_effect_allele_frequency, p_value, n)], file.path(W, "outcome", paste0(acc, ".rds")))
  }
}

NUM <- c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome",
         "samplesize.exposure", "samplesize.outcome")
if (stage == "harmonise") {
  inst <- lapply(setNames(studies$accession, studies$accession), function(acc) as.data.frame(fread(file.path(W, "instruments", paste0(acc, ".tsv")), sep = "\t")))
  want <- unique(unlist(lapply(inst, `[[`, "SNP")))
  for (j in seq_len(nrow(studies))) { out <- studies$accession[j]
    o <- readRDS(file.path(W, "outcome", paste0(out, ".rds"))); o <- o[hm_rsid %in% want]
    for (e in setdiff(studies$accession, out)) {
      fe <- file.path(W, "pairs", sprintf("%s_%s.exposure.tsv", e, out)); fo <- file.path(W, "pairs", sprintf("%s_%s.outcome.tsv", e, out))
      fwrite(inst[[e]], fe, sep = "\t"); fwrite(fmt(o[hm_rsid %in% inst[[e]]$SNP], out, studies$trait[j], "outcome"), fo, sep = "\t")
      # the two files are the input of this step; the original runs on their numbers read exactly
      ed <- read_exact(fe, NUM); od <- read_exact(fo, NUM)
      writeLines(run_original("harmonise", harmonise_data(ed, od, action = 2)), file.path(W, "expected", sprintf("%s_%s.harmonise.txt", e, out)))
      h <- suppressMessages(harmonise_data(ed, od, action = 2))
      fwrite(h, file.path(W, "pairs", sprintf("%s_%s.tsv", e, out)), sep = "\t", na = "NA")   # the input of the next step
      cat(e, out, nrow(h), "rows,", sum(h$mr_keep), "kept\n")
    }
  }
}

if (stage == "originals") {
  pairs <- sub("\\.tsv$", "", grep("^GCST[0-9]+_GCST[0-9]+\\.tsv$", list.files(file.path(W, "pairs")), value = TRUE))
  one <- function(p) {
    f <- function(part) file.path(W, "expected", paste0(p, ".", part, ".txt"))
    if (file.exists(f("presso"))) return(p)
    d <- read_exact(file.path(W, "pairs", paste0(p, ".tsv")), NUM)
    set.seed(42); writeLines(run_original("mr", mr(d, method_list = ALL_METHODS)), f("mr"))
    writeLines(c(run_original("heterogeneity", mr_heterogeneity(d)), run_original("pleiotropy", mr_pleiotropy_test(d)),
                 run_original("singlesnp", mr_singlesnp(d)), run_original("leaveoneout", mr_leaveoneout(d)),
                 run_original("steiger", directionality_test(d))), f("sensitivity"))
    # MR-PRESSO in R takes about 1.2 s per instrument per 1,000 simulations. It is run with 1,000
    # simulations (its default) on pairs of at most 500 instruments, which is up to 10 minutes a pair;
    # above that the original would need hours per pair, and the pair is recorded as not run.
    k <- subset(d, mr_keep)
    writeLines(if (nrow(k) > 500) paste("presso NOT_RUN", nrow(k), "instruments") else
      run_original("presso", mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = k, NbDistribution = 1000,
        SignifThreshold = 0.05, seed = 42)), f("presso"))
    p
  }
  # smallest pairs first: MR-PRESSO grows with the square of the number of instruments
  size <- vapply(pairs, function(p) length(readLines(file.path(W, "pairs", paste0(p, ".tsv")))), 1L)
  r <- mclapply(pairs[order(size)], one, mc.cores = threads, mc.preschedule = FALSE)
  cat(sum(vapply(r, is.character, TRUE)), "of", length(pairs), "pairs done\n")
}
