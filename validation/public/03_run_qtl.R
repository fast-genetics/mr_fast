# Public campaign with very many small pairs: gene expression as exposures (eQTL Catalogue,
# GEUVADIS, dataset QTD000110, 445 samples), the ten traits of studies.tsv as outcomes.
#   Rscript 03_run_qtl.R DATA_DIR QTL_DIR PLINK STAGE [THREADS]
# DATA_DIR is the directory of 02_run_originals.R after its stage `instruments` (the panel and
# work/outcome/*.rds are used). QTL_DIR holds QTD000110.all.tsv.gz. Stages, in order:
#   extract       the rows with p < 5e-8 and an rs id, and the panel restricted to their variants
#   instruments   per gene: ieugwasr::ld_clump (10,000 kb, r2 0.1), which runs PLINK once per gene
#   harmonise     per chromosome of the genes and per outcome: one call of harmonise_data
#   originals     per chromosome and outcome: one call of mr() on all its pairs (one random stream
#                 across the pairs, as in use), the sensitivity analyses, MR-PRESSO per pair
# The eQTL table has GRCh38 positions and the panel GRCh37; variants are matched by rs id, as
# TwoSampleMR and ieugwasr match them.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
GOLDEN_DIR <- normalizePath(file.path(here, "..", "golden")); source(file.path(GOLDEN_DIR, "lib.R")); suppressMessages({library(ieugwasr); library(parallel)})
a <- commandArgs(TRUE); D <- a[1]; Q <- a[2]; plink <- a[3]; stage <- a[4]; threads <- if (length(a) > 4) as.integer(a[5]) else 1L
studies <- fread(file.path(here, "studies.tsv"), sep = "\t")
W <- file.path(Q, "work"); for (s in c("clumped", "pairs", "expected")) dir.create(file.path(W, s), recursive = TRUE, showWarnings = FALSE)
FULL <- 19:22     # chromosomes on which every method and MR-PRESSO are run; elsewhere mr() runs its default methods
NUM <- c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome",
         "samplesize.exposure", "samplesize.outcome")

if (stage == "extract") {
  cmd <- paste("zcat", shQuote(file.path(Q, "QTD000110.all.tsv.gz")),
    "| awk -F'\\t' 'NR==1 || ($9!=\"NA\" && $19!=\"NA\" && $10!=\"NA\" && $11!=\"NA\" && $9+0<5e-8 && $2 ~ /^[0-9]+$/)' >", shQuote(file.path(Q, "top.tsv")))
  stopifnot(system(cmd) == 0)
  system(paste("cut -f19", shQuote(file.path(Q, "top.tsv")), "| tail -n +2 | sort -u >", shQuote(file.path(Q, "ids.txt"))))
  stopifnot(system2(plink, c("--bfile", file.path(D, "panel", "EUR"), "--extract", file.path(Q, "ids.txt"), "--keep-allele-order", "--make-bed",
    "--out", file.path(Q, "panel")), stdout = FALSE) == 0)
}

if (stage == "instruments") {
  d <- read_exact(file.path(Q, "top.tsv"), c("pvalue", "beta", "se"))
  d <- d[!duplicated(paste(d$molecular_trait_id, d$rsid)), ]         # a variant with two rs ids has two rows; a repeated id keeps its first row
  genes <- unique(d$molecular_trait_id); part <- split(genes, seq_along(genes) %% threads)
  kept <- mclapply(part, function(g) { x <- d[d$molecular_trait_id %in% g, ]
    suppressWarnings(suppressMessages(ld_clump(data.frame(rsid = x$rsid, pval = x$pvalue, id = x$molecular_trait_id), clump_kb = 10000, clump_r2 = 0.1,
      clump_p = 1, bfile = file.path(Q, "panel"), plink_bin = plink))) }, mc.cores = threads)
  kept <- rbindlist(kept)
  fwrite(data.frame(rsid = d$rsid, pval = sprintf("%.17g", d$pvalue), id = d$molecular_trait_id), file.path(W, "clumped", "in.tsv"), sep = "\t")
  fwrite(kept[order(match(id, genes)), .(id, rsid)], file.path(W, "clumped", "kept.tsv"), sep = "\t")
  k <- d[paste(d$molecular_trait_id, d$rsid) %in% paste(kept$id, kept$rsid), ]
  x <- data.frame(SNP = k$rsid, chr = k$chromosome, beta.exposure = k$beta, se.exposure = k$se, effect_allele.exposure = k$alt, other_allele.exposure = k$ref,
    eaf.exposure = k$ac / k$an, pval.exposure = k$pvalue, samplesize.exposure = k$an / 2, exposure = k$molecular_trait_id, id.exposure = k$molecular_trait_id)
  fwrite(x, file.path(W, "instruments.tsv"), sep = "\t")
  n <- table(x$id.exposure); cat(length(genes), "genes,", length(n), "with instruments; instruments per gene:\n"); print(table(pmin(n, 10)))
}

if (stage == "harmonise") {
  inst <- as.data.frame(fread(file.path(W, "instruments.tsv"), sep = "\t"))
  for (j in seq_len(nrow(studies))) { out <- studies$accession[j]
    o <- readRDS(file.path(D, "work", "outcome", paste0(out, ".rds"))); o <- o[hm_rsid %in% inst$SNP]
    od <- data.frame(SNP = o$hm_rsid, beta.outcome = o$hm_beta, se.outcome = o$standard_error, effect_allele.outcome = o$hm_effect_allele,
      other_allele.outcome = o$hm_other_allele, eaf.outcome = o$hm_effect_allele_frequency, pval.outcome = o$p_value, samplesize.outcome = o$n,
      outcome = studies$trait[j], id.outcome = out, stringsAsFactors = FALSE)
    for (ch in 1:22) { p <- sprintf("chr%d_%s", ch, out)
      fe <- file.path(W, "pairs", paste0(p, ".exposure.tsv")); fo <- file.path(W, "pairs", paste0(p, ".outcome.tsv"))
      e <- inst[inst$chr == ch, names(inst) != "chr"]
      fwrite(e, fe, sep = "\t"); fwrite(od[od$SNP %in% e$SNP, ], fo, sep = "\t")
      ed <- read_exact(fe, NUM); odx <- read_exact(fo, NUM)      # the original runs on the numbers of the two files, read exactly
      writeLines(run_original("harmonise", harmonise_data(ed, odx, action = 2)), file.path(W, "expected", paste0(p, ".harmonise.txt")))
      h <- suppressMessages(harmonise_data(ed, odx, action = 2))
      fwrite(h, file.path(W, "pairs", paste0(p, ".tsv")), sep = "\t", na = "NA")
      cat(p, length(unique(h$id.exposure)), "pairs,", nrow(h), "rows,", sum(h$mr_keep), "kept\n")
    }
  }
}

if (stage == "originals") {
  chunks <- as.vector(outer(sprintf("chr%d", 1:22), studies$accession, paste, sep = "_"))
  one <- function(p) {
    f <- function(part) file.path(W, "expected", paste0(p, ".", part, ".txt"))
    if (file.exists(f("presso"))) return(p)
    full <- as.integer(sub("chr([0-9]+)_.*", "\\1", p)) %in% FULL
    d <- read_exact(file.path(W, "pairs", paste0(p, ".tsv")), NUM)
    set.seed(42)
    writeLines(if (full) run_original("mr", mr(d, method_list = ALL_METHODS)) else run_original("mr_default", mr(d)), f("mr"))
    writeLines(c(run_original("heterogeneity", mr_heterogeneity(d)), run_original("pleiotropy", mr_pleiotropy_test(d)),
                 run_original("singlesnp", mr_singlesnp(d)), run_original("leaveoneout", mr_leaveoneout(d)),
                 run_original("steiger", directionality_test(d))), f("sensitivity"))
    # MR-PRESSO needs at least four instruments; one call per pair, 1,000 simulations (its default), seed 42
    res <- "presso NOT_RUN outside the chromosomes of the full runs"
    if (full) { res <- character(0); k <- d[d$mr_keep, ]
      for (g in names(which(table(k$id.exposure) >= 4))) res <- c(res, run_original(paste0("presso:", g),
        mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure",
          OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = k[k$id.exposure == g, ], NbDistribution = 1000, SignifThreshold = 0.05, seed = 42)))
      if (!length(res)) res <- "presso NOT_RUN no pair with four instruments" }
    writeLines(res, f("presso"))
    p
  }
  r <- mclapply(chunks, one, mc.cores = threads, mc.preschedule = FALSE)
  cat(sum(vapply(r, is.character, TRUE)), "of", length(chunks), "chunks done\n")
}
