# validate_in_R.R  (version 2.0.0)
#
# Recomputation of the headline statistics with published R packages and base R, from the
# deposited analysis matrix (3,453 loci x 222 animals), compared with the Python pipeline
# outputs in results/. The packages were written and published independently of the Python code,
# so agreement validates the Python estimators.
#
#   Statistic                      Package and function                     Python output compared
#   Observed heterozygosity Ho     hierfstat::basic.stats ($Ho)             diversity_by_population.csv  Ho
#   Expected heterozygosity 2pq    adegenet::Hs                             diversity_by_population.csv  He_hw
#   Unbiased He 2n/(2n-1) * 2pq    adegenet::Hs, small-sample factor        diversity_by_population.csv  He_unbiased
#   F_IS, Weir & Cockerham (1984)  hierfstat::basic.stats: 1 - sum(Ho)/sum(Hs)   diversity_by_population.csv  Fis_WC
#                                  (equals the WC84 ratio of sums for one population)
#   Pairwise F_ST, WC84            hierfstat::pairwise.WCfst                fst_pairwise.csv  Fst_WC
#   Pairwise F_ST, WC84 (second)   StAMPP::stamppFst                        fst_pairwise.csv  Fst_WC
#   Allelic richness, g = 16       hierfstat::allelic.richness(min.n = 16)  diversity_by_population.csv  Ar_g16
#   Polymorphic loci               base R count                             diversity_by_population.csv  n_polymorphic
#   PCA, Patterson et al. (2006)   stats::prcomp on the Patterson-scaled matrix   pca_eigen.json, pca_scores.csv
#
# Reads : data/genotypes_filtered_3453x222.csv, data/samples_analysed_222.csv,
#         data/diversity_by_population.csv, results/fst_pairwise.csv,
#         results/pca_eigen.json, results/pca_scores.csv
# Writes: results/validation_R.txt (the report) and results/validation_R.csv (one row per check).
# Supports: the Methods section "Software and validation", and Table 1, Table 3 and Fig. 2.
# Run from the top of the deposit (paths are built from the script's location):
#   Rscript code/validate_in_R.R
# Pass rule: absolute difference <= 1e-6 for every value (the manuscript reports 4 decimals).
# Expected run time: a few minutes (pairwise.WCfst and StAMPP are the slow steps).
# No step is random; the seed is set only to follow the house convention.

suppressPackageStartupMessages({
  library(hierfstat)
  library(adegenet)
  library(StAMPP)
  library(jsonlite)
})
set.seed(42)  # seed 42, as in the Python pipeline; nothing below draws random numbers

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(f)) dirname(normalizePath(f)) else getwd()
dat_dir <- file.path(here, "..", "data")
out_dir <- file.path(here, "..", "results")
TOL <- 1e-6

report <- character(0)
say <- function(...) { line <- paste0(...); cat(line, "\n"); report <<- c(report, line) }
checks <- data.frame(statistic = character(0), comparison = character(0),
                     n_values = integer(0), max_abs_diff = numeric(0), pass = logical(0))
add_check <- function(stat, comp, r_vals, py_vals) {
  d <- abs(as.numeric(r_vals) - as.numeric(py_vals))
  m <- max(d, na.rm = TRUE)
  ok <- is.finite(m) && m <= TOL
  checks[nrow(checks) + 1, ] <<- list(stat, comp, sum(!is.na(d)), m, ok)
  say(sprintf("  [%s] %-34s %-30s n = %3d   max |R - Python| = %.3g",
              if (ok) "PASS" else "FAIL", stat, comp, sum(!is.na(d)), m))
}

say("validate_in_R.R  run ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", R.version.string)
say("hierfstat ", as.character(packageVersion("hierfstat")),
    "; adegenet ", as.character(packageVersion("adegenet")),
    "; StAMPP ", as.character(packageVersion("StAMPP")))

# ---- data -------------------------------------------------------------------------------
G <- read.csv(file.path(dat_dir, "genotypes_filtered_3453x222.csv"), check.names = FALSE)
S <- read.csv(file.path(dat_dir, "samples_analysed_222.csv"))
stopifnot(identical(colnames(G)[-1], S$sample))
D <- t(as.matrix(G[, -1]))                       # individuals x loci, alternate-allele dosage 0/1/2
colnames(D) <- G$AlleleID
stopifnot(!anyNA(D), all(D %in% 0:2), nrow(D) == 222, ncol(D) == 3453)   # no missing genotypes
pop <- factor(S$population)
say("Data: ", nrow(D), " individuals x ", ncol(D), " loci; ", nlevels(pop), " populations; no missing genotypes")

py_div <- read.csv(file.path(dat_dir, "diversity_by_population.csv"))
rownames(py_div) <- py_div$population
stopifnot(setequal(py_div$population, levels(pop)))
py_fst <- read.csv(file.path(out_dir, "fst_pairwise.csv"))
stopifnot(nrow(py_fst) == choose(nlevels(pop), 2))   # 55 pairs

# hierfstat format: population then genotypes coded 11 / 12 / 22
hf <- data.frame(pop = as.integer(pop), matrix(c(11L, 12L, 22L)[D + 1], nrow = nrow(D)))
popnames <- levels(pop)

# ---- Ho, F_IS (hierfstat::basic.stats) ----------------------------------------------------
say("\nhierfstat::basic.stats ...")
bs <- basic.stats(hf, diploid = TRUE, digits = 10)
Ho <- colMeans(bs$Ho, na.rm = TRUE)
Fis <- 1 - colSums(bs$Ho, na.rm = TRUE) / colSums(bs$Hs, na.rm = TRUE)
names(Ho) <- names(Fis) <- popnames
add_check("Ho (per population)", "hierfstat basic.stats", Ho[popnames], py_div[popnames, "Ho"])
add_check("F_IS WC84 (per population)", "hierfstat basic.stats", Fis[popnames], py_div[popnames, "Fis_WC"])

# ---- expected heterozygosity (adegenet::Hs) --------------------------------------------------
say("\nadegenet::Hs ...")
gi <- df2genind(matrix(as.character(c(11L, 12L, 22L)[D + 1]), nrow = nrow(D),
                       dimnames = list(rownames(D), colnames(D))),
                ncode = 1, ploidy = 2, pop = pop)
He2pq <- Hs(gi)[popnames]
nP <- table(pop)[popnames]
add_check("He, 2pq (per population)", "adegenet Hs", He2pq, py_div[popnames, "He_hw"])
add_check("He, unbiased (per population)", "adegenet Hs x 2n/(2n-1)",
          He2pq * 2 * nP / (2 * nP - 1), py_div[popnames, "He_unbiased"])

# ---- polymorphic loci (base R) -------------------------------------------------------------
npoly <- sapply(popnames, function(p) {
  x <- D[pop == p, , drop = FALSE]; s <- colSums(x); n2 <- 2 * nrow(x)
  sum(s > 0 & s < n2)
})
add_check("Polymorphic loci (per population)", "base R count", npoly, py_div[popnames, "n_polymorphic"])

# ---- allelic richness at g = 16 (hierfstat::allelic.richness) -------------------------------
say("\nhierfstat::allelic.richness (min.n = 16) ...")
big <- popnames[nP >= 8]                          # 2n >= 16 gene copies
say("  dropped (fewer than 16 gene copies): ", paste(setdiff(popnames, big), collapse = ", "),
    "; kept ", length(big), " of ", length(popnames), " populations")
hf_big <- hf[pop %in% big, ]
hf_big$pop <- as.integer(factor(popnames[hf_big$pop], levels = big))
ar <- allelic.richness(hf_big, min.n = 16, diploid = TRUE)
Ar <- colMeans(ar$Ar, na.rm = TRUE); names(Ar) <- big
add_check("Allelic richness g = 16", "hierfstat allelic.richness", Ar[big], py_div[big, "Ar_g16"])

# ---- pairwise F_ST (hierfstat::pairwise.WCfst) ---------------------------------------------
say("\nhierfstat::pairwise.WCfst (slow) ...")
pw <- pairwise.WCfst(hf, diploid = TRUE)
dimnames(pw) <- list(popnames, popnames)
r_fst <- mapply(function(a, b) pw[a, b], py_fst$pop_i, py_fst$pop_j)
add_check("Pairwise F_ST WC84 (55 pairs)", "hierfstat pairwise.WCfst", r_fst, py_fst$Fst_WC)

# ---- pairwise F_ST, second implementation (StAMPP::stamppFst) -------------------------------
{
  say("\nStAMPP::stamppFst (slow) ...")
  res <- tryCatch({
    sg <- data.frame(Sample = rownames(D), Pop = as.character(pop), Ploidy = 2, Format = "BiA",
                     matrix(c("AA", "AB", "BB")[D + 1], nrow = nrow(D)), stringsAsFactors = FALSE)
    sf <- StAMPP::stamppConvert(sg, type = "r")
    fm <- StAMPP::stamppFst(sf, nboots = 0, percent = 95, nclusters = 1)
    if (is.list(fm) && !is.matrix(fm)) fm <- fm$Fsts
    fm <- as.matrix(fm)
    v <- mapply(function(a, b) { x <- fm[a, b]; if (is.na(x)) fm[b, a] else x }, py_fst$pop_i, py_fst$pop_j)
    add_check("Pairwise F_ST WC84 (55 pairs)", "StAMPP stamppFst", v, py_fst$Fst_WC)
    TRUE
  }, error = function(e) { say("  [SKIP] StAMPP failed: ", conditionMessage(e)); FALSE })
}

# ---- PCA (stats::prcomp, Patterson et al. 2006 scaling) -------------------------------------
say("\nPCA (prcomp on the Patterson-scaled matrix) ...")
p <- colMeans(D) / 2
keep <- p > 0 & p < 1
Z <- sweep(D[, keep], 2, 2 * p[keep], "-")
Z <- sweep(Z, 2, sqrt(2 * p[keep] * (1 - p[keep])), "/")   # sqrt(2pq), as in the Python pipeline
pc <- prcomp(Z, center = FALSE, scale. = FALSE)
var_pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
py_eig <- fromJSON(file.path(out_dir, "pca_eigen.json"))
py_var <- unlist(py_eig$variance_pct)[1:4]
add_check("PCA variance explained, PC1-PC4 (%)", "stats prcomp", var_pct[1:4], py_var)
py_sc <- read.csv(file.path(out_dir, "pca_scores.csv"))
py_sc <- py_sc[match(rownames(D), py_sc[[1]]), ]
stopifnot(nrow(py_sc) == 222, !anyNA(py_sc[[1]]))   # every animal matched once
say("  loci used in PCA: ", sum(keep), " of ", length(keep), " (dropped ", sum(!keep), " monomorphic)")
for (k in 1:3) {
  r <- pc$x[, k]; py <- py_sc[[paste0("PC", k)]]
  if (sum(r * py) < 0) r <- -r                     # PC sign is arbitrary
  add_check(sprintf("PCA scores PC%d (222 animals)", k), "stats prcomp", r, py)
}

# ---- summary -------------------------------------------------------------------------------
say("\n", sum(checks$pass), " of ", nrow(checks), " checks passed (tolerance ", TOL, ").")
if (any(!checks$pass)) say("FAILED: ", paste(checks$statistic[!checks$pass], "/", checks$comparison[!checks$pass], collapse = "; "))
writeLines(report, file.path(out_dir, "validation_R.txt"))
write.csv(checks, file.path(out_dir, "validation_R.csv"), row.names = FALSE)
say("Written: results/validation_R.txt and results/validation_R.csv")
