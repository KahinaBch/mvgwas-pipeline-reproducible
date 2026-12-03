#!/usr/bin/env Rscript
## =============================================================================
## meta_manta.R — fixed-effect multivariate (MANTA) meta-analysis across cohorts
## -----------------------------------------------------------------------------
## Input per cohort (from 04b_meta_export.R): <cohort>.mvsumstats.tsv.gz and
## <cohort>.rescor.tsv. For each variant:
##   1. align BETA to a common effect allele (sign flip if REF/ALT swapped);
##   2. inverse-variance meta-analysis of each trait's BETA;
##   3. MANTA statistic on the pooled betas, T = sum_j beta_j^2, whose null
##      distribution is sum_i lambda_i chi2_1 with lambda = eig(C) and C the exact
##      covariance of the pooled betas:
##        C = sum_k A_k R_k A_k,  A_k = diag(1 / (SE_k * W)),  W = sum_k 1/SE_k^2,
##      R_k = cohort k's residual trait correlation (traits a cohort lacks for a
##      variant get A_k = 0). One pooled R (D R D, R = N-weighted mean of R_k) is
##      only right when every cohort has the same R; for ALFA + AMYPAD (|R_1 - R_2|
##      up to 0.73) it gave lambda 1.06-1.12 genome-wide vs 1.05 with the exact C,
##      which is in line with each cohort's own P_manta. Estimating R from the SNP
##      z-scores instead is biased by the |z| < 3 filter and gave too many small p.
## Also reports the Wald / MANOVA-type statistic beta' C^-1 beta ~ chi2_q (P_wald_meta).
## For a single cohort C = D R D and this reproduces that cohort's P_manta (up to
## R being estimated without the SNP in the model).
##
## Usage:
##   Rscript meta_manta.R --sumstats A.mvsumstats.tsv.gz,B.mvsumstats.tsv.gz \
##                        --rescor   A.rescor.tsv,B.rescor.tsv \
##                        --out meta_manta.tsv.gz [--min-cohorts 2 (default)] [--min-maf 0.05] [--cores N]
## --min-maf: a cohort's estimate of a variant is used only if the variant's MAF
## (from AF_ALT) in that cohort is >= this; with --min-cohorts equal to the number
## of cohorts, every variant then has MAF >= min-maf in every cohort.
## =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table); library(parallel) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--sumstats",    type = "character", help = "comma-separated *.mvsumstats.tsv.gz"),
  make_option("--rescor",      type = "character", help = "comma-separated *.rescor.tsv (same order)"),
  make_option("--out",         type = "character", help = "output file"),
  make_option("--min-cohorts", type = "integer", default = 2L, help = "min cohorts per variant [%default]"),
  make_option("--min-maf",     type = "double", default = 0, help = "min MAF of a variant in a cohort for that cohort's estimate to be used [%default = no filter]"),
  make_option("--cores",      type = "integer", default = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),
              help = "parallel workers (forked) [SLURM_CPUS_PER_TASK or 1]")
)))
ss_f <- strsplit(opt$sumstats, ",")[[1]]; rc_f <- strsplit(opt$rescor, ",")[[1]]
stopifnot(length(ss_f) == length(rc_f))
K <- length(ss_f)

## p-value of sum_i lambda_i chi2_1 > T, by Farebrother's AS 204 algorithm as in
## manta::p.asympt (eps starts at 1e-14, relaxed x2 until it converges, p floored
## at eps). Uses manta when installed, else CompQuadForm::farebrother (same algorithm).
pfun <- if (requireNamespace("manta", quietly = TRUE)) {
  function(T, lam) manta:::p.asympt(ss = T, df = 1, lambda = lam)[1]
} else if (requireNamespace("CompQuadForm", quietly = TRUE)) {
  function(T, lam, eps = 1e-14) {
    repeat {
      r <- CompQuadForm::farebrother(T, lam, eps = eps)
      if (r$ifault %in% c(0, 4) || eps > 1e-10) break
      eps <- eps * 2
    }
    max(r$Qq, eps)
  }
} else stop("Install 'CompQuadForm' (install.packages('CompQuadForm')) or 'manta'", call. = FALSE)

ss <- lapply(ss_f, function(f) {
  d <- fread(f)
  if (opt[["min-maf"]] > 0) {
    n0 <- nrow(d); d <- d[is.finite(AF_ALT) & pmin(AF_ALT, 1 - AF_ALT) >= opt[["min-maf"]]]
    cat(sprintf("[INFO] %s: %d of %d variants with MAF >= %g\n", basename(f), nrow(d), n0, opt[["min-maf"]]))
  }
  d
})
tr_k  <- lapply(ss, function(d) sub("^BETA_", "", grep("^BETA_", names(d), value = TRUE)))
traits <- Reduce(intersect, tr_k)
dropped <- setdiff(Reduce(union, tr_k), traits)
if (length(dropped)) warning("Traits not present in every cohort, left out: ", paste(dropped, collapse = ", "), call. = FALSE)
if (!length(traits)) stop("No trait is shared by all cohorts", call. = FALSE)
q <- length(traits)
cat(sprintf("[INFO] %d cohorts, %d shared traits: %s\n", K, q, paste(traits, collapse = ", ")))

## Residual trait correlation of each cohort
Rs <- lapply(rc_f, function(f) { r <- data.frame(fread(f), row.names = 1, check.names = FALSE)
                                  as.matrix(r[traits, traits]) })

## Align: effect allele = MARKER's 4th field (alphabetically larger allele)
markers <- unique(unlist(lapply(ss, `[[`, "MARKER")))
idx <- lapply(ss, function(d) match(markers, d$MARKER))
ea <- sub(".*:", "", markers)
SW <- SWB <- matrix(0, length(markers), q); ncoh <- integer(length(markers)); Ntot <- numeric(length(markers))
iS <- vector("list", K)                                   # 1/SE_k, 0 where cohort k has no estimate
for (k in seq_len(K)) {
  d <- ss[[k]][idx[[k]]]
  sgn <- ifelse(d$ALT == ea, 1, -1)
  B <- as.matrix(d[, paste0("BETA_", traits), with = FALSE]) * sgn
  S <- as.matrix(d[, paste0("SE_",   traits), with = FALSE])
  W <- 1 / S^2; ok <- is.finite(B) & is.finite(W) & S > 0
  W[!ok] <- 0; B[!ok] <- 0
  SW <- SW + W; SWB <- SWB + W * B; iS[[k]] <- sqrt(W)
  has <- rowSums(ok) == q; ncoh <- ncoh + has; Ntot <- Ntot + ifelse(has, d$N, 0)
}
keep <- ncoh >= opt[["min-cohorts"]] & rowSums(SW > 0) == q
bm <- (SWB / SW)[keep, , drop = FALSE]; sm <- sqrt(1 / SW)[keep, , drop = FALSE]
A  <- lapply(iS, function(x) (x / SW)[keep, , drop = FALSE])  # diagonals of A_k, one row per variant
mk <- markers[keep]; ncoh <- ncoh[keep]; Ntot <- Ntot[keep]; n <- length(mk)

## Forked workers get a private copy of every memory page R's garbage collector
## touches (e.g. the millions of marker strings): keep only numeric matrices
## in memory while they run.
f_mk <- tempfile(fileext = ".rds"); saveRDS(mk, f_mk)
rm(ss, d, B, S, W, ok, SW, SWB, iS, idx, markers, ea, mk, keep, has, sgn); invisible(gc())

pstat <- function(i) {
  C   <- Reduce(`+`, lapply(seq_len(K), function(k) Rs[[k]] * tcrossprod(A[[k]][i, ])))
  lam <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
  lam <- lam[lam / sum(lam) > 1e-3]                       # same tolerance as manta
  b   <- bm[i, ]
  w   <- tryCatch(drop(crossprod(b, solve(C, b))), error = function(e) NA_real_)
  c(pfun(sum(b^2), lam),                                  # MANTA: beta' beta
    pchisq(w, q, lower.tail = FALSE))                     # Wald: beta' C^-1 beta
}
cores <- max(1L, opt$cores)
cat(sprintf("[INFO] %d variants in >= %d cohorts; %d worker(s)\n", n, opt[["min-cohorts"]], cores))
PP <- do.call(rbind, mclapply(splitIndices(n, cores * 8), function(ii) t(vapply(ii, pstat, c(1, 1))),
                              mc.cores = cores))
## A killed worker (e.g. out of memory) only gives a warning and drops its rows
if (!is.matrix(PP) || nrow(PP) != n)
  stop(sprintf("p-values for %d of %d variants: a worker died (out of memory?). Use fewer --cores or more memory.",
               if (is.matrix(PP)) nrow(PP) else 0L, n), call. = FALSE)
P <- PP[, 1]; Pw <- PP[, 2]
mk <- readRDS(f_mk); unlink(f_mk)

f <- tstrsplit(mk, ":", fixed = TRUE)
res <- data.table(MARKER = mk, CHR = f[[1]], POS = as.integer(f[[2]]),
                  EA = f[[4]], NEA = f[[3]], N_cohorts = ncoh, N = Ntot,
                  P_manta_meta = P, P_wald_meta = Pw)
res[, paste0("BETA_", traits) := as.data.table(bm)]
res[, paste0("SE_",   traits) := as.data.table(sm)]
res[, paste0("P_",    traits) := as.data.table(2 * pnorm(-abs(bm / sm)))]
res <- res[order(suppressWarnings(as.integer(CHR)), CHR, POS)]
fwrite(res, opt$out, sep = "\t")
cat(sprintf("[INFO] %d variants written to %s\n", nrow(res), opt$out))
