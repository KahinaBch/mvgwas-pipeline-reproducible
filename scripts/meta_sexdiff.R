#!/usr/bin/env Rscript
## =============================================================================
## meta_sexdiff.R — sex-difference test on the multivariate (MANTA) GWAS
## -----------------------------------------------------------------------------
## Tests, per variant, H0: beta_F = beta_M (all q traits at once), where beta_F
## and beta_M are the effect vectors estimated in women and in men. Inputs are
## the Step IV exports of the female and male strata (04b_meta_export.R): one
## <label>.mvsumstats.tsv.gz + <label>.rescor.tsv per cohort and per sex. Works
## with one cohort per sex (single-cohort run) or several (meta-analysis).
##
## 1. In each sex s, pool the cohorts exactly as meta_manta.R does:
##      beta_s = sum_k W_k beta_k / W,          W_k = diag(1/SE_k^2), W = sum_k W_k
##      C_s    = Cov(beta_s) = sum_k A_k R_k A_k,  A_k = diag(1 / (SE_k * W))
##    (one cohort: C_s = D R D, D = diag(SE), the covariance inside MANTA).
## 2. Difference vector d = beta_F - beta_M. Women and men are different people,
##    so the two estimates are independent and
##      V = Cov(d) = C_F + C_M.
##    Under H0, d ~ N_q(0, V).
## 3. Statistics (same null machinery as meta_manta.R):
##      MANTA-type : T = d'd,       null sum_i lambda_i chi2_1, lambda = eig(V)  -> P_manta_diff
##      Wald       : W = d'V^-1 d,  null chi2_q                                  -> P_wald_diff
##      per trait  : Z_j = d_j / sqrt(SE_Fj^2 + SE_Mj^2) (= d_j / sqrt(V_jj))     -> P_DIFF_<trait>
##    P_manta_diff is the primary test: it is the sex-difference analogue of the
##    MANTA association test (same weighting of the traits).
## Optional: --leads takes the top-variant files of the combined/female/male
## meta-analyses, keeps variants with P_manta_meta < --lead-thresh, clumps them
## (one lead per --clump-kb window, smallest p across strata) and writes their
## sex-difference results with a Bonferroni correction for the number of loci tested.
## A lead not tested in both sexes is represented by the most significant variant of
## its locus that was (same stratum, P_manta_meta < --lead-thresh, within --clump-kb):
## MARKER_tested, P_assoc_tested, proxy_dist_kb.
##
## Usage:
##   Rscript meta_sexdiff.R \
##     --female-sumstats ALFA_female.mvsumstats.tsv.gz,AMYPAD_female.mvsumstats.tsv.gz \
##     --female-rescor   ALFA_female.rescor.tsv,AMYPAD_female.rescor.tsv \
##     --male-sumstats   ALFA_male.mvsumstats.tsv.gz,AMYPAD_male.mvsumstats.tsv.gz \
##     --male-rescor     ALFA_male.rescor.tsv,AMYPAD_male.rescor.tsv \
##     --out sexdiff.tsv.gz [--min-cohorts 2] [--min-maf 0.05] [--variants markers.txt] [--cores N] \
##     [--leads combined/top_1000_snps.tsv,female/top_1000_snps.tsv,male/top_1000_snps.tsv \
##      --lead-thresh 1e-5 --clump-kb 500 --leads-out sexdiff_leads.tsv]
## =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table); library(parallel) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--female-sumstats", type = "character", help = "comma-separated *.mvsumstats.tsv.gz, female stratum"),
  make_option("--female-rescor",   type = "character", help = "comma-separated *.rescor.tsv, female stratum (same order)"),
  make_option("--male-sumstats",   type = "character", help = "comma-separated *.mvsumstats.tsv.gz, male stratum"),
  make_option("--male-rescor",     type = "character", help = "comma-separated *.rescor.tsv, male stratum (same order)"),
  make_option("--out",             type = "character", help = "output file (all tested variants)"),
  make_option("--min-cohorts",     type = "integer", default = 2L,
              help = "min cohorts per variant, in EACH sex [%default]; use 1 for a single cohort"),
  make_option("--min-maf",         type = "double", default = 0,
              help = "min MAF of a variant in a cohort-sex file for that estimate to be used (as meta_manta.R) [%default = no filter]"),
  make_option("--variants",       type = "character", default = "",
              help = "optional file with one MARKER (CHR:POS:A1:A2, sorted alleles) per line: test only these"),
  make_option("--leads",           type = "character", default = "",
              help = "optional comma-separated top-variant files (P_manta_meta, MARKER, CHR, POS) to pick lead loci from"),
  make_option("--lead-thresh",     type = "double", default = 1e-5, help = "P_manta_meta threshold for leads [%default]"),
  make_option("--clump-kb",        type = "integer", default = 500L, help = "one lead per window of this size [%default]"),
  make_option("--leads-out",       type = "character", default = "", help = "lead-locus table [<out>_leads.tsv]"),
  make_option("--cores",           type = "integer", default = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),
              help = "parallel workers (forked) [SLURM_CPUS_PER_TASK or 1]")
)))
for (k in c("female-sumstats", "female-rescor", "male-sumstats", "male-rescor", "out"))
  if (is.null(opt[[k]])) stop("missing --", k, call. = FALSE)
spl <- function(x) strsplit(x, ",", fixed = TRUE)[[1]]
files <- list(F = list(ss = spl(opt[["female-sumstats"]]), rc = spl(opt[["female-rescor"]])),
              M = list(ss = spl(opt[["male-sumstats"]]),   rc = spl(opt[["male-rescor"]])))
for (s in names(files)) stopifnot(length(files[[s]]$ss) == length(files[[s]]$rc))

## p-value of sum_i lambda_i chi2_1 > T: same code as meta_manta.R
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

## Traits shared by every cohort of both sexes (header only)
tr_all <- lapply(unlist(lapply(files, `[[`, "ss")), function(f)
  sub("^BETA_", "", grep("^BETA_", names(fread(f, nrows = 0)), value = TRUE)))
traits <- Reduce(intersect, tr_all)
dropped <- setdiff(Reduce(union, tr_all), traits)
if (length(dropped)) warning("Traits not present in every file, left out: ", paste(dropped, collapse = ", "), call. = FALSE)
if (!length(traits)) stop("No trait is shared by all files", call. = FALSE)
q <- length(traits)

want <- if (nzchar(opt$variants)) unique(fread(opt$variants, header = FALSE)[[1]]) else NULL
if (!is.null(want)) cat(sprintf("[INFO] Restricted to %d variants from %s\n", length(want), opt$variants))

## Pool one sex's cohorts (meta_manta.R steps 1-2). Effect allele = 4th field of
## MARKER (alphabetically larger allele), the same convention in both sexes, so
## beta_F and beta_M refer to the same allele.
pool <- function(ss_f, rc_f, label) {
  K  <- length(ss_f)
  Rs <- lapply(rc_f, function(f) { r <- data.frame(fread(f), row.names = 1, check.names = FALSE)
                                    as.matrix(r[traits, traits]) })
  ss <- lapply(ss_f, function(f) { d <- fread(f, showProgress = FALSE)
                                   if (!is.null(want)) d <- d[MARKER %in% want]
                                   if (opt[["min-maf"]] > 0) {
                                     n0 <- nrow(d); d <- d[is.finite(AF_ALT) & pmin(AF_ALT, 1 - AF_ALT) >= opt[["min-maf"]]]
                                     cat(sprintf("[INFO] %s: %d of %d variants with MAF >= %g\n",
                                                 basename(f), nrow(d), n0, opt[["min-maf"]]))
                                   }
                                   d })
  mk <- unique(unlist(lapply(ss, `[[`, "MARKER")))
  ea <- sub(".*:", "", mk)
  SW <- SWB <- matrix(0, length(mk), q); ncoh <- integer(length(mk)); Ntot <- numeric(length(mk))
  iS <- vector("list", K)
  for (k in seq_len(K)) {
    d <- ss[[k]][match(mk, ss[[k]]$MARKER)]
    sgn <- ifelse(d$ALT == ea, 1, -1)
    B <- as.matrix(d[, paste0("BETA_", traits), with = FALSE]) * sgn
    S <- as.matrix(d[, paste0("SE_",   traits), with = FALSE])
    W <- 1 / S^2; ok <- is.finite(B) & is.finite(W) & S > 0
    W[!ok] <- 0; B[!ok] <- 0
    SW <- SW + W; SWB <- SWB + W * B; iS[[k]] <- sqrt(W)
    has <- rowSums(ok) == q; ncoh <- ncoh + has; Ntot <- Ntot + ifelse(has, d$N, 0)
  }
  keep <- ncoh >= opt[["min-cohorts"]] & rowSums(SW > 0) == q
  cat(sprintf("[INFO] %s: %d cohort(s), %d variants with all %d traits in >= %d cohort(s)\n",
              label, K, sum(keep), q, opt[["min-cohorts"]]))
  list(mk = mk[keep], b = (SWB / SW)[keep, , drop = FALSE], se = sqrt(1 / SW)[keep, , drop = FALSE],
       A = lapply(iS, function(x) (x / SW)[keep, , drop = FALSE]), R = Rs,
       ncoh = ncoh[keep], N = Ntot[keep])
}
Fp <- pool(files$F$ss, files$F$rc, "female")
Mp <- pool(files$M$ss, files$M$rc, "male")

## Variants tested in both sexes
mk <- intersect(Fp$mk, Mp$mk); n <- length(mk)
if (!n) stop("No variant is tested in both sexes", call. = FALSE)
iF <- match(mk, Fp$mk); iM <- match(mk, Mp$mk)
sub_rows <- function(p, i) { p$b <- p$b[i, , drop = FALSE]; p$se <- p$se[i, , drop = FALSE]
  p$A <- lapply(p$A, function(a) a[i, , drop = FALSE]); p$ncoh <- p$ncoh[i]; p$N <- p$N[i]; p$mk <- NULL; p }
Fp <- sub_rows(Fp, iF); Mp <- sub_rows(Mp, iM)
D   <- Fp$b - Mp$b                                   # d = beta_F - beta_M
SED <- sqrt(Fp$se^2 + Mp$se^2)                       # sqrt(diag(V))
cat(sprintf("[INFO] %d variants tested in both sexes, %d traits: %s\n", n, q, paste(traits, collapse = ", ")))

## Keep only numeric matrices in memory while forked workers run (see meta_manta.R)
f_mk <- tempfile(fileext = ".rds"); saveRDS(list(mk = mk, nF = Fp$N, nM = Mp$N, cF = Fp$ncoh, cM = Mp$ncoh), f_mk)
rm(mk, iF, iM); invisible(gc())

covmat <- function(p, i) Reduce(`+`, lapply(seq_along(p$A), function(k) p$R[[k]] * tcrossprod(p$A[[k]][i, ])))
pstat <- function(i) {
  V   <- covmat(Fp, i) + covmat(Mp, i)               # Cov(d) = C_F + C_M
  lam <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  lam <- lam[lam / sum(lam) > 1e-3]                  # same tolerance as manta / meta_manta.R
  d   <- D[i, ]
  w   <- tryCatch(drop(crossprod(d, solve(V, d))), error = function(e) NA_real_)
  c(pfun(sum(d^2), lam), pchisq(w, q, lower.tail = FALSE))
}
cores <- max(1L, opt$cores)
cat(sprintf("[INFO] Sex-difference test on %d variants; %d worker(s)\n", n, cores))
PP <- do.call(rbind, mclapply(splitIndices(n, cores * 8), function(ii) t(vapply(ii, pstat, c(1, 1))),
                              mc.cores = cores))
if (!is.matrix(PP) || nrow(PP) != n)
  stop(sprintf("p-values for %d of %d variants: a worker died (out of memory?). Use fewer --cores or more memory.",
               if (is.matrix(PP)) nrow(PP) else 0L, n), call. = FALSE)

info <- readRDS(f_mk); unlink(f_mk)
f <- tstrsplit(info$mk, ":", fixed = TRUE)
res <- data.table(MARKER = info$mk, CHR = f[[1]], POS = as.integer(f[[2]]), EA = f[[4]], NEA = f[[3]],
                  N_cohorts_F = info$cF, N_cohorts_M = info$cM, N_F = info$nF, N_M = info$nM,
                  N = info$nF + info$nM, P_manta_diff = PP[, 1], P_wald_diff = PP[, 2])
res[, paste0("DIFF_",    traits) := as.data.table(D)]
res[, paste0("SE_DIFF_", traits) := as.data.table(SED)]
res[, paste0("P_DIFF_",  traits) := as.data.table(2 * pnorm(-abs(D / SED)))]
res <- res[order(suppressWarnings(as.integer(CHR)), CHR, POS)]
fwrite(res, opt$out, sep = "\t")
cat(sprintf("[INFO] %d variants written to %s\n", nrow(res), opt$out))

## Calibration: most variants have no sex difference, so the genomic-control
## lambda of the difference test should be close to 1 (only meaningful genome-wide)
if (is.null(want) && n > 1e4) {
  lgc <- function(p) median(qchisq(p[is.finite(p)], 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  cat(sprintf("[INFO] Genomic-control lambda: P_manta_diff %.3f, P_wald_diff %.3f\n",
              lgc(res$P_manta_diff), lgc(res$P_wald_diff)))
}

## ---- Lead loci of the association meta-analyses ----------------------------
if (nzchar(opt$leads)) {
  lf <- spl(opt$leads); lf <- lf[file.exists(lf)]
  if (!length(lf)) {
    warning("--leads: none of the files exists; no lead table written", call. = FALSE)
  } else {
    L <- rbindlist(lapply(lf, function(f) {
      x <- fread(f, select = c("MARKER", "CHR", "POS", "P_manta_meta"))
      x[, source := basename(dirname(normalizePath(f)))]
    }))
    A <- L[is.finite(P_manta_meta) & P_manta_meta < opt[["lead-thresh"]]][order(P_manta_meta)]
    A[, tested := MARKER %in% res$MARKER]            # tested in both sexes
    L <- A[!duplicated(MARKER)]
    ## Greedy distance clumping across strata: smallest p first, drop anything
    ## within clump-kb of a lead already kept on the same chromosome
    w <- opt[["clump-kb"]] * 1000; kept <- integer()
    for (i in seq_len(nrow(L)))
      if (!any(L$CHR[kept] == L$CHR[i] & abs(L$POS[kept] - L$POS[i]) <= w)) kept <- c(kept, i)
    L <- L[kept]
    out_l <- if (nzchar(opt[["leads-out"]])) opt[["leads-out"]] else sub("(\\.tsv)?(\\.gz)?$", "_leads.tsv", opt$out)
    if (!nrow(L)) {
      cat(sprintf("[INFO] No variant with P_manta_meta < %g in the --leads files; no lead table written\n",
                  opt[["lead-thresh"]]))
    } else {
      ## A lead not tested in both sexes (e.g. filtered out in one sex) is replaced by
      ## the most significant variant of the same locus that was: same stratum,
      ## P_manta_meta < --lead-thresh, within --clump-kb of the lead
      L[, `:=`(MARKER_tested = NA_character_, P_assoc_tested = NA_real_)]
      for (i in seq_len(nrow(L))) {
        cand <- A[tested & source == L$source[i] & CHR == L$CHR[i] & abs(POS - L$POS[i]) <= w]
        if (nrow(cand)) set(L, i, c("MARKER_tested", "P_assoc_tested"), list(cand$MARKER[1], cand$P_manta_meta[1]))
      }
      L[, proxy_dist_kb := ifelse(!is.na(MARKER_tested) & MARKER_tested != MARKER,
                                  round((as.integer(sub("^[^:]*:([^:]*):.*", "\\1", MARKER_tested)) - POS) / 1000, 1),
                                  NA_real_)]
      setnames(L, c("P_manta_meta", "source"), c("P_assoc", "lead_stratum"))
      R2 <- res[, !c("CHR", "POS")]; setnames(R2, "MARKER", "MARKER_tested")
      Lr <- merge(L[, .(MARKER, CHR, POS, lead_stratum, P_assoc, MARKER_tested, P_assoc_tested, proxy_dist_kb)],
                  R2, by = "MARKER_tested", all.x = TRUE)
      nL <- nrow(Lr); nT <- sum(is.finite(Lr$P_manta_diff))    # Bonferroni over the loci actually tested
      Lr[, `:=`(P_manta_diff_bonf = pmin(1, P_manta_diff * nT), P_wald_diff_bonf = pmin(1, P_wald_diff * nT),
                n_leads = nL, n_tested = nT)]
      setcolorder(Lr, c("MARKER", "CHR", "POS", "lead_stratum", "P_assoc", "MARKER_tested", "P_assoc_tested",
                        "proxy_dist_kb", "P_manta_diff", "P_manta_diff_bonf", "P_wald_diff", "P_wald_diff_bonf",
                        "n_leads", "n_tested"))
      Lr <- Lr[order(P_assoc)]
      fwrite(Lr, out_l, sep = "\t")
      cat(sprintf("[INFO] %d lead loci (P_manta_meta < %g, %d kb clumps): %d tested as the lead, %d through the best tested variant of the locus, %d not testable; -> %s\n",
                  nL, opt[["lead-thresh"]], opt[["clump-kb"]], sum(Lr$MARKER_tested == Lr$MARKER, na.rm = TRUE),
                  sum(!is.na(Lr$proxy_dist_kb)), sum(is.na(Lr$MARKER_tested)), out_l))
    }
  }
}
