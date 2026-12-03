#!/usr/bin/env Rscript
## =============================================================================
## 07b_meta_postprocess.R — Step VII post-processing, as Step IV for one cohort:
##   1. top N variants by P_manta_meta (or --pval-col) -> top_<N>_snps.tsv
##   2. rsID from dbSNP                        -> top_<N>_snps_rsid.tsv
##   3. Manhattan, QQ and regional plots (04_plot_manhattan.R) -> plots/
## The meta-analysis has no REF/ALT, only the two alleles (EA, NEA; the marker
## sorts them alphabetically), so a dbSNP record matches when one allele is its
## REF and the other is among its ALTs (Step IV's bcftools annotate needs REF/ALT).
##
##   Rscript 07b_meta_postprocess.R --input meta_manta.tsv.gz --out-dir DIR \
##       --run-name meta_ALFA-AMYPAD [--dbsnp dbsnp.vcf.gz] [--top-n 1000] [plot options]
## =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--input",           type = "character", help = "meta_manta.tsv.gz from meta_manta.R"),
  make_option("--out-dir",         type = "character", help = "output folder (plots go to <out-dir>/plots)"),
  make_option("--run-name",        type = "character", default = "meta", help = "label for file names and titles"),
  make_option("--dbsnp",           type = "character", default = "", help = "dbSNP VCF (indexed; local or URL); empty = no rsIDs"),
  make_option("--top-n",           type = "integer",   default = 1000L),
  make_option("--genome-build",    type = "character", default = "GRCh38"),
  make_option("--gw-thresh",       type = "double",    default = 5e-8),
  make_option("--sug-thresh",      type = "double",    default = 1e-5),
  make_option("--top-label-n",     type = "integer",   default = 20L),
  make_option("--regional-window", type = "integer",   default = 2000000L),
  make_option("--pval-col",        type = "character", default = "P_manta_meta",
              help = "p-value column to rank and plot (P_manta_diff for meta_sexdiff.R output) [%default]")
)))
PCOL <- opt[["pval-col"]]
od <- opt[["out-dir"]]; dir.create(file.path(od, "plots"), recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
N <- opt[["top-n"]]

## ---- 1. top N ---------------------------------------------------------------
m <- fread(opt$input, showProgress = FALSE)
top <- head(m[is.finite(get(PCOL))][order(get(PCOL))], N)
rm(m); invisible(gc())
f_top <- file.path(od, sprintf("top_%d_snps.tsv", N))
fwrite(top, f_top, sep = "\t")
cat(sprintf("[INFO] Top %d variants by %s -> %s\n", nrow(top), PCOL, f_top))

## ---- 2. rsID -----------------------------------------------------------------
f_rs <- file.path(od, sprintf("top_%d_snps_rsid.tsv", N))
db <- opt$dbsnp
if (nzchar(db) && (grepl("^(https?|ftp)://", db) || file.exists(db)) && nzchar(Sys.which("bcftools"))) {
  ## dbSNP from NCBI names contigs NC_0000NN.v; the analysis uses 1..22
  ctg <- system2("tabix", c("-l", shQuote(db)), stdout = TRUE)
  k   <- ifelse(grepl("^NC_0000[0-9][0-9]\\.", ctg), as.character(as.integer(substr(ctg, 8, 9))), sub("^chr", "", ctg))
  map <- setNames(ctg, k)
  chr <- sub("^chr", "", as.character(top$CHR))
  reg <- unique(data.table(c = map[chr], s = top$POS))[!is.na(c)][order(c, s)]
  f_reg <- tempfile(fileext = ".tsv"); fwrite(reg[, .(c, s, s)], f_reg, sep = "\t", col.names = FALSE)
  q <- system2("bcftools", c("query", "-R", f_reg, "-f", shQuote("%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n"), shQuote(db)),
               stdout = TRUE)
  unlink(f_reg)
  d <- if (length(q)) fread(text = q, header = FALSE, col.names = c("c", "POS", "ID", "REF", "ALT"),
                            colClasses = "character") else data.table(c = character(), POS = character(),
                            ID = character(), REF = character(), ALT = character())
  d[, CHR := names(map)[match(c, map)]][, POS := as.integer(POS)]
  x <- merge(data.table(i = seq_len(nrow(top)), CHR = chr, POS = top$POS, EA = top$EA, NEA = top$NEA),
             d[, .(CHR, POS, ID, REF, ALT)], by = c("CHR", "POS"))
  if (nrow(x)) x <- x[mapply(function(r, a, e, n) (r == n && e %in% a) || (r == e && n %in% a),
                             x$REF, strsplit(x$ALT, ",", fixed = TRUE), x$EA, x$NEA)]
  rs <- x[, .(rsID = ID[1]), by = i]
  top <- cbind(rsID = "", top); top[rs$i, rsID := rs$rsID]
  cat(sprintf("[INFO] rsID found for %d of %d variants (dbSNP: %s)\n", sum(nzchar(top$rsID)), nrow(top), db))
} else {
  top <- cbind(rsID = "", top)
  cat("[WARN] No rsIDs: dbSNP not given or not found, or bcftools/tabix not in PATH\n")
}
fwrite(top, f_rs, sep = "\t")

## ---- 3. plots (same script and settings as Step IV) ------------------------
rc <- system2("Rscript", c(file.path(here, "04_plot_manhattan.R"),
  "--input", shQuote(opt$input), "--top-file", shQuote(f_rs), "--output-dir", shQuote(file.path(od, "plots")),
  "--run-name", shQuote(opt[["run-name"]]), "--pval-col", PCOL, "--genome-build", opt[["genome-build"]],
  "--gw-thresh", opt[["gw-thresh"]], "--sug-thresh", opt[["sug-thresh"]],
  "--top-label-n", opt[["top-label-n"]], "--regional-window", opt[["regional-window"]]))
if (rc != 0) stop("04_plot_manhattan.R failed (exit ", rc, ")", call. = FALSE)
