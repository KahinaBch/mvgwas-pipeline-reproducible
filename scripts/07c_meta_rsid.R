#!/usr/bin/env Rscript
## =============================================================================
## 07c_meta_rsid.R — genome-wide rsIDs for the meta-analysis (input for MAGMA)
## MAGMA matches SNPs to its LD reference (g1000_eur) by rsID, so every variant
## needs one, not only the top N of Step IV. One pass over a full dbSNP VCF
## (bcftools view -T: streams the file, keeps the meta-analysis positions), then
## a variant gets the rsID of the dbSNP record whose REF and one ALT are its two
## alleles, in either order (MARKER = CHR:POS:A1:A2, alleles sorted).
## Writes, per input: rsID CHR POS <pval-col> N, for variants with an rsID.
##
##   Rscript 07c_meta_rsid.R --inputs a/meta_manta.tsv.gz,b/meta_manta.tsv.gz \
##       --outputs a/magma/meta_rsid.tsv.gz,b/magma/meta_rsid.tsv.gz \
##       --dbsnp GCF_000001405.40.gz [--threads 4]
## =============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--inputs",   type = "character", help = "comma-separated meta_manta.tsv.gz"),
  make_option("--outputs",  type = "character", help = "comma-separated output files (same order)"),
  make_option("--dbsnp",    type = "character", help = "full dbSNP VCF (bgzipped + .tbi)"),
  make_option("--pval-col", type = "character", default = "P_manta_meta"),
  make_option("--threads",  type = "integer",   default = 4L)
)))
ins <- strsplit(opt$inputs, ",")[[1]]; outs <- strsplit(opt$outputs, ",")[[1]]
stopifnot(length(ins) == length(outs), file.exists(opt$dbsnp))
PC <- opt[["pval-col"]]

d <- lapply(ins, fread, select = c("MARKER", "CHR", "POS", PC, "N"), showProgress = FALSE)
pos <- unique(rbindlist(lapply(d, function(x) x[, .(CHR = sub("^chr", "", as.character(CHR)), POS)])))
cat(sprintf("[INFO] %d variant positions in %d file(s)\n", nrow(pos), length(ins)))

## dbSNP from NCBI names contigs NC_0000NN.v; the analysis uses 1..22
ctg <- system2("tabix", c("-l", shQuote(opt$dbsnp)), stdout = TRUE)
k   <- ifelse(grepl("^NC_0000[0-9][0-9]\\.", ctg), as.character(as.integer(substr(ctg, 8, 9))), sub("^chr", "", ctg))
map <- setNames(ctg, k)
pos[, c := map[CHR]]
f_t <- tempfile(fileext = ".tsv"); f_q <- tempfile(fileext = ".tsv")
fwrite(pos[!is.na(c)][order(c, POS), .(c, POS)], f_t, sep = "\t", col.names = FALSE)
t0 <- Sys.time()
rc <- system(sprintf("bcftools view --threads %d -T %s -Ou %s | bcftools query -f '%%CHROM\\t%%POS\\t%%ID\\t%%REF\\t%%ALT\\n' > %s",
                     opt$threads, f_t, shQuote(opt$dbsnp), f_q))
if (rc != 0) stop("bcftools failed (exit ", rc, ")", call. = FALSE)
db <- fread(f_q, header = FALSE, col.names = c("c", "POS", "ID", "REF", "ALT"), colClasses = c(POS = "integer"))
unlink(c(f_t, f_q))
cat(sprintf("[INFO] %d dbSNP records at those positions (%.1f min)\n", nrow(db),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

db[, CHR := names(map)[match(c, map)]]
s  <- strsplit(db$ALT, ",", fixed = TRUE)          # one row per ALT allele
db <- db[rep(seq_len(.N), lengths(s))][, ALT := unlist(s)]
db[, MARKER := paste(CHR, POS, pmin(REF, ALT), pmax(REF, ALT), sep = ":")]
rs <- db[, .(rsID = ID[1]), by = MARKER]          # first dbSNP record per variant

for (i in seq_along(ins)) {
  x <- merge(d[[i]], rs, by = "MARKER")
  dir.create(dirname(outs[i]), recursive = TRUE, showWarnings = FALSE)
  fwrite(x[, c("rsID", "CHR", "POS", PC, "N"), with = FALSE], outs[i], sep = "\t")
  cat(sprintf("[INFO] %s: rsID for %d of %d variants (%.1f%%) -> %s\n", ins[i], nrow(x), nrow(d[[i]]),
              100 * nrow(x) / nrow(d[[i]]), outs[i]))
}
