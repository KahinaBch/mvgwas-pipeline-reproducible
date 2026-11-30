#!/usr/bin/env python3
"""
05_magma_prep.py  —  Prepare MAGMA input files from a merged mvGWAS results file.

Produces:
  --snp-loc  : SNP  CHR  BP        (for magma --annotate)
  --pval-out : SNP  P  [N]          (for magma --pval; N with --n-col, then use ncol=N)

Only rows with a proper rsID (starts with 'rs') and a valid numeric p-value
are written.  Chromosome prefixes ('chr') are stripped automatically.
The input may be gzipped. An rsID found on more than one row (e.g. two
alleles at one position) is left out: MAGMA needs one p-value per SNP.

Usage:
  python3 05_magma_prep.py \\
      --merged-results results/mvgwas_merged.tsv \\
      --pval-col       P_manta \\
      --snp-loc        magma/input/snp_loc.txt \\
      --pval-out       magma/input/pval.txt \\
      [--id-col rsID] [--n-col N]
"""

import argparse
import collections
import csv
import gzip
import os
import sys


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--merged-results", required=True,
                    help="Merged GWAS TSV, may be gzipped (rsID, CHR, POS and p-value columns)")
    ap.add_argument("--pval-col",       default="P_manta",
                    help="Name of the p-value column (default: P_manta)")
    ap.add_argument("--snp-loc",        required=True,
                    help="Output path for the SNP-location file (SNP CHR BP)")
    ap.add_argument("--pval-out",       required=True,
                    help="Output path for the p-value file (SNP P [N])")
    ap.add_argument("--id-col",         default="",
                    help="rsID column (default: auto-detect RSID/ID/SNP)")
    ap.add_argument("--n-col",          default="",
                    help="Per-SNP sample size column, written as N (default: none)")
    return ap.parse_args()


def _detect(header: list[str], candidates: list[str]) -> str | None:
    up = {h.upper(): h for h in header}
    for c in candidates:
        if c.upper() in up:
            return up[c.upper()]
    return None


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def run(args):
    os.makedirs(os.path.dirname(os.path.abspath(args.snp_loc)),  exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.pval_out)), exist_ok=True)

    rows = []
    skip_rsid = skip_pval = 0
    with _open(args.merged_results) as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        header = reader.fieldnames or []

        # Detect column names (case-insensitive, with fallbacks)
        chr_col  = _detect(header, ["CHR", "CHROM", "#CHROM", "chromosome"])
        pos_col  = _detect(header, ["POS", "BP", "POSITION", "start"])
        id_col   = _detect(header, [args.id_col] if args.id_col else
                           ["RSID", "RS_ID", "ID", "SNP", "variant_id"])
        n_col    = _detect(header, [args.n_col]) if args.n_col else None
        pval_col = _detect(header, [args.pval_col]) or \
            next((h for h in header if args.pval_col.lower() in h.lower()), None)

        if pval_col is None or (args.n_col and n_col is None):
            print(f"ERROR: column '{args.pval_col if pval_col is None else args.n_col}' "
                  f"not found.\nAvailable columns: {header}", file=sys.stderr)
            sys.exit(1)

        print(f"Column map:  CHR={chr_col}  POS={pos_col}  "
              f"ID={id_col}  P={pval_col}  N={n_col}", flush=True)

        for row in reader:
            rsid = (row.get(id_col, "") if id_col else "").strip()
            if not rsid or not rsid.lower().startswith("rs"):
                skip_rsid += 1
                continue
            praw = (row.get(pval_col, "") or "").strip()
            try:
                float(praw)
            except ValueError:
                skip_pval += 1
                continue
            chrom = (row.get(chr_col, "") if chr_col else "").replace("chr", "").strip()
            bp    = (row.get(pos_col, "") if pos_col else "").strip()
            n     = (row.get(n_col, "") or "").strip() if n_col else None
            rows.append((rsid, chrom, bp, praw, n))

    count = collections.Counter(r[0] for r in rows)
    dup = sum(1 for r in rows if count[r[0]] > 1)
    with open(args.snp_loc, "w") as fsnp, open(args.pval_out, "w") as fpval:
        fsnp.write("SNP\tCHR\tBP\n")
        fpval.write("SNP\tP\tN\n" if n_col else "SNP\tP\n")
        written = 0
        for rsid, chrom, bp, p, n in rows:
            if count[rsid] > 1:
                continue
            fsnp.write(f"{rsid}\t{chrom}\t{bp}\n")
            fpval.write(f"{rsid}\t{p}\t{n}\n" if n_col else f"{rsid}\t{p}\n")
            written += 1

    print(f"\nDone.")
    print(f"  Written  (rsID + p-value) : {written:,}")
    print(f"  Skipped  (no/invalid rsID): {skip_rsid:,}")
    print(f"  Skipped  (no p-value)     : {skip_pval:,}")
    print(f"  Skipped  (rsID duplicated): {dup:,}")
    print(f"  SNP-loc  → {args.snp_loc}")
    print(f"  P-values → {args.pval_out}")


if __name__ == "__main__":
    run(parse_args())
