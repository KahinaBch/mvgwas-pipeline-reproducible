#!/usr/bin/env python3
"""
05_gwas_catalog.py  —  GWAS Catalog mapping for mvGWAS top SNPs

For each stratum's rsID-annotated top SNPs:
  1. Cluster SNPs into loci (same CHR, within --clump-kb of each other)
  2. Pick lead SNP per locus (lowest p-value)
  3. Look up the lead SNP in a local GWAS Catalog release → direct associations
  4. Look up catalog SNPs within ±--window-kb of the lead SNP → nearby catalog hits
  5. Write a Markdown report + TSV summary to --output-dir

The catalog is a local file (the EBI REST API used before, v1, was retired in
2025; v2 has no position-range search). Download once, e.g.
  https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip
(.zip, .tsv or .tsv.gz; GRCh38 positions). One pass over the file, keeping only
rows that match a lead SNP or fall in one of its windows.

Usage:
  python3 05_gwas_catalog.py \\
      --top-snps   results/top_1000_snps_rsid.tsv \\
      --catalog    gwas-catalog-associations_ontology-annotated-full.zip \\
      --output-dir gwas_catalog/combined \\
      --run-name   my_run \\
      --stratum    combined \\
      --pval-col   P_manta \\
      --max-p      1e-5 \\
      --clump-kb   500 \\
      --window-kb  250
"""

import argparse
import csv
import gzip
import io
import math
import os
import re
import sys
import time
import zipfile

csv.field_size_limit(sys.maxsize)
_ID_SPLIT = re.compile(r"\s*(?:;|,|\sx\s)\s*")   # "rs1; rs2", "rs1 x rs2" (haplotypes, interactions)


# ──────────────────────────────────────────────────────────────────────────────
def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--top-snps",   required=True,
                    help="rsID-annotated top SNPs TSV (output of Step IV)")
    ap.add_argument("--catalog",    default="",
                    help="GWAS Catalog associations file (.zip, .tsv or .tsv.gz)")
    ap.add_argument("--output-dir", required=True,
                    help="Directory to write the markdown report and TSV")
    ap.add_argument("--run-name",   required=True)
    ap.add_argument("--stratum",    default="combined")
    ap.add_argument("--pval-col",   default="P_manta",
                    help="Column name for the p-value to sort by")
    ap.add_argument("--max-p",      type=float, default=0,
                    help="Query every locus whose lead SNP has p below this (e.g. the "
                         "suggestive threshold 1e-5); overrides --top-n")
    ap.add_argument("--top-n",      type=int, default=20,
                    help="Number of top lead loci to query when --max-p is not set (default: 20)")
    ap.add_argument("--clump-kb",   type=float, default=500,
                    help="Locus clumping window in kb (default: 500)")
    ap.add_argument("--window-kb",  type=float, default=250,
                    help="Region context window in kb around each lead SNP (default: 250)")
    return ap.parse_args()


# ──────────────────────────────────────────────────────────────────────────────
def open_catalog(path: str) -> tuple[io.TextIOBase, str]:
    """Open the catalog TSV (inside a .zip, gzipped or plain); also return a release label."""
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        info = next(i for i in z.infolist() if i.filename.endswith(".tsv"))
        label = f"{info.filename} ({'%04d-%02d-%02d' % info.date_time[:3]})"
        return io.TextIOWrapper(z.open(info), encoding="utf-8", errors="replace"), label
    label = f"{os.path.basename(path)} ({time.strftime('%Y-%m-%d', time.localtime(os.path.getmtime(path)))})"
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace"), label
    return open(path, encoding="utf-8", errors="replace"), label


def _float(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def scan_catalog(path: str, leads: list[dict], window_kb: float) -> tuple[list, list, str]:
    """One pass over the catalog. For each lead {rsid, chr, pos} return its direct
    associations (same rsID) and the catalog SNPs within ±window_kb (by GRCh38 CHR_POS)."""
    w = int(window_kb * 1000)
    by_rsid: dict[str, list[int]] = {}
    by_chr: dict[str, list[tuple[int, int, int]]] = {}
    for i, l in enumerate(leads):
        if l["rsid"].startswith("rs"):
            by_rsid.setdefault(l["rsid"], []).append(i)
        by_chr.setdefault(l["chr"], []).append((i, l["pos"] - w, l["pos"] + w))
    direct = [[] for _ in leads]
    region = [{} for _ in leads]

    fh, label = open_catalog(path)
    with fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ids  = [s for s in _ID_SPLIT.split((row.get("SNPS") or "").strip()) if s]
            chrs = _ID_SPLIT.split((row.get("CHR_ID") or "").strip())
            poss = _ID_SPLIT.split((row.get("CHR_POS") or "").strip())
            trait = (row.get("MAPPED_TRAIT") or "").strip() or (row.get("DISEASE/TRAIT") or "?").strip()
            # -log10 p: P-VALUE underflows to 0 for the strongest hits (e.g. 1E-400)
            p = _float(row.get("PVALUE_MLOG"))
            if math.isnan(p):
                pv = _float(row.get("P-VALUE"))
                p = -math.log10(pv) if pv > 0 else float("nan")
            assoc = {"trait": trait, "pvalue": p, "pmid": row.get("PUBMEDID") or "?",
                     "gcst": row.get("STUDY ACCESSION") or "?", "gene": row.get("MAPPED_GENE") or ""}
            for s in set(ids):
                for i in by_rsid.get(s, ()):
                    direct[i].append(assoc)
            if len(chrs) == len(poss):
                for k, (c, ps) in enumerate(zip(chrs, poss)):
                    if c not in by_chr or not ps.isdigit():
                        continue
                    pos = int(ps)
                    rs = ids[k] if len(ids) == len(chrs) else (ids[0] if ids else "?")
                    for i, lo, hi in by_chr[c]:
                        if lo <= pos <= hi:
                            h = region[i].setdefault(rs, {"rsid": rs, "pos": pos, "n_assoc": 0,
                                                          "best_p": float("-inf"), "trait": trait})
                            h["n_assoc"] += 1
                            if p > h["best_p"]:          # largest -log10 p = strongest
                                h["best_p"], h["trait"] = p, trait
    for d in direct:
        d.sort(key=lambda a: -a["pvalue"] if not math.isnan(a["pvalue"]) else float("inf"))
    return direct, [list(r.values()) for r in region], label


# ──────────────────────────────────────────────────────────────────────────────
def _detect_col(header: list[str], candidates: list[str]) -> str | None:
    upper = {h.upper(): h for h in header}
    for c in candidates:
        if c.upper() in upper:
            return upper[c.upper()]
    return None


def load_top_snps(path: str, pval_col: str) -> tuple[list, str | None, str | None, str | None]:
    """Read TSV, return rows sorted ascending by pval_col; also return detected column names."""
    rows = []
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        chr_col = _detect_col(header, ["CHR", "CHROM", "#CHROM", "chromosome"])
        pos_col = _detect_col(header, ["POS", "BP", "POSITION", "start"])
        # rsID first: Step IV tables also have ID = CHR:POS, which is not an rsID
        id_col  = _detect_col(header, ["RSID", "RS_ID", "SNP", "ID", "variant_id"])
        # Detect the actual pval column name (case-insensitive partial match as fallback)
        pval_col_actual = _detect_col(header, [pval_col]) or \
            next((h for h in header if pval_col.lower() in h.lower()), None)
        if pval_col_actual is None:
            print(f"ERROR: p-value column '{pval_col}' not found in {path}.\n"
                  f"Available columns: {header}", file=sys.stderr)
            sys.exit(1)
        for row in reader:
            try:
                p = float(row.get(pval_col_actual, "") or "nan")
            except ValueError:
                p = float("nan")
            row["_pval"] = p
            rows.append(row)
    rows = [r for r in rows if not math.isnan(r["_pval"]) and r["_pval"] > 0]
    rows.sort(key=lambda r: r["_pval"])
    return rows, chr_col, pos_col, id_col


def clump_loci(rows: list, chr_col: str, pos_col: str,
               clump_kb: float) -> list[dict]:
    """Greedy clumping: group rows into loci (same chr, within clump_kb bp)."""
    loci: list[dict] = []
    for row in rows:
        chrom = (row.get(chr_col, "") or "").replace("chr", "").strip()
        try:
            pos = int(row.get(pos_col, 0) or 0)
        except (ValueError, TypeError):
            continue
        placed = False
        for locus in loci:
            if locus["chr"] == chrom and abs(pos - locus["pos_max"]) <= clump_kb * 1000:
                locus["snps"].append(row)
                locus["pos_max"] = max(locus["pos_max"], pos)
                placed = True
                break
        if not placed:
            loci.append({"chr": chrom, "pos_max": pos, "snps": [row]})
    for locus in loci:
        locus["snps"].sort(key=lambda r: r["_pval"])
        locus["lead"] = locus["snps"][0]
    loci.sort(key=lambda l: l["lead"]["_pval"])
    return loci


def _fmt_p(mlog) -> str:
    """Catalog p-values are kept as -log10 p (no underflow for e.g. 1E-400)."""
    try:
        x = -float(mlog)
        if math.isnan(x) or math.isinf(x):
            return "?"
        exp = int(math.floor(x))
        return f"{10 ** (x - exp):.2f} × 10<sup>{exp}</sup>"
    except Exception:
        return str(mlog)


# ──────────────────────────────────────────────────────────────────────────────
def run(args):
    os.makedirs(args.output_dir, exist_ok=True)

    if not os.path.isfile(args.top_snps):
        print(f"ERROR: top SNPs file not found: {args.top_snps}", file=sys.stderr)
        sys.exit(1)

    # ── Catalog file ──────────────────────────────────────────────────────────
    if not args.catalog or not os.path.isfile(args.catalog):
        print(f"WARNING: GWAS Catalog file not found ('{args.catalog}'); set GWAS_CATALOG_FILE. "
              "Writing a placeholder report.", file=sys.stderr)
        _write_offline_report(args)
        return

    # ── Load SNPs ─────────────────────────────────────────────────────────────
    print(f"Loading top SNPs from: {args.top_snps}", flush=True)
    rows, chr_col, pos_col, id_col = load_top_snps(args.top_snps, args.pval_col)
    if not rows:
        print("ERROR: no valid rows found (check --pval-col)", file=sys.stderr)
        sys.exit(1)
    print(f"  {len(rows)} rows loaded  |  CHR={chr_col}  POS={pos_col}  ID={id_col}",
          flush=True)

    # ── Clump: all loci with lead p < --max-p, or else the top-N loci ─────────
    if args.max_p > 0:
        sel = [r for r in rows if r["_pval"] < args.max_p]
        if sel and len(sel) == len(rows):
            print(f"WARNING: all {len(rows)} SNPs of {args.top_snps} have p < {args.max_p:g}; "
                  "loci beyond the file may be missing (raise TOP_N_SNPS)", file=sys.stderr)
        loci = clump_loci(sel, chr_col or "CHR", pos_col or "POS", args.clump_kb)
    else:
        # Use extra headroom (10×top_n) before clumping so we get top_n distinct loci
        loci = clump_loci(rows[:min(args.top_n * 10, len(rows))],
                          chr_col or "CHR", pos_col or "POS", args.clump_kb)
        loci = loci[:args.top_n]
    print(f"  {len(loci)} distinct loci (clumped at {args.clump_kb:.0f} kb)", flush=True)
    if not loci:
        print(f"WARNING: no SNP with p < {args.max_p:g}; nothing to look up", file=sys.stderr)

    # ── Look up the lead SNPs in the catalog (one pass over the file) ─────────
    results = []
    for i, locus in enumerate(loci):
        lead  = locus["lead"]
        rsid  = (lead.get(id_col, "") if id_col else "").strip()
        chrom = ((lead.get(chr_col, "") if chr_col else "")
                 .replace("chr", "").strip())
        try:
            pos = int(lead.get(pos_col, 0) or 0)
        except (ValueError, TypeError):
            pos = 0
        pval = lead["_pval"]
        print(f"  [{i+1:2d}/{len(loci)}] {rsid or '(no rsID)':<15}  CHR{chrom}:{pos:,}  "
              f"P={pval:.2e}", flush=True)
        results.append({"rsid": rsid, "chr": chrom, "pos": pos, "pval": pval,
                        "n_locus": len(locus["snps"])})

    print(f"Scanning GWAS Catalog: {args.catalog}", flush=True)
    direct, region, args.catalog_label = scan_catalog(args.catalog, results, args.window_kb)
    for r, d, g in zip(results, direct, region):
        r["direct"], r["region_hits"] = d, g
    print(f"  release {args.catalog_label}: {sum(1 for d in direct if d)} of {len(results)} "
          f"lead SNPs have direct associations", flush=True)

    # ── Write TSV ─────────────────────────────────────────────────────────────
    tsv_path = os.path.join(args.output_dir,
                            f"gwas_catalog_{args.stratum}.tsv")
    with open(tsv_path, "w") as fh:
        fh.write("rsID\tCHR\tPOS\tP_GWAS\tN_locus_SNPs\t"
                 "N_direct_hits\tN_region_SNPs\tTop_trait\tTop_PMID\tTop_GCST\n")
        for r in results:
            d = r["direct"]
            top_trait = d[0]["trait"] if d else "Novel"
            top_pmid  = d[0]["pmid"]  if d else "—"
            top_gcst  = d[0]["gcst"]  if d else "—"
            fh.write(
                f"{r['rsid']}\t{r['chr']}\t{r['pos']}\t{r['pval']:.4e}\t"
                f"{r['n_locus']}\t{len(d)}\t{len(r['region_hits'])}\t"
                f"{top_trait}\t{top_pmid}\t{top_gcst}\n"
            )
    print(f"  TSV summary → {tsv_path}", flush=True)

    # ── Write Markdown report ─────────────────────────────────────────────────
    _write_md_report(args, results)


def _write_offline_report(args):
    """Minimal placeholder when the API is not reachable."""
    md_path = os.path.join(args.output_dir,
                           f"gwas_catalog_{args.stratum}.md")
    with open(md_path, "w") as fh:
        fh.write(f"# GWAS Catalog Mapping — {args.run_name} ({args.stratum})\n\n")
        fh.write(f"> **WARNING:** GWAS Catalog file not found (`{args.catalog}`). Download "
                 "`gwas-catalog-associations_ontology-annotated-full.zip` from "
                 "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/ and set "
                 "`GWAS_CATALOG_FILE` in the config.\n\n")
    print(f"  Placeholder report → {md_path}", flush=True)


def _selection(args) -> str:
    """'all loci with lead p < 1e-05' or 'the top 20 loci'."""
    return (f"all loci with lead p < {args.max_p:g}" if args.max_p > 0
            else f"the top {args.top_n} loci")


def _write_md_report(args, results: list[dict]):
    """Write full Markdown report."""
    md_path = os.path.join(args.output_dir,
                           f"gwas_catalog_{args.stratum}.md")
    n_novel   = sum(1 for r in results if not r["direct"])
    n_catalog = len(results) - n_novel

    with open(md_path, "w") as fh:
        fh.write(f"# GWAS Catalog Mapping — {args.run_name} ({args.stratum})\n\n")
        fh.write(f"**Date:** {time.strftime('%Y-%m-%d')}  \n")
        fh.write(f"**Stratum:** {args.stratum}  \n")
        fh.write(f"**Input file:** `{os.path.basename(args.top_snps)}`  \n")
        fh.write(f"**Lead SNPs queried:** {len(results)} "
                 f"({_selection(args)}, clumped at {args.clump_kb:.0f} kb)  \n\n")
        fh.write("---\n\n")

        # ── Method ────────────────────────────────────────────────────────────
        fh.write("## Method\n\n")
        fh.write(
            f"The lead SNPs of {_selection(args)} (one per locus, clumped at "
            f"{args.clump_kb:.0f} kb) were looked up in a local release of the "
            f"[EBI GWAS Catalog](https://www.ebi.ac.uk/gwas): `{args.catalog_label}`\n\n"
        )
        fh.write(
            "1. **Direct SNP lookup**: catalog associations whose `SNPS` include the lead rsID  \n"
        )
        fh.write(
            f"2. **Region context**: catalog SNPs within ±{args.window_kb:.0f} kb of the lead "
            "SNP (GRCh38 `CHR_POS`) — captures prior associations at nearby loci.\n\n"
        )
        fh.write("---\n\n")

        # ── Lead SNPs table ────────────────────────────────────────────────────
        fh.write("## Lead SNPs\n\n")
        fh.write(f"| # | rsID | CHR | POS | {args.pval_col} | "
                 f"Locus SNPs | Direct hits | ±{args.window_kb:.0f} kb catalog SNPs |\n")
        fh.write("|---|------|-----|-----|------------|-----------|------------|---|\n")
        for i, r in enumerate(results, 1):
            d_str = f"✅ {len(r['direct'])}" if r["direct"] else "❌ None"
            fh.write(
                f"| {i} | {r['rsid']} | {r['chr']} | {r['pos']:,} | "
                f"{r['pval']:.2e} | {r['n_locus']} | {d_str} | "
                f"{len(r['region_hits'])} |\n"
            )
        fh.write("\n---\n\n")

        # ── Results by locus ──────────────────────────────────────────────────
        fh.write("## Results by Locus\n\n")
        fh.write(
            f"**{n_novel}/{len(results)} lead SNPs are novel** "
            "(no direct GWAS Catalog entry).  \n"
        )
        if n_catalog:
            fh.write(
                f"**{n_catalog}/{len(results)} lead SNPs have prior catalog associations.**\n\n"
            )
        else:
            fh.write("\n")

        for i, r in enumerate(results, 1):
            fh.write(
                f"### Locus {i}: {r['rsid']}  —  "
                f"CHR{r['chr']}:{r['pos']:,}\n\n"
            )
            fh.write(f"- **{args.pval_col}**: `{r['pval']:.4e}`  \n")
            fh.write(f"- **Locus size**: {r['n_locus']} SNP(s) within "
                     f"{args.clump_kb:.0f} kb  \n")
            fh.write(
                f"- **Nearby GWAS Catalog SNPs** "
                f"(±{args.window_kb:.0f} kb): {len(r['region_hits'])}  \n\n"
            )
            if r["direct"]:
                fh.write(
                    f"**Direct associations ({len(r['direct'])}):**\n\n"
                )
                fh.write("| Trait | P-value | PMID | Study |\n")
                fh.write("|-------|---------|------|-------|\n")
                for a in r["direct"][:25]:
                    fh.write(
                        f"| {a['trait']} | {_fmt_p(a['pvalue'])} | "
                        f"{a['pmid']} | {a['gcst']} |\n"
                    )
                fh.write("\n")
            else:
                fh.write(
                    "**Direct associations: ❌ Novel** — this exact SNP "
                    "has no prior GWAS Catalog entry.\n\n"
                )
            if r["region_hits"]:
                top_region = sorted(r["region_hits"], key=lambda x: -x["best_p"])[:5]
                fh.write(
                    f"**Strongest nearby catalog variants (±{args.window_kb:.0f} kb):**  \n"
                )
                for h in top_region:
                    fh.write(f"- {h['rsid']} (pos {h['pos']:,}, {h['n_assoc']} assoc; "
                             f"strongest: {h['trait']}, P = {_fmt_p(h['best_p'])})  \n")
                fh.write("\n")

        # ── Summary table ─────────────────────────────────────────────────────
        fh.write("---\n\n")
        fh.write("## Summary Table\n\n")
        fh.write(
            f"| Locus | rsID | CHR:POS | {args.pval_col} | "
            "Direct hits | Top trait |\n"
        )
        fh.write("|-------|------|---------|------------|-------------|----------|\n")
        for r in results:
            top_trait = r["direct"][0]["trait"] if r["direct"] else "Novel"
            fh.write(
                f"| chr{r['chr']}:{r['pos']//1_000_000:.0f} Mb | "
                f"{r['rsid']} | {r['chr']}:{r['pos']:,} | "
                f"{r['pval']:.2e} | {len(r['direct'])} | {top_trait} |\n"
            )
        fh.write("\n")
        fh.write(
            f"*Source: EBI GWAS Catalog (https://www.ebi.ac.uk/gwas), local release "
            f"{args.catalog_label}*  \n"
        )
        fh.write(
            f"*Genome assembly: GRCh38, "
            f"clumping window: {args.clump_kb:.0f} kb, "
            f"region window: {args.window_kb:.0f} kb*\n"
        )

    print(f"  Markdown report → {md_path}", flush=True)
    print("Done.")


if __name__ == "__main__":
    run(parse_args())
