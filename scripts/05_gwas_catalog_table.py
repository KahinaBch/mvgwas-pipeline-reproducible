#!/usr/bin/env python3
"""
05_gwas_catalog_table.py  —  PNG table of the lead loci of a GWAS Catalog report

Reads a gwas_catalog_<stratum>.md written by 05_gwas_catalog.py (Step V or VII)
and draws one row per lead locus: rsID, position, GWAS p-value and, when the lead
SNP is already in the GWAS Catalog, its previous associations (trait, catalog
p-value, PubMed ID; strongest first). Loci without an entry are marked novel.

With --catalog (the same local GWAS Catalog file as the report), a last column
lists the catalog SNPs within the report's region window (±250 kb by default)
reported for a trait of interest: white matter hyperintensities by default
(--trait-regex / --trait-label to change it). All catalog rows are searched, not
only the 5 strongest nearby SNPs the report lists.

Usage:
  python3 05_gwas_catalog_table.py gwas_catalog_combined.md [more .md ...] \\
      [--catalog gwas-catalog-associations_ontology-annotated-full.zip] \\
      [--max-assoc 3] [--out table.png]
Default output: <report>_table.png next to each report.
"""

import argparse
import csv
import importlib.util
import math
import os
import re
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREEN, GREY, INK, RULE, BLUE = "#E8F3EC", "#6B6B6B", "#1F1F1F", "#BDBDBD", "#1F4E79"
WMH_REGEX = r"white matter hyperintens|white matter lesion|leukoaraiosis"


def parse_report(path: str) -> dict:
    """Title, p-value column name, catalog source, region window and loci (with direct associations)."""
    txt = open(path, encoding="utf-8").read()
    title = re.search(r"^# GWAS Catalog Mapping — (.+)$", txt, re.M)
    src = re.search(r"^\*Source: (.+?)\*", txt, re.M)
    win = re.search(r"region window: (\d+) kb", txt)
    loci = []
    for sec in re.split(r"^### Locus \d+: ", txt, flags=re.M)[1:]:
        head = re.match(r"(\S+)\s+—\s+CHR(\w+):([\d,]+)", sec)
        pv = re.search(r"^- \*\*(\S+)\*\*: `([^`]+)`", sec, re.M)
        assoc = []
        m = re.search(r"\*\*Direct associations \(\d+\):\*\*(.*?)(?:\n\n\*\*|\Z)", sec, re.S)
        if m:
            for row in m.group(1).splitlines():
                cells = [c.strip() for c in row.strip().strip("|").split("|")]
                if len(cells) == 4 and cells[0] not in ("Trait", "") and not cells[0].startswith("-"):
                    assoc.append({"trait": cells[0], "p": cells[1], "pmid": cells[2], "gcst": cells[3]})
        loci.append({"rsid": head.group(1), "chr": head.group(2), "pos": head.group(3),
                     "pcol": pv.group(1), "p": float(pv.group(2)), "assoc": assoc, "near": []})
    return {"title": title.group(1) if title else os.path.basename(path),
            "source": src.group(1) if src else "", "window_kb": int(win.group(1)) if win else 250,
            "loci": loci}


def find_nearby(catalog: str, reports: list[dict], regex: str):
    """One pass over the catalog: for every lead locus of every report, the catalog SNPs
    within the report's window whose trait matches regex (strongest association per SNP)."""
    spec = importlib.util.spec_from_file_location(
        "gwas_catalog", os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_gwas_catalog.py"))
    gc = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc)
    pat = re.compile(regex, re.I)
    by_chr: dict[str, list] = {}
    for rep in reports:
        w = rep["window_kb"] * 1000
        for l in rep["loci"]:
            pos = int(l["pos"].replace(",", ""))
            by_chr.setdefault(l["chr"], []).append((l, pos - w, pos + w, pos))
    fh, label = gc.open_catalog(catalog)
    with fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            trait = (row.get("MAPPED_TRAIT") or "").strip() or (row.get("DISEASE/TRAIT") or "").strip()
            reported = (row.get("DISEASE/TRAIT") or "").strip()
            if not (pat.search(trait) or pat.search(reported)):
                continue
            ids  = [s for s in gc._ID_SPLIT.split((row.get("SNPS") or "").strip()) if s]
            chrs = gc._ID_SPLIT.split((row.get("CHR_ID") or "").strip())
            poss = gc._ID_SPLIT.split((row.get("CHR_POS") or "").strip())
            mlog = gc._float(row.get("PVALUE_MLOG"))
            if len(chrs) != len(poss):
                continue
            for k, (c, ps) in enumerate(zip(chrs, poss)):
                if c not in by_chr or not ps.isdigit():
                    continue
                p = int(ps)
                rs = ids[k] if len(ids) == len(chrs) else (ids[0] if ids else "?")
                for l, lo, hi, lead in by_chr[c]:
                    if lo <= p <= hi:
                        hit = next((h for h in l["near"] if h["rsid"] == rs), None)
                        if hit is None:
                            l["near"].append({"rsid": rs, "dist": p - lead, "mlog": mlog,
                                              "trait": reported or trait, "n": 1})
                        else:
                            hit["n"] += 1
                            if mlog > hit["mlog"]:
                                hit["mlog"], hit["trait"] = mlog, reported or trait
    for rep in reports:
        for l in rep["loci"]:
            l["near"].sort(key=lambda h: -h["mlog"] if not math.isnan(h["mlog"]) else math.inf)
    return label


def sci(x: float) -> str:
    """2.41e-07 -> $2.4\\times10^{-7}$"""
    m, e = f"{x:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def sci_mlog(mlog: float) -> str:
    """-log10 p -> $m\\times10^{e}$ (catalog p-values can underflow as floats)."""
    if math.isnan(mlog):
        return "?"
    x = -mlog; e = math.floor(x)
    return rf"${10 ** (x - e):.1f}\times10^{{{e}}}$"


def catalog_p(s: str) -> str:
    """'3.00 × 10<sup>-8</sup>' (as written by 05_gwas_catalog.py) -> mathtext."""
    m = re.match(r"([\d.]+)\s*×\s*10<sup>(-?\d+)</sup>", s)
    return rf"${float(m.group(1)):.1f}\times10^{{{m.group(2)}}}$" if m else s


def esc(s: str) -> str:
    return s.replace("$", r"\$")


def kb(d: int) -> str:
    return "at lead SNP" if d == 0 else f"{'+' if d > 0 else '−'}{abs(d) / 1000:.0f} kb"


def draw(rep: dict, out: str, max_assoc: int, near_label: str | None):
    loci = rep["loci"]
    show_near = near_label is not None
    # one text line per association shown (+1 for "… more"); wrapped traits take more
    rows = []
    for l in loci:
        # one entry per trait and paper (the catalog lists some twice, e.g. one per
        # study accession of the same paper); the report is sorted strongest first
        seen, uniq = set(), []
        for a in l["assoc"]:
            k = (a["trait"].lower(), a["pmid"])
            if k not in seen:
                seen.add(k); uniq.append(a)
        l["assoc"] = uniq
        lines = []
        for a in l["assoc"][:max_assoc]:
            w = textwrap.wrap(a["trait"], 44 if show_near else 52) or ["?"]
            lines.append((w, catalog_p(a["p"]), a["pmid"]))
        more = max(0, len(l["assoc"]) - max_assoc)
        n_left = sum(len(w) for w, _, _ in lines) + (1 if more else 0)
        n_right = (min(len(l["near"]), 2) + (1 if len(l["near"]) > 2 else 0)) if show_near else 0
        rows.append((l, lines, more, max(1, n_left, n_right)))

    LH = 0.21                                   # inches per text line
    head_h, pad = 0.42, 0.10
    body_h = sum(n * LH + 2 * pad for *_, n in rows)
    W = 15.8 if show_near else 13.0
    H = 0.75 + head_h + body_h + (0.75 if show_near else 0.55)
    fig = plt.figure(figsize=(W, H), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

    if show_near:
        x = {"n": 0.30, "rs": 0.65, "pos": 1.95, "p": 3.55, "trait": 4.95, "cp": 9.25, "pmid": 10.65, "near": 11.95}
    else:
        x = {"n": 0.30, "rs": 0.65, "pos": 1.95, "p": 3.55, "trait": 5.00, "cp": 10.05, "pmid": 11.55}
    n_new = sum(1 for l in loci if not l["assoc"])
    n_near = sum(1 for l in loci if l["near"])
    ax.text(0.30, 0.38, f"Lead loci and previous GWAS Catalog entries — {rep['title']}",
            fontsize=13, fontweight="bold", color=INK, va="center")
    sub = (f"{len(loci)} lead SNPs (one per locus); {len(loci) - n_new} already in the GWAS Catalog, "
           f"{n_new} novel. Catalog associations of the exact lead SNP, strongest first.")
    if show_near:
        sub += f" {n_near} loci have {near_label} catalog SNPs within ±{rep['window_kb']} kb."
    ax.text(0.30, 0.64, sub, fontsize=9, color=GREY, va="center")

    y = 0.80
    heads = [("n", "#"), ("rs", "Lead SNP"), ("pos", "Position (GRCh38)"),
             ("p", f"P ({loci[0]['pcol'] if loci else 'GWAS'})"),
             ("trait", "Previous GWAS Catalog association"), ("cp", "Catalog P"), ("pmid", "PubMed ID")]
    if show_near:
        heads.append(("near", f"Nearby {near_label} SNPs (±{rep['window_kb']} kb)"))
    for key, lab in heads:
        ax.text(x[key], y + head_h / 2, lab, fontsize=9.5, fontweight="bold",
                color=BLUE if key == "near" else INK, va="center")
    y += head_h
    ax.plot([0.2, W - 0.2], [y, y], color=INK, lw=1.0)

    for i, (l, lines, more, n) in enumerate(rows, 1):
        h = n * LH + 2 * pad
        if l["assoc"]:
            ax.add_patch(Rectangle((0.2, y), (x["near"] - 0.15 if show_near else W - 0.2) - 0.2, h,
                                   color=GREEN, zorder=0, lw=0))
        ty = y + pad + LH / 2
        ax.text(x["n"], ty, str(i), fontsize=9, color=GREY, va="center")
        ax.text(x["rs"], ty, l["rsid"], fontsize=9, color=INK, va="center",
                fontweight="bold" if l["assoc"] else "normal")
        ax.text(x["pos"], ty, f"chr{l['chr']}:{l['pos']}", fontsize=9, color=INK, va="center")
        ax.text(x["p"], ty, sci(l["p"]), fontsize=9, color=INK, va="center")
        if show_near:
            ny = ty
            if not l["near"]:
                ax.text(x["near"], ny, "—", fontsize=9, color=GREY, va="center")
            for hit in l["near"][:2]:
                ax.text(x["near"], ny, f"{hit['rsid']}  {kb(hit['dist'])}  " + sci_mlog(hit["mlog"]),
                        fontsize=9, color=BLUE, va="center")
                ny += LH
            if len(l["near"]) > 2:
                ax.text(x["near"], ny, f"+ {len(l['near']) - 2} more SNPs", fontsize=8.5,
                        color=GREY, va="center", style="italic")
        if not lines:
            ax.text(x["trait"], ty, "novel — no catalog entry for this SNP", fontsize=9,
                    color=GREY, va="center", style="italic")
        for w, cp, pmid in lines:
            ax.text(x["cp"], ty, cp, fontsize=9, color=INK, va="center")
            ax.text(x["pmid"], ty, pmid, fontsize=9, color=INK, va="center")
            for part in w:
                ax.text(x["trait"], ty, esc(part), fontsize=9, color=INK, va="center")
                ty += LH
        if more:
            ax.text(x["trait"], ty, f"+ {more} more catalog association{'s' if more > 1 else ''}",
                    fontsize=8.5, color=GREY, va="center", style="italic")
        y += h
        ax.plot([0.2, W - 0.2], [y, y], color=RULE, lw=0.5)

    foot = esc(re.sub(r"\s*\(https?://[^)]*\)", "", rep["source"])) if rep["source"] else ""
    if show_near:
        ax.text(0.30, y + 0.30, f"Nearby {near_label} SNPs: catalog associations whose trait matches "
                f"'{rep['near_regex']}'; distance from the lead SNP and strongest catalog P per SNP. "
                "Nearby SNPs are not necessarily in LD with the lead SNP.", fontsize=8, color=GREY, va="center")
        y += 0.25
    if foot:
        ax.text(0.30, y + 0.30, foot, fontsize=8, color=GREY, va="center")
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"{out}: {len(loci)} loci, {len(loci) - n_new} with catalog entries"
          + (f", {n_near} with nearby {near_label} SNPs" if show_near else ""))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reports", nargs="+", help="gwas_catalog_<stratum>.md file(s)")
    ap.add_argument("--catalog", default="", help="GWAS Catalog file: adds the nearby-trait column")
    ap.add_argument("--trait-regex", default=WMH_REGEX, help=f"traits for that column ['{WMH_REGEX}']")
    ap.add_argument("--trait-label", default="WMH", help="column label for those traits [WMH]")
    ap.add_argument("--max-assoc", type=int, default=3, help="associations shown per locus [3]")
    ap.add_argument("--out", default="", help="output PNG (one report only)")
    a = ap.parse_args()
    reps = [parse_report(r) for r in a.reports]
    if a.catalog:
        label = find_nearby(a.catalog, reps, a.trait_regex)
        print(f"Nearby '{a.trait_regex}' SNPs from {label}")
        for rep in reps:
            rep["near_regex"] = a.trait_regex
    for r, rep in zip(a.reports, reps):
        out = a.out if a.out and len(a.reports) == 1 else os.path.splitext(r)[0] + "_table.png"
        draw(rep, out, a.max_assoc, a.trait_label if a.catalog else None)


if __name__ == "__main__":
    main()
