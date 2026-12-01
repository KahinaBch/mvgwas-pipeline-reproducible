#!/usr/bin/env python3
"""
05_gwas_catalog_table.py  —  PNG table of the lead loci of a GWAS Catalog report

Reads a gwas_catalog_<stratum>.md written by 05_gwas_catalog.py (Step V or VII)
and draws one row per lead locus: rsID, position, GWAS p-value and, when the lead
SNP is already in the GWAS Catalog, its previous associations (trait, catalog
p-value, PubMed ID; strongest first). Loci without an entry are marked novel.

Usage:
  python3 05_gwas_catalog_table.py gwas_catalog_combined.md [more .md ...] \\
      [--max-assoc 3] [--out table.png]
Default output: <report>_table.png next to each report.
"""

import argparse
import os
import re
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREEN, GREY, INK, RULE = "#E8F3EC", "#6B6B6B", "#1F1F1F", "#BDBDBD"


def parse_report(path: str) -> dict:
    """Title, p-value column name, catalog source and loci (with direct associations)."""
    txt = open(path, encoding="utf-8").read()
    title = re.search(r"^# GWAS Catalog Mapping — (.+)$", txt, re.M)
    src = re.search(r"^\*Source: (.+?)\*", txt, re.M)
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
                     "pcol": pv.group(1), "p": float(pv.group(2)), "assoc": assoc})
    return {"title": title.group(1) if title else os.path.basename(path),
            "source": src.group(1) if src else "", "loci": loci}


def sci(x: float) -> str:
    """2.41e-07 -> $2.4\\times10^{-7}$"""
    m, e = f"{x:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def catalog_p(s: str) -> str:
    """'3.00 × 10<sup>-8</sup>' (as written by 05_gwas_catalog.py) -> mathtext."""
    m = re.match(r"([\d.]+)\s*×\s*10<sup>(-?\d+)</sup>", s)
    return rf"${float(m.group(1)):.1f}\times10^{{{m.group(2)}}}$" if m else s


def esc(s: str) -> str:
    return s.replace("$", r"\$")


def draw(rep: dict, out: str, max_assoc: int):
    loci = rep["loci"]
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
            w = textwrap.wrap(a["trait"], 52) or ["?"]
            lines.append((w, catalog_p(a["p"]), a["pmid"]))
        more = len(l["assoc"]) - max_assoc
        rows.append((l, lines, more if more > 0 else 0))
    n_lines = [max(1, sum(len(w) for w, _, _ in ls) + (1 if mo else 0)) for _, ls, mo in rows]

    LH = 0.21                                   # inches per text line
    head_h, pad = 0.42, 0.10
    body_h = sum(n * LH + 2 * pad for n in n_lines)
    W, H = 13.0, 0.75 + head_h + body_h + 0.55
    fig = plt.figure(figsize=(W, H), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

    x = {"n": 0.30, "rs": 0.65, "pos": 1.95, "p": 3.55, "trait": 5.00, "cp": 10.05, "pmid": 11.55}
    n_new = sum(1 for l in loci if not l["assoc"])
    ax.text(0.30, 0.38, f"Lead loci and previous GWAS Catalog entries — {rep['title']}",
            fontsize=13, fontweight="bold", color=INK, va="center")
    ax.text(0.30, 0.64, f"{len(loci)} lead SNPs (one per locus); {len(loci) - n_new} already in the "
            f"GWAS Catalog, {n_new} novel. Catalog associations of the exact lead SNP, strongest first.",
            fontsize=9, color=GREY, va="center")

    y = 0.80
    for key, lab in [("n", "#"), ("rs", "Lead SNP"), ("pos", "Position (GRCh38)"),
                     ("p", f"P ({loci[0]['pcol'] if loci else 'GWAS'})"),
                     ("trait", "Previous GWAS Catalog association"), ("cp", "Catalog P"), ("pmid", "PubMed ID")]:
        ax.text(x[key], y + head_h / 2, lab, fontsize=9.5, fontweight="bold", color=INK, va="center")
    y += head_h
    ax.plot([0.2, W - 0.2], [y, y], color=INK, lw=1.0)

    for (l, lines, more), n in zip(rows, n_lines):
        h = n * LH + 2 * pad
        if l["assoc"]:
            ax.add_patch(Rectangle((0.2, y), W - 0.4, h, color=GREEN, zorder=0, lw=0))
        ty = y + pad + LH / 2
        i = loci.index(l) + 1
        ax.text(x["n"], ty, str(i), fontsize=9, color=GREY, va="center")
        ax.text(x["rs"], ty, l["rsid"], fontsize=9, color=INK, va="center",
                fontweight="bold" if l["assoc"] else "normal")
        ax.text(x["pos"], ty, f"chr{l['chr']}:{l['pos']}", fontsize=9, color=INK, va="center")
        ax.text(x["p"], ty, sci(l["p"]), fontsize=9, color=INK, va="center")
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

    if rep["source"]:
        ax.text(0.30, y + 0.30, esc(re.sub(r"\s*\(https?://[^)]*\)", "", rep["source"])),
                fontsize=8, color=GREY, va="center")
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"{out}: {len(loci)} loci, {len(loci) - n_new} with catalog entries")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reports", nargs="+", help="gwas_catalog_<stratum>.md file(s)")
    ap.add_argument("--max-assoc", type=int, default=3, help="associations shown per locus [3]")
    ap.add_argument("--out", default="", help="output PNG (one report only)")
    a = ap.parse_args()
    for r in a.reports:
        out = a.out if a.out and len(a.reports) == 1 else os.path.splitext(r)[0] + "_table.png"
        draw(parse_report(r), out, a.max_assoc)


if __name__ == "__main__":
    main()
