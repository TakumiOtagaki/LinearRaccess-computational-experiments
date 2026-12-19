#!/usr/bin/env python3
"""R2.1: plot the regional breakdown written by r2_1_stratify.py.

    python3 scripts/r2_1_plot_regional.py --stratified feedbacks/TBIO-2026-8/r2_1/sars_stratified.tsv \
        --out feedbacks/TBIO-2026-8/r2_1/figure_R2_1_regional

Left panel: how much the base-pair span limit changes the ranking, as the
Spearman correlation between LinearRaccess and Raccess Window under the same
energy model (Turner 1999).  Right panel: how consistent each method's
accessibility is with LinearFold's MFE structure, as an AUROC.  The MFE
structure is another prediction, not ground truth, so a higher AUROC is not a
better method -- the panel is there to show that two independent calculations
agree, and that the binary call saturates as the window grows.

Both are drawn per region (5'UTR, CDS, 3'UTR) against window length.  A point is
left out where the AUROC is undefined (no window is fully unpaired in the MFE
structure) and drawn as an open marker where five or fewer windows are, so a
value resting on a handful of windows is visible as such.

Colours are the Okabe-Ito set (checked for colour-vision deficiency); the two
methods are told apart by line style as well, so the figure survives printing in
grey.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# region, colour, and where its label sits in the right panel (the lines run close there)
REGIONS = [("5'UTR", "#0072B2", (7, 7), "bottom"), ("CDS", "#D55E00", (7, 7), "bottom"),
           ("3'UTR", "#009E73", (7, -7), "top")]
LR, RW = "linearraccess_turner2004", "raccess_window_W100"
SPAN_A, SPAN_B = "linearraccess_turner1999", "raccess_window_W100"
LOW_CONFIDENCE = 5  # positives at or below this are drawn open

for family in ("Times New Roman", "Nimbus Roman", "DejaVu Serif"):
    if any(f.name == family for f in matplotlib.font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = family
        break
plt.rcParams.update({"font.size": 9, "axes.unicode_minus": False})


def read(path: Path, fields: tuple[str, ...], key) -> dict:
    out = defaultdict(dict)
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k = key(r)
            if k is not None:
                out[k][int(r["w"])] = tuple(r[x] for x in fields)
    return out


def series(table: dict, k, index: int) -> tuple[list[int], list[float]]:
    ws = sorted(w for w in table.get(k, {}) if table[k][w][index] != "NA")
    return ws, [float(table[k][w][index]) for w in ws]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stratified", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="output stem; .png and .pdf are written")
    ap.add_argument("--panels", choices=("both", "span"), default="both",
                    help="both panels, or only the span-limit panel for the response letter")
    args = ap.parse_args()

    auroc = read(args.stratified, ("auroc_vs_linearfold", "n_linearfold_accessible"),
                 lambda r: (r["method"], r["stratum"]) if r["method"] in (LR, RW) else None)
    spear = read(args.stratified.with_name(args.stratified.stem + "_spearman.tsv"), ("spearman",),
                 lambda r: r["stratum"] if (r["method_a"], r["method_b"]) == (SPAN_A, SPAN_B) else None)

    if args.panels == "span":
        fig, ax1 = plt.subplots(figsize=(4.8, 3.8))
        ax2 = None
    else:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.8))

    for region, colour, _, _ in REGIONS:
        ws, ys = series(spear, region, 0)
        ax1.plot(ws, ys, "-o", color=colour, lw=2, ms=5, clip_on=False, zorder=3)
        ax1.annotate(region, (ws[-1], ys[-1]), color=colour, fontsize=9, weight="bold",
                     xytext=(6, 0), textcoords="offset points", va="center")

    for region, colour, offset, valign in REGIONS if ax2 is not None else []:
        for method, style, width in ((LR, "-", 2.0), (RW, "--", 1.6)):
            ws, ys = series(auroc, (method, region), 0)
            if not ws:
                continue
            ax2.plot(ws, ys, style, color=colour, lw=width, zorder=3)
            for w, y in zip(ws, ys):
                n = int(auroc[(method, region)][w][1])
                ax2.plot([w], [y], "o", ms=5, zorder=4, color=colour if n > LOW_CONFIDENCE else "white",
                         mec=colour, mew=1.4)
        ws, ys = series(auroc, (LR, region), 0)
        # Label inside the axes: to the left the tick labels are in the way.
        ax2.annotate(region, (ws[0], ys[0]), color=colour, fontsize=9, weight="bold",
                     xytext=offset, textcoords="offset points", ha="left", va=valign,
                     bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"), zorder=5)

    ax1.set_ylabel("Spearman correlation\nLinearRaccess vs Raccess Window")
    ax1.set_title("Agreement between the two rankings", fontsize=10, loc="left")
    ax1.set_ylim(0.45, 1.0)
    if ax2 is not None:
        ax2.set_ylabel("AUROC (not a measure of accuracy)")
        ax2.set_title("Consistency with the LinearFold MFE structure", fontsize=10, loc="left")
        ax2.set_ylim(0.65, 1.02)
        ax2.plot([], [], "-", color="0.35", lw=2.0, label="LinearRaccess (Turner 2004)")
        ax2.plot([], [], "--", color="0.35", lw=1.6, label="Raccess Window (Turner 1999)")
        ax2.legend(loc="lower right", frameon=False, fontsize=8.5)

    for ax in ([ax1] if ax2 is None else [ax1, ax2]):
        ax.set_xscale("log")
        ax.set_xticks([1, 3, 7, 10, 35])
        ax.set_xticklabels(["1", "3", "7", "10", "35"])
        ax.minorticks_off()
        ax.set_xlabel("Window length $w$ (nt)")
        ax.set_xlim(0.8, 52)
        ax.grid(axis="y", color="0.9", lw=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(args.out.with_suffix("." + ext), dpi=300, bbox_inches="tight")
    print(f"wrote {args.out}.png and {args.out}.pdf")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
