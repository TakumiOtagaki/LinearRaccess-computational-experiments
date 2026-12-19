#!/usr/bin/env python3
"""R2.1: label the most accessible windows with the annotated regions they lie in.

    python3 scripts/r2_1_annotate_top_windows.py --windows out/windows.tsv \
        --annotation annotation_NC_045512.2.tsv --top 3 --out out/top_windows.tsv

Reads the per-window table of r2_1_linearfold_vs_linearraccess.py and, for each
sequence and window length, reports the --top highest-ranked LinearRaccess
windows in three groups:

    all          the top windows overall;
    consistent   the top windows that LinearFold also calls accessible (1);
    inconsistent the top windows that LinearFold calls paired (0).

Each row carries the regions the window overlaps, as "feature:name" joined by
"; " (genes and mat_peptides first, then stem-loops and UTRs), or "-" when the
window lies outside every annotated region.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

RT = 0.61633008  # kcal/mol, the -rt default of LinRacc v0.2.0 (its output_rt metadata field)

ORDER = {"gene": 0, "mat_peptide": 1, "5'UTR": 2, "3'UTR": 2, "stem_loop": 3}


def load_annotation(path: Path) -> dict[str, list[tuple[int, int, str, str]]]:
    by_seq: dict[str, list[tuple[int, int, str, str]]] = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            by_seq.setdefault(row["seq_id"], []).append(
                (int(row["start"]), int(row["end"]), row["feature"], row["name"]))
    return by_seq


def labels(regions: list[tuple[int, int, str, str]], start: int, end: int) -> str:
    hits = [(ORDER.get(f, 9), s, f"{f}:{n}") for s, e, f, n in regions if s <= end and start <= e]
    return "; ".join(label for _, _, label in sorted(hits)) or "-"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--windows", type=Path, required=True)
    ap.add_argument("--annotation", type=Path, required=True)
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    ann = load_annotation(args.annotation)
    groups: dict[tuple[str, int], list[dict]] = {}
    with open(args.windows) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["w"], row["rank"] = int(row["w"]), int(row["accessibility_rank"])
            groups.setdefault((row["seq_id"], row["method"], row["w"]), []).append(row)

    out_rows = []
    for (seq_id, method, w), rows in sorted(groups.items()):
        rows.sort(key=lambda r: r["rank"])
        for group, selected in (("all", rows),
                                ("consistent", [r for r in rows if r["linearfold_accessible"] == "1"]),
                                ("inconsistent", [r for r in rows if r["linearfold_accessible"] == "0"])):
            for r in selected[:args.top]:
                start, end = int(r["start"]), int(r["end"])
                prob = float(r["accessibility_prob"])
                out_rows.append(f"{seq_id}\t{method}\t{w}\t{group}\t{r['rank']}\t{start}\t{end}\t"
                                f"{r['linearfold_accessible']}\t{prob:.6e}\t{-RT * math.log(prob):.3f}\t"
                                f"{labels(ann.get(seq_id, []), start, end)}")

    with open(args.out, "w") as f:
        f.write("seq_id\tmethod\tw\tgroup\trank\tstart\tend\tlinearfold_accessible\taccessibility_prob\t"
                "opening_energy_kcal_mol\tregions\n")
        f.write("\n".join(out_rows) + "\n")
    print(f"wrote {args.out} ({len(out_rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
