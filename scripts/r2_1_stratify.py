#!/usr/bin/env python3
"""R2.1: split the window comparison by annotated region (5'UTR, CDS, 3'UTR, stem-loops).

    python3 scripts/r2_1_stratify.py --windows a/windows.tsv b/windows.tsv \
        --annotation annotation_NC_045512.2.tsv --seq-id NC_045512.2 --out out/stratified.tsv

Each --windows file is a table written by r2_1_linearfold_vs_linearraccess.py
and names its own method.  A window joins a stratum only when it lies entirely
inside it:

    5'UTR / 3'UTR     inside that UTR;
    CDS               inside one annotated gene;
    other             everything else, including windows straddling a boundary;
    all               every window, for reference;
    stem_loop:<name>  inside that annotated stem-loop.

The first four partition the windows.  The stem-loop rows are reported in
addition and overlap them, since every annotated stem-loop here sits inside a
gene or a UTR.  They are short (28-55 nt), so the longer windows barely fit:
the window count is given for every row and is often small.

For each method, stratum and window length the output gives the window count,
how many of them LinearFold calls accessible, the median accessibility of those
and of the rest, and the AUROC of the accessibility against LinearFold's 0/1
call.  With two or more --windows files it also writes the Spearman correlation
between each pair of methods, ranked within the stratum.

AUROC here is agreement between two predictions, not accuracy: the MFE
structure is not ground truth.  It is undefined (NA) where a stratum has no
accessible window or no other window.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r2_1_linearfold_vs_linearraccess import auroc  # noqa: E402

PARTITION = ["all", "5'UTR", "CDS", "3'UTR", "other"]


def load_regions(path: Path, seq_id: str) -> tuple[dict[str, list[tuple[int, int]]], list[tuple[str, int, int]]]:
    """Return the partitioning regions, and the annotated stem-loops as (label, start, end)."""
    partition: dict[str, list[tuple[int, int]]] = defaultdict(list)
    stem_loops: list[tuple[str, int, int]] = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["seq_id"] != seq_id:
                continue
            start, end = int(r["start"]), int(r["end"])
            key = {"5'UTR": "5'UTR", "3'UTR": "3'UTR", "gene": "CDS"}.get(r["feature"])
            if key:
                partition[key].append((start, end))
            elif r["feature"] == "stem_loop":
                stem_loops.append((f"stem_loop:{r['name']}", start, end))
    return dict(partition), sorted(stem_loops, key=lambda x: x[1])


def stratum_of(partition: dict[str, list[tuple[int, int]]], start: int, end: int) -> str:
    for key, spans in partition.items():
        if any(s <= start and end <= e for s, e in spans):
            return key
    return "other"


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 3:
        return float("nan")
    ra, rb = np.empty(len(a)), np.empty(len(b))
    ra[np.argsort(-a, kind="stable")] = np.arange(len(a))
    rb[np.argsort(-b, kind="stable")] = np.arange(len(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def fmt(x: float) -> str:
    return "NA" if np.isnan(x) else f"{x:.4f}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--windows", type=Path, nargs="+", required=True)
    ap.add_argument("--annotation", type=Path, required=True)
    ap.add_argument("--seq-id", required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    partition, stem_loops = load_regions(args.annotation, args.seq_id)
    print("partition: " + ", ".join(f"{k} ({len(v)} regions)" for k, v in partition.items())
          + f"; {len(stem_loops)} annotated stem-loops")

    # method -> w -> start -> (accessibility, LinearFold calls it accessible)
    data: dict[str, dict[int, dict[int, tuple[float, bool]]]] = {}
    stratum: dict[tuple[int, int], str] = {}
    for path in args.windows:
        with open(path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["seq_id"] != args.seq_id:
                    continue
                w, start = int(r["w"]), int(r["start"])
                stratum.setdefault((w, start), stratum_of(partition, start, int(r["end"])))
                data.setdefault(r["method"], {}).setdefault(w, {})[start] = (
                    float(r["accessibility_prob"]), r["linearfold_accessible"] == "1")

    def subset(cell: dict[int, tuple[float, bool]], w: int, label: str) -> dict[int, tuple[float, bool]]:
        if label == "all":
            return cell
        if label.startswith("stem_loop:"):
            _, s, e = next(x for x in stem_loops if x[0] == label)
            return {k: v for k, v in cell.items() if s <= k and k + w - 1 <= e}
        return {k: v for k, v in cell.items() if stratum[(w, k)] == label}

    labels = PARTITION + [name for name, _, _ in stem_loops]
    rows = []
    for method, by_w in sorted(data.items()):
        for w in sorted(by_w):
            for label in labels:
                cell = subset(by_w[w], w, label)
                if not cell:
                    continue
                prob = np.array([v[0] for v in cell.values()])
                acc = np.array([v[1] for v in cell.values()])
                med = lambda x: f"{np.median(x):.4e}" if len(x) else "NA"
                rows.append(f"{args.seq_id}\t{method}\t{label}\t{w}\t{len(prob)}\t{int(acc.sum())}\t"
                            f"{med(prob[acc])}\t{med(prob[~acc])}\t{fmt(auroc(prob, acc))}")

    pairs = []
    for m1, m2 in itertools.combinations(sorted(data), 2):
        for w in sorted(set(data[m1]) & set(data[m2])):
            for label in labels:
                c1, c2 = subset(data[m1][w], w, label), subset(data[m2][w], w, label)
                shared = sorted(set(c1) & set(c2))
                if not shared:
                    continue
                r = spearman(np.array([c1[s][0] for s in shared]), np.array([c2[s][0] for s in shared]))
                pairs.append(f"{args.seq_id}\t{m1}\t{m2}\t{label}\t{w}\t{len(shared)}\t{fmt(r)}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("seq_id\tmethod\tstratum\tw\tn_windows\tn_linearfold_accessible\t"
                        "median_prob_linearfold_accessible\tmedian_prob_other\tauroc_vs_linearfold\n"
                        + "\n".join(rows) + "\n")
    print(f"wrote {args.out} ({len(rows)} rows)")
    if pairs:
        out2 = args.out.with_name(args.out.stem + "_spearman.tsv")
        out2.write_text("seq_id\tmethod_a\tmethod_b\tstratum\tw\tn_windows\tspearman\n" + "\n".join(pairs) + "\n")
        print(f"wrote {out2} ({len(pairs)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
