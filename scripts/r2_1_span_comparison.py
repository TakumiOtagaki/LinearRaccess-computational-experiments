#!/usr/bin/env python3
"""R2.1: where does dropping the base-pair span limit change the accessibility ranking?

    python3 scripts/r2_1_span_comparison.py \
        --linearraccess linearraccess_turner1999.txt \
        --raccess-window raccess_window_W100.txt \
        --annotation annotation_NC_045512.2.tsv --seq-id NC_045512.2 \
        --top 10 --out-prefix out/span

Both inputs cover the same sequence and window lengths and must use the same
energy model, so that the only difference between them is Raccess Window's
-max_span=100.  LinearRaccess is read as probabilities (-probabilities) and
converted to the opening energy -RT ln P; Raccess prints opening energies
already.  Windows are ranked per window length, 1 = most accessible.

Writes two files:
  <prefix>_summary.tsv   per window length: window count, Spearman correlation
                         of the two rankings, and how far the rankings move;
  <prefix>_top.tsv       the --top windows whose rank moves most in each
                         direction, with the regions they overlap.

direction = "more_accessible_without_span_limit" means LinearRaccess ranks the
window higher than Raccess Window does (rank_raccess_window - rank_linearraccess
> 0): allowing long-range pairs leaves the window freer, not more constrained.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

RT = 0.61633008  # kcal/mol, the -rt default of LinRacc v0.2.0

ORDER = {"gene": 0, "mat_peptide": 1, "5'UTR": 2, "3'UTR": 2, "stem_loop": 3}


def read_values(path: Path) -> dict[int, dict[int, float]]:
    """Parse the shared LinRacc/Raccess layout: "<start>\\t<w>,<value>;..." per line."""
    out: dict[int, dict[int, float]] = {}
    for line in path.read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        i_str, fields = line.split("\t", 1)
        i = int(i_str)
        for field in fields.strip(";").split(";"):
            if not field:
                continue
            w_str, v_str = field.split(",")
            out.setdefault(int(w_str), {})[i] = float(v_str)
    if not out:
        raise SystemExit(f"no values parsed from {path}")
    return out


def load_annotation(path: Path, seq_id: str) -> list[tuple[int, int, str, str]]:
    with open(path) as f:
        return [(int(r["start"]), int(r["end"]), r["feature"], r["name"])
                for r in csv.DictReader(f, delimiter="\t") if r["seq_id"] == seq_id]


def labels(regions, start: int, end: int) -> str:
    hits = [(ORDER.get(f, 9), s, f"{f}:{n}") for s, e, f, n in regions if s <= end and start <= e]
    return "; ".join(label for _, _, label in sorted(hits)) or "-"


def ranks(energy: np.ndarray) -> np.ndarray:
    """1 = lowest opening energy = most accessible; ties broken by position."""
    out = np.empty(len(energy), dtype=np.int64)
    out[np.argsort(energy, kind="stable")] = np.arange(1, len(energy) + 1)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--linearraccess", type=Path, required=True, help="LinRacc -probabilities output")
    ap.add_argument("--raccess-window", type=Path, required=True, help="run_raccess -max_span=100 output")
    ap.add_argument("--annotation", type=Path, required=True)
    ap.add_argument("--seq-id", required=True)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--out-prefix", type=Path, required=True)
    args = ap.parse_args()

    lr_all, rw_all = read_values(args.linearraccess), read_values(args.raccess_window)
    regions = load_annotation(args.annotation, args.seq_id)
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    sum_rows, top_rows = [], []
    for w in sorted(set(lr_all) & set(rw_all)):
        starts = sorted(set(lr_all[w]) & set(rw_all[w]))
        if len(starts) != len(lr_all[w]) or len(starts) != len(rw_all[w]):
            print(f"w={w}: comparing the {len(starts)} windows present in both inputs "
                  f"({len(lr_all[w])} LinearRaccess, {len(rw_all[w])} Raccess Window)")
        idx = np.array(starts)
        lr_e = np.array([-RT * math.log(lr_all[w][i]) for i in starts])
        rw_e = np.array([rw_all[w][i] for i in starts])
        lr_r, rw_r = ranks(lr_e), ranks(rw_e)
        move = rw_r - lr_r  # > 0: LinearRaccess calls it more accessible
        spearman = float(np.corrcoef(lr_r, rw_r)[0, 1])
        sum_rows.append(f"{args.seq_id}\t{w}\t{len(starts)}\t{spearman:.4f}\t"
                        f"{int(np.abs(move).max())}\t{float(np.abs(move).mean()):.1f}\t"
                        f"{float(np.median(np.abs(move))):.1f}\t{float(np.abs(lr_e - rw_e).max()):.3f}")
        for direction, order in (("more_accessible_without_span_limit", np.argsort(-move, kind="stable")),
                                 ("less_accessible_without_span_limit", np.argsort(move, kind="stable"))):
            for k in order[:args.top]:
                start, end = int(idx[k]) + 1, int(idx[k]) + w
                top_rows.append(
                    f"{args.seq_id}\t{w}\t{direction}\t{start}\t{end}\t{int(move[k])}\t"
                    f"{int(lr_r[k])}\t{int(rw_r[k])}\t{lr_e[k]:.3f}\t{rw_e[k]:.3f}\t"
                    f"{lr_e[k] - rw_e[k]:.3f}\t{labels(regions, start, end)}")

    summary = Path(f"{args.out_prefix}_summary.tsv")
    summary.write_text("seq_id\tw\tn_windows\tspearman\tmax_abs_rank_move\tmean_abs_rank_move\t"
                       "median_abs_rank_move\tmax_abs_energy_diff_kcal_mol\n" + "\n".join(sum_rows) + "\n")
    top = Path(f"{args.out_prefix}_top.tsv")
    top.write_text("seq_id\tw\tdirection\tstart\tend\trank_move\trank_linearraccess\trank_raccess_window\t"
                   "opening_energy_linearraccess\topening_energy_raccess_window\t"
                   "energy_diff_kcal_mol\tregions\n" + "\n".join(top_rows) + "\n")
    print(f"wrote {summary} and {top}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
