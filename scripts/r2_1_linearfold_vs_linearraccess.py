#!/usr/bin/env python3
"""R2.1: windows accessible in the LinearFold MFE structure vs a method's accessibility.

    python3 scripts/r2_1_linearfold_vs_linearraccess.py --fasta seqs.fa --outdir out/ [--w 1,3,7,10,35]
    python3 scripts/r2_1_linearfold_vs_linearraccess.py --fasta seqs.fa --outdir out/ \
        --method raccess_window --accessibility raccess_window_W100.txt --accessibility-kind energy \
        --structure out/NC_045512.2.linearfold.dbn

For every sequence in the FASTA and every window [i, i+w-1] lying inside it:
  - linearfold_accessible: 1 if every base of the window is unpaired in the
    LinearFold-V MFE structure (beam 100, Turner 2004, dangles 2), else 0;
  - accessibility_prob / opening_energy: the accessibility of that window and
    the matching opening energy -RT ln P;
  - accessibility_rank: rank within the same sequence and w (1 = most
    accessible, i.e. lowest opening energy; ties broken by position).

By default the accessibility is computed by running LinearRaccess v0.2.0
(beam 200, Turner 2004, other options at their defaults).  --accessibility
reads a precomputed file instead -- LinRacc -probabilities output, or
run_raccess output, which prints opening energies (--accessibility-kind
energy) -- and --structure reuses a LinearFold structure already written by an
earlier run, so that several accessibility methods can be compared against the
same MFE structure without recomputing either.

Writes <outdir>/windows.tsv (one row per window, 1-based inclusive start/end)
and <outdir>/summary.tsv (per sequence and w: window counts and the median
accessibility inside and outside the LinearFold-accessible windows, and the
AUROC of the accessibility against the MFE 0/1 call -- agreement between two
predictions, not accuracy, since the MFE structure is not ground truth).

LinearRaccess probabilities can exceed 1 by up to ~2e-3 because of its
polynomial logsumexp approximation (running it with -no-fast-logsumexp removes
the overshoot).  The raw value is kept here, so that the ranking is unaffected;
report it as 1.0.
"""
from __future__ import annotations

import argparse
import math
import subprocess
import tempfile
from pathlib import Path

import numpy as np

RT = 0.61633008  # kcal/mol, the -rt default of LinRacc v0.2.0 (its output_rt metadata field)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LINEARFOLD = Path("/gs/bs/tga-satolab-gtex/apps/LinearFold/linearfold")  # commit c3ee9bd
DEFAULT_LINRACC = ROOT / "vendor/LinearRaccess/build-raccess/LinRacc"  # v0.2.0 (772f802)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records, name, seq = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        records.append((name, "".join(seq)))
    return [(n, s.upper().replace("T", "U")) for n, s in records]


def linearfold_structure(binary: Path, seq: str, beam: int) -> str:
    out = subprocess.run([str(binary), "-V", "-b", str(beam)], input=seq + "\n",
                         capture_output=True, text=True, check=True).stdout
    struct = out.strip().splitlines()[-1].split()[0]
    if len(struct) != len(seq) or set(struct) - set("()."):
        raise SystemExit(f"unexpected LinearFold output: {out[:200]!r}")
    return struct


def run_linearraccess(binary: Path, name: str, seq: str, ws: list[int], beam: int, out: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="r2_1_") as tmp:
        fa = Path(tmp) / "in.fa"
        fa.write_text(f">{name}\n{seq}\n")
        subprocess.run([str(binary), f"-seqfile={fa}", f"-outfile={out}",
                        f"-access_len={','.join(map(str, ws))}", f"-beam={beam}",
                        "-energy=turner2004", "-probabilities"],
                       check=True, capture_output=True)


def read_accessibility(path: Path, seq_len: int, ws: list[int], kind: str) -> dict[int, np.ndarray]:
    """Parse the shared LinRacc/Raccess layout "<start>\t<w>,<value>;..." into {w: P[start]}."""
    probs = {w: np.full(seq_len - w + 1, np.nan) for w in ws}
    for line in path.read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        i_str, fields = line.split("\t", 1)
        i = int(i_str)
        for field in fields.strip(";").split(";"):
            if not field:
                continue
            w_str, v_str = field.split(",")
            w, value = int(w_str), float(v_str)
            if w in probs and i <= seq_len - w:
                probs[w][i] = math.exp(-value / RT) if kind == "energy" else value
    for w, p in probs.items():
        if np.isnan(p).any():
            raise SystemExit(f"missing accessibility values for w={w} in {path}")
    return probs


def auroc(score: np.ndarray, positive: np.ndarray) -> float:
    """P(a window unpaired in the MFE structure scores above one that is not), ties counted as half.

    This measures agreement with LinearFold, not accuracy: the MFE structure is
    another prediction, so it says how far the two linear-time methods line up.
    """
    n_pos = int(positive.sum())
    n_neg = len(score) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(score, kind="stable")
    rank = np.empty(len(score))
    rank[order] = np.arange(1, len(score) + 1)
    sorted_score = score[order]
    start = 0
    for end in range(1, len(sorted_score) + 1):  # tied scores share their average rank
        if end == len(sorted_score) or sorted_score[end] != sorted_score[start]:
            rank[order[start:end]] = (start + end + 1) / 2
            start = end
    return float((rank[positive].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--w", default="1,3,7,10,35", help="window lengths (default: the paper's)")
    ap.add_argument("--linearfold", type=Path, default=DEFAULT_LINEARFOLD)
    ap.add_argument("--linracc", type=Path, default=DEFAULT_LINRACC)
    ap.add_argument("--linearfold-beam", type=int, default=100)
    ap.add_argument("--linearraccess-beam", type=int, default=200)
    ap.add_argument("--method", default="linearraccess", help="name recorded in the method column")
    ap.add_argument("--accessibility", type=Path,
                    help="precomputed accessibility file; without it LinearRaccess is run")
    ap.add_argument("--accessibility-kind", choices=("probability", "energy"), default="probability")
    ap.add_argument("--structure", type=Path,
                    help="a .dbn written by an earlier run, instead of running LinearFold again")
    args = ap.parse_args()
    ws = sorted({int(x) for x in args.w.split(",")})
    args.outdir.mkdir(parents=True, exist_ok=True)

    records = read_fasta(args.fasta)
    if (args.accessibility or args.structure) and len(records) != 1:
        raise SystemExit("--accessibility and --structure take a single-sequence FASTA")

    win_rows, sum_rows = [], []
    for name, seq in records:
        if args.structure:
            struct = args.structure.read_text().splitlines()[2].split()[0]
            if len(struct) != len(seq):
                raise SystemExit(f"{args.structure} is {len(struct)} nt, the FASTA is {len(seq)} nt")
        else:
            struct = linearfold_structure(args.linearfold, seq, args.linearfold_beam)
            (args.outdir / f"{name}.linearfold.dbn").write_text(f">{name}\n{seq}\n{struct}\n")
        source = args.accessibility
        if source is None:
            source = args.outdir / f"{name}.{args.method}.accessibility.txt"
            run_linearraccess(args.linracc, name, seq, ws, args.linearraccess_beam, source)
        probs = read_accessibility(source, len(seq), ws, args.accessibility_kind)
        paired_prefix = np.concatenate([[0], np.cumsum(np.frombuffer(struct.encode(), np.uint8) != ord("."))])
        for w in ws:
            if w > len(seq):
                continue
            p = probs[w]
            starts = np.arange(len(p))
            lf = (paired_prefix[starts + w] - paired_prefix[starts] == 0).astype(int)
            rank = np.empty(len(p), dtype=int)
            rank[np.argsort(-p, kind="stable")] = np.arange(1, len(p) + 1)
            win_rows.append([f"{name}\t{w}\t{s + 1}\t{s + w}\t{a}\t{args.method}\t{q:.6e}\t"
                             f"{-RT * math.log(q):.4f}\t{r}"
                             for s, a, q, r in zip(starts.tolist(), lf.tolist(), p.tolist(), rank.tolist())])
            acc = lf == 1
            med = lambda x: f"{np.median(x):.6e}" if len(x) else "NA"
            sum_rows.append(f"{name}\t{len(seq)}\t{args.method}\t{w}\t{len(p)}\t{int(acc.sum())}\t"
                            f"{med(p[acc])}\t{med(p[~acc])}\t{auroc(p, acc):.4f}")
        print(f"{name}: {len(seq)} nt, MFE unpaired fraction {struct.count('.') / len(seq):.3f}")

    with open(args.outdir / "windows.tsv", "w") as f:
        f.write("seq_id\tw\tstart\tend\tlinearfold_accessible\tmethod\taccessibility_prob\t"
                "opening_energy_kcal_mol\taccessibility_rank\n")
        for rows in win_rows:
            f.write("\n".join(rows) + "\n")
    with open(args.outdir / "summary.tsv", "w") as f:
        f.write("seq_id\tlength\tmethod\tw\tn_windows\tn_linearfold_accessible\t"
                "median_prob_linearfold_accessible\tmedian_prob_other\tauroc_vs_linearfold\n")
        f.write("\n".join(sum_rows) + "\n")
    print(f"wrote {args.outdir / 'windows.tsv'} and {args.outdir / 'summary.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
