#!/usr/bin/env python3
"""R2.1: build the flat annotation table used to label windows, from NCBI Datasets.

    module load ncbi-datasets/18.28.0
    datasets download virus genome accession NC_045512.2 \
        --include genome,annotation --filename sars.zip
    unzip sars.zip -d sars_pkg

    python3 scripts/r2_1_make_annotation.py \
        --annotation-report sars_pkg/ncbi_dataset/data/annotation_report.jsonl \
        --feature-table sars_ft.txt --seq-id NC_045512.2 --out annotation.tsv

The NCBI Datasets annotation report is the source for genes and for the ORF1ab
mature peptides (nsp1-nsp16): both come out of structured JSON with explicit
begin/end, so nothing has to be guessed from free text.  It carries no UTRs or
stem-loops, so those three record types are read from the GenBank feature table
(efetch rettype=ft), and every gene that appears in both sources is required to
have identical coordinates -- a mismatch aborts.

Output is one row per region, 1-based inclusive, sorted by start:

    seq_id  start  end  feature  name

A CDS spanning the ribosomal frameshift (ORF1ab, nsp12) is reported as one
region from its first begin to its last end.  Only plus-strand features of a
single-segment record are handled, which is all the SARS-CoV-2 reference needs.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

FT_KEEP = {"5'UTR", "3'UTR", "stem_loop"}  # not in the Datasets report
Region = tuple[int, int, str, str]


def span(nucleotide: dict) -> tuple[int, int]:
    bounds = [int(x[k]) for x in nucleotide["range"] for k in ("begin", "end")]
    return min(bounds), max(bounds)


def from_datasets(path: Path, seq_id: str) -> list[Region]:
    rows: list[Region] = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        report = json.loads(line)
        if report["accession"] != seq_id:
            continue
        for gene in report["genes"]:
            spans = []
            for cds in gene["cds"]:
                if cds["nucleotide"]["accessionVersion"] != seq_id:
                    continue
                spans.append(span(cds["nucleotide"]))
                for pep in cds.get("maturePeptide", []):
                    rows.append((*span(pep["nucleotide"]), "mat_peptide", pep["name"]))
            if spans:  # ORF1ab is reported as two CDS (ORF1ab and ORF1a); the gene spans both
                rows.append((min(s for s, _ in spans), max(e for _, e in spans), "gene", gene["name"]))
    if not rows:
        raise SystemExit(f"no features for {seq_id} in {path}")
    return rows


def from_feature_table(path: Path) -> tuple[list[Region], dict[str, tuple[int, int]]]:
    """Return the UTR/stem_loop regions, and the gene coordinates used for the cross-check."""
    rows: list[Region] = []
    genes: dict[str, tuple[int, int]] = {}
    cur: list | None = None
    for line in path.read_text().splitlines():
        m = re.match(r"^(\d+)\t(\d+)\t(\S+)$", line)
        if m:
            start, end, feat = int(m.group(1)), int(m.group(2)), m.group(3)
            if feat in ("5'UTR", "3'UTR"):  # these carry no qualifier line
                rows.append((start, end, feat, feat))
                cur = None
            else:
                cur = [start, end, feat, ""] if feat in FT_KEEP or feat == "gene" else None
            continue
        if cur is None:
            continue
        q = re.match(r"^\t{3}(gene|function)\t(.+)$", line)
        if not q or cur[3]:
            continue
        cur[3] = q.group(2).strip()
        if cur[2] == "gene":
            genes[cur[3]] = (cur[0], cur[1])
        else:
            rows.append((cur[0], cur[1], cur[2], cur[3]))
    return rows, genes


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annotation-report", type=Path, required=True,
                    help="ncbi_dataset/data/annotation_report.jsonl from `datasets download virus genome`")
    ap.add_argument("--feature-table", type=Path,
                    help="efetch rettype=ft output, for the UTRs and stem-loops Datasets omits")
    ap.add_argument("--seq-id", required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    rows = from_datasets(args.annotation_report, args.seq_id)
    if args.feature_table:
        extra, ft_genes = from_feature_table(args.feature_table)
        checked = 0
        for start, end, feat, name in rows:
            if feat == "gene" and name in ft_genes:
                if ft_genes[name] != (start, end):
                    raise SystemExit(f"{name}: Datasets says {start}-{end}, "
                                     f"feature table says {ft_genes[name][0]}-{ft_genes[name][1]}")
                checked += 1
        print(f"cross-checked {checked} gene coordinates against {args.feature_table.name}")
        rows += extra

    rows = sorted(set(rows), key=lambda r: (r[0], r[1]))
    with open(args.out, "w") as f:
        f.write("seq_id\tstart\tend\tfeature\tname\n")
        for start, end, feat, name in rows:
            f.write(f"{args.seq_id}\t{start}\t{end}\t{feat}\t{name}\n")
    print(f"wrote {args.out} ({len(rows)} regions)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
