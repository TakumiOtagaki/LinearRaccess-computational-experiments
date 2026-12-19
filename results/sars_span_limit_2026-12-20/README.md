# SARS-CoV-2: where the base-pair span limit changes accessibility

Supports **Supplementary S7** of the manuscript (Figure S4, Table S7, Table S8,
and the sensitivity check on non-overlapping windows) and the
SARS-CoV-2 paragraph at the end of Results §3.5.

LinearRaccess imposes no base-pair span limit; Raccess Window does
(`-max_span=100`). This bundle measures where that difference shows up on the
SARS-CoV-2 reference genome (NC_045512.2, 29,903 nt), over all 149,464 windows
of length *w* ∈ {1, 3, 7, 10, 35} — 148,121 of them lie entirely inside one
annotated region and carry the regional results — and relates both methods to
the LinearFold prediction, to the five GenBank stem-loops, and to the long-range 5′–3′
interaction reported by LinearTurboFold.

Turner 1999 is the one energy model both programs share, so every
method-to-method comparison runs LinearRaccess under Turner 1999 as well.
The AUROC against LinearFold is reported for LinearRaccess under both models,
since the energy model and not the method decides their order: under Turner
2004, LinearFold's own model, LinearRaccess scores above Raccess Window at
the four coding window lengths where the AUROC is defined, and under Turner
1999 it scores below at all four. At *w* = 35 no coding window is unpaired in
the LinearFold prediction, so no AUROC exists there.

## Files

| File | Contents |
|---|---|
| `summary.tsv` | windows, windows LinearFold leaves unpaired, median accessibilities and the AUROC, per method, region and *w* (identical to `sars_stratified.tsv`; the Spearman column of Table S7 comes from `sars_stratified_spearman.tsv`) |
| `sars_stratified.tsv` | the same table including the stem-loop strata |
| `sars_stratified_spearman.tsv` | Table S7's Spearman column: per stratum and method pair, with window counts |
| `sars_span_summary.tsv` | genome-wide per *w*: Spearman, how far ranks move between the methods, and the largest opening-energy difference |
| `sars_span_top.tsv` | the windows whose rank moves most between the two methods |
| `sars_summary.tsv` | median accessibility of windows LinearFold leaves unpaired against the rest, per *w* |
| `sars_top_windows.tsv` | the top-ranked windows per *w*, with region labels |
| `sars_linearfold.dbn` | the LinearFold prediction (beam 100, Turner 2004) |
| `sars_linearpartition_longrange_summary.tsv` | pair probabilities at the reported 5′–3′ coordinates |
| `sars_linearpartition_longrange.tsv.gz` | all pairs spanning over 1,000 nt, beam 100 and 200 |
| `sars_windows_*.tsv.gz` | every window: accessibility, opening energy, rank, and whether LinearFold leaves it unpaired |
| `annotation_NC_045512.2.tsv` | the 34 regions used for the stratification |
| `figureS4_sars_regional.pdf` / `.png` | Figure S4 |

Window coordinates are 1-based and inclusive: a window of length *w* at start
*i* covers [*i*, *i*+*w*−1].

ΔΔG is the opening energy of LinearRaccess minus that of Raccess Window, with
*RT* = 0.61633008 kcal/mol. **A positive value means the span limit gives the
higher accessibility estimate**; equivalently, allowing long-range pairs makes
the window less accessible.

## Reproducing

`provenance.json` records the software revisions, the input hash, and the
command line of each program; `manifest.json` records the settings and the
region rules. The drivers are the `scripts/r2_1_*.py` files of this repository,
which are copies of those in the manuscript repository under the same names.
`r2_1_make_annotation.py` aborts if the 11 genes present in both NCBI sources
disagree on their coordinates.
