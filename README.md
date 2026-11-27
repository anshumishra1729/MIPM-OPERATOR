# Mid-Thesis Research Progress Report — 15 November 2026

## Submit
`main.pdf` is the report: five pages of main text followed by references.
The separate `Evidence_Audit.pdf` is a working audit, not part of the submission.

## Overleaf
Upload this ZIP as a new project. Select `main.tex` as the Main document and pdfLaTeX as compiler. Compile twice. The bibliography is already embedded in `main.tex`, so BibTeX is not required. A matching `references.bib` is supplied for reuse in the thesis.

Keep `figures/tpc_validation.pdf` in its folder. Select `Evidence_Audit.tex` as Main document only when compiling the separate audit.

## Evidence and figure
Figure 1 was replotted from archived `Salmon_TPC_Operator_Project.zip/results/tpc.csv`, copied into `data/tpc.csv`. These are prior computations, not a newly executed six-curve run. The code and all-row data were inspected and the maximum error recalculated for this report. Selected scalar-root and derivative checks were rerun on 15 November; their record is `data/fresh_checks_2026-11-15.json`.

The comparison reference is an independently evaluated Python translation of the same source equations. Original R execution, fixed-kernel grid convergence and seasonal numerical validation are not claimed. The earlier statement that no full-curve reconstruction existed is superseded by recovery of the six-curve archive; see the audit.

`replot_figure.py` regenerates the included figure with NumPy and Matplotlib. It reads saved data and does not run the model. Run from this directory.

## Before submission
Confirm the author and affiliation wording, and review the claims and numerical scope. No home PI name, registration number or institutional template was invented. The report uses the requested thematic structure and contains no invented seasonal or climate-change results.

## Mathematical presentation revision
The report now presents numbered assumptions, propositions and a corollary, with concise proofs and section-numbered equations. This is an exposition revision of the audited results, not a claim of additional completed experiments or new general theorems. The separate evidence audit remains applicable.
