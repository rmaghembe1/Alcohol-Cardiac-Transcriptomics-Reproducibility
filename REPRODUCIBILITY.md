# Reproducibility notes

## Human cardiac model

The historical analysis used R 4.5.3, edgeR 4.8.2, limma 3.66.0 and statmod 1.5.2. The frozen engine is in `code/human/G2_R3_R_engine.R`. It performs `filterByExpr` with `min.count=10` and `min.total.count=15`, TMM normalization, robust edgeR quasi-likelihood fitting with `legacy=FALSE`, and BH adjustment genome-wide and separately across the prespecified testable target family.

## Mouse myocardial models

The locked model uses R 4.4.3 and DESeq2 1.46.0. It fits ethanol-versus-saline contrasts separately in untreated (C1) and antibiotic-pretreated (C2) strata and a same-chip untreated sensitivity analysis (S1). No antibiotic main effect or interaction is estimated.

## Source data

Obtain source data from the public accessions in `metadata/source_accessions.tsv`. Do not substitute undocumented samples or alter the frozen cohort definitions.

## QA

The scripts in `code/qa/` verify arithmetic, normalization, diagnostic structure, and readback of frozen outputs without fitting new biological models.
