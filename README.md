# Alcohol Cardiac Transcriptomics Reproducibility

Supporting code and derived results for the manuscript **“Context-dependent cardiac transcriptional responses to ethanol across human cardiac cultures and mouse myocardium, with separate peripheral immune evidence.”**

## Scope

This repository is a reproducibility compendium for secondary analyses of publicly available cardiac transcriptomic datasets and separately contextualized peripheral immune evidence. It contains analysis scripts, frozen derived result tables, publication figures, sample-design metadata, software provenance, and SHA256 manifests.

The release does **not** redistribute third-party raw/source datasets or private correspondence. Source datasets should be obtained from their original repositories using the accessions listed in `metadata/source_accessions.tsv`.

## Author

**Reuben S. Maghembe**  
ORCID: 0000-0003-2453-5993

Affiliations used for the manuscript:

1. Department of Microbiology and Parasitology, Faculty of Medicine, St. Francis University College of Health and Allied Sciences (SFUCHAS), Ifakara, Tanzania.
2. Tanzania Infectious Disease Institute (TIDI), Kilimanjaro, Tanzania.
3. Department of Omics and Computational Biology, AfroBiomics Co. Ltd., Dar es Salaam, Tanzania.

## Analyses represented

- Human cardiac spheroids, GSE218604: historical edgeR robust quasi-likelihood analysis.
- Mouse myocardium, GSE294937: DESeq2 C1 and C2 primary contrasts and S1 same-chip sensitivity analysis.
- Human comparator evidence: GSE125917 and GSE195981.
- Peripheral immune context: rhesus PBMC evidence associated with BioProject PRJNA523863.
- Human-mouse target mapping and derived cross-context tables.

## Repository structure

- `code/human/` — frozen human cardiac edgeR engine.
- `code/mouse/` — frozen mouse DESeq2 analysis script.
- `code/qa/` — independent readback and diagnostic QA scripts.
- `code/figures/` — figure-generation script.
- `design/` — frozen mouse sample design.
- `protocols/` — locked mouse analysis protocol.
- `derived_results/` — Supplementary Tables S1–S14 and descriptions.
- `figures/` — editable SVG and 1200-dpi PNG figures.
- `provenance/` — R session information and historical methodology metadata.
- `metadata/` — accessions, software versions, and scope boundaries.

## Reproduction boundaries

The human engine expects the original GSE218604 count matrix and frozen target mapping as command-line inputs. The mouse analysis expects a prepared `counts.tsv` derived from the published GSE294937 Supplementary Table S1 and the included frozen design. These third-party source data are deliberately not bundled here.

The mouse analysis does not estimate an antibiotic main effect or an ethanol-by-antibiotic interaction because pretreatment is confounded with sequencing chip in the published 14-mouse cohort. S1 is a sensitivity analysis and is not an independent biological replication.

## Integrity

`SHA256SUMS.txt` records the byte-level hashes of every release payload file except the manifest itself.

## Funding and competing interests

No funding was received for this study. The author declares no competing interests.

## Citation and DOI

A `CITATION.cff` file is included for GitHub citation metadata. The archival DOI will be minted through Zenodo from the versioned GitHub release. Once assigned, the DOI should be added to the manuscript and repository landing page.

## License

This repository uses a mixed-license model. Software code under `code/` is licensed under the MIT License. Author-generated figures, derived result tables, design and metadata files, protocols, provenance records, and documentation are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0), unless otherwise noted. Third-party source datasets are not redistributed and are not covered by these licenses. See `LICENSE` for details.
