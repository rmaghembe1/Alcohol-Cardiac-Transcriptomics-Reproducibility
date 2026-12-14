# Supplementary table descriptions and interpretation guide

Supplementary material accompanying the manuscript. The tables retain source-specific estimates, missingness, statistical families and descriptive observations; no pooled statistical inference is implied.

**S1.** Prespecified 22-gene cardiac panel context crosswalk, including the historical human edgeR statistics, the three source-verified GSE125917 estimates, selected GSE195981 library-order summaries, rhesus result-table coverage and mouse DESeq2 statistics. Source-specific multiplicity families remain distinct.

**S2.** Human–mouse gene mapping. Twenty-one strict one-to-one pairs match the archived MGI report; CCL2/Ccl2 does not qualify as a strict one-to-one pair. Literal rhesus symbols are not certified orthology assignments.

**S3.** Historical GSE218604 genome-wide edgeR quasi-likelihood results, 16,555 tested genes. The target-family adjustment (17 testable genes) is separately reported in S1.

**S4–S6.** Complete mouse C1, C2 and S1 result tables, respectively, retaining all 23,930 original source rows per contrast and explicit filtered or unavailable estimates. S1 is a same-chip sensitivity analysis sharing six C1 animals, not an independent replication cohort.

**S7.** C1–S1 coefficient and statistical sensitivity comparison. The two analyses share animals; directional agreement is not an independent replication measure.

**S8.** Mouse sample diagnostics, including library assigned-count totals, size factors and PCA information as supplied in the original P3_P4 table. Assigned feature totals are not total sequencing-read depth.

**S9.** Historical 23-gene source-context register (161 rows = 23 genes × seven contexts). The register predates the new mouse reanalysis and contains the historical GSE218604 human cardiac comparison and six source-reported rhesus PBMC contrasts. The cardiac results are the independent edgeR reanalysis of the deposited human data; the PBMC statistics are the archived published values. TBK1 is the additional immune-context gene, outside the 22-gene cardiac testing family. MH.MC, MM.MC and MH.MM designate male heavy vs control, moderate vs control and heavy vs moderate resting PBMC comparisons. CS.CNS, HS.HNS and MS.MNS designate LPS-stimulated vs unstimulated cultured PBMC within control, heavy and moderate drinking groups, respectively. Source FDR families are retained separately; PLN's target-family-only significance is in S1, not the genome-wide FDR indicator in S9. Blank fields reflect unavailable/not applicable statistics; literal NA preserves source-reported missing statistics (e.g., PRKG1 in MH.MC). A missing exact symbol in a published table does not imply no expression. The historical column named replication_grade describes source type, not proof of biological replication. No pooled cardiac–immune test or alcohol-by-LPS interaction was computed.

**S10.** Six GSE195981 library identities and links to BioSample, experiment and run accessions. Nominal conditions are control, 100 mM ethanol and 100 mM ethanol + 1 μM losartan (24-h treatment groups). Library labels and distinct accessions do not establish independent culture units or pairing.

**S11.** Author-deposited FPKM for nine selected GSE195981 genes across six libraries (54 values), including original Entrez identifiers and transcript annotations. The FPKM and NCBI count representations refer to the same libraries. No claim of RSEM reference-build verification is made here.

**S12.** NCBI uniform integer feature counts for the nine selected GSE195981 genes (54 values). These are a different processing representation of S11's libraries. They are not a separate experiment and are not fitted here.

**S13.** Assigned-feature CPM derived from S12 using the corresponding total assigned counts in the complete NCBI count table, not raw sequencing depth. Formula: CPM = 1,000,000 × gene count / total assigned gene counts in the same library. The retained assigned-count totals are listed below. No pseudocounts or log transformation.

**S14.** Descriptive two-library midpoints and ranges for nine genes in each of the author FPKM and assigned-feature CPM representations (18 rows). Midpoint = (library 1 + library 2)/2. “all_second_above_first” requires min(second group) > max(first group); “all_second_below_first” requires max(second group) < min(first group); otherwise the ranges overlap or touch. Range endpoints are displayed to the original rounded precision. These are observed library orderings, not inferential treatment effects or rescue estimates. AGTR1 and NOX4 are outside the frozen 22-target family; no family was expanded.

## GSE195981 assigned-count denominators

| Library | Assigned gene-count total |
|---|---:|
| GSM5857233 | 10200438 |
| GSM5857234 | 10186171 |
| GSM5857235 | 10355738 |
| GSM5857236 | 10138891 |
| GSM5857237 | 10033900 |
| GSM5857238 | 10308975 |

These totals derive from the retained NCBI assigned-count summaries. The selected CPM values were independently recalculated from the retained integer counts and totals; upstream quantification was not independently revalidated.

