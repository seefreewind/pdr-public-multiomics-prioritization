# Revision V2 downstream replay package (Online Resource 2)

Article: Integrating cell-type-resolved transcriptomics with human genetic evidence prioritizes candidate genes in proliferative diabetic retinopathy
Journal: Journal of Applied Genetics
Authors: Yi Zha; Da Lin; Ying Chen; Yue Liu; Yu Zhang
Affiliations: 1 The Second Affiliated Hospital of Wenzhou Medical University, Wenzhou, Zhejiang, China. 2 Wenzhou Medical University, Wenzhou, Zhejiang, China.
Correspondence: Yu Zhang, affiliation 1; zhangyu1@wzhealth.com; ORCID 0000-0001-8579-3692.

Online Resource 1 is the XLSX with Tables S1-S22; Online Resource 3 is PDF Supplementary Information. The 430 eligible candidates, primary average-tie ranks/scores and historical archive are unchanged. The primary rank file retains archived preprocessing fields; `primary_genomic_score`, `primary_genomic_rank` and `*_neutral_rank` are authoritative for current primary output. `bulk_rank` and `primary_borda_score` are archived fields, not current average-tie components.

## Tested, bounded commands

From `current`, in an environment satisfying `requirements.txt`, run:

```sh
python scripts/replay_downstream.py --inputs replay_inputs --output replay_test
python scripts/replay_clusters_V2.py
python scripts/figure_parts_V2.py
python scripts/figures.py
```

The first command verifies primary/family-balanced ranking, endpoint/global TWAS BH and bulk concordance. The second recalculates six partition comparisons, sample/dataset composition, enrichment and retention from archived cell labels with exact sample-prefixed barcode checks. It does not refit upstream Harmony. All 21 archived clusters contain both datasets; concentration is not cell-identity validation. The third generates readable Supplementary Fig. S1a-i parts from those data; the fourth regenerates the five main and other supplementary figures with lowercase panel labels. The declared commands use bundled relative inputs, not private raw-data paths or network retrieval. This package is tested after extraction; author-side logs record actual execution. No fresh raw-count discovery, full FUSION/allele/weight orientation, complete remapping or independent biological validation is claimed.

## Interpretation and historical records

Candidate eligibility is retrospectively reconstructed and its timing remains unknown. Rank stability is not biological validity; higher held-out AUROC accompanies lower AP and top-30 recovery. FinnGen endpoints concern broader DR, not PDR-specific outcomes; FinnGen and TWAS share GWAS information. MHC records remain in BH, but selected MHC genetic inputs receive midpoint rank 215.5 and 215.5 points. The 33/36 MHC concentration limits broad independent genetic interpretation. The archived 30% mitochondrial threshold preserves discovery provenance; it is not an optimized or general PDR cutoff. Sample identifiers do not prove independent donors. Historical numerical-zero marker P exports are preserved and flagged as compatible with underflow; exact P/log P is unavailable and no small P values were invented.

The earlier DOI 10.5281/zenodo.21270143 has creator `zhang` and is not a deposit of this revision. Unknown historical 30,887 feature identities, original GTF/remapping and FUSION orientation remain unresolved. OCTA is unpaired biological context. Third-party data retain original access/licence terms.

This public subset omits the original historical ZIP, internal audit snapshots and manuscript-generation scripts. Historical source functions required by the figure wrapper remain in `replay_inputs/historical/`; these do not certify upstream analyses. Only the commands above were tested in the declared scope. `tables/` exports the cleaned final workbook, preserving scientific identifiers and numeric values while removing local absolute parents. Complete composition/correspondence CSVs are in `analysis/cluster_V2`. `REPLAY_VERIFICATION.json` records clean-copy command outcomes; `SHA256SUMS.json` identifies release files. The cluster writer now uses the same output directory as the figure-part reader. This portability correction does not alter analysis operations.
