# PDR public multi-omics candidate prioritization audit

## Current release: jag-revision-v2

The current workflow is in **[revision_v2/](revision_v2/README.md)**. It contains tested relative-path code, necessary saved inputs, cleaned supplementary TSV exports and figure dependencies for the Journal of Applied Genetics revision. The remaining root outputs, reports and scripts below are historical materials, not the current workflow. No new manuscript files or reviewer correspondence are included in this release.

From `revision_v2/`, use an isolated Python environment and run:

```sh
python -m pip install -r requirements.txt
python scripts/replay_downstream.py --inputs replay_inputs --output replay_test
python scripts/replay_clusters_V2.py
python scripts/figure_parts_V2.py
python scripts/figures.py
```

These commands replay downstream ranking, TWAS multiple-testing checks, bulk consistency, saved-label cluster comparisons and figures. They do not certify raw-count discovery, fresh Harmony fitting, complete gene remapping or FUSION allele/model orientation. Candidate eligibility was retrospectively reconstructed and its historical timing remains unknown. TWAS supports association, not causality or colocalization. OCTA is unpaired biological context. Rank stability is not biological validity or evidence of superiority to a single layer.

See [data sources and reuse boundaries](revision_v2/DATA_SOURCES.md). Author-owned code and derived results in this revision are licensed under CC BY 4.0, confirmed on 2026-12-09. Third-party resources retain their original terms. The updated LICENSE and Zenodo record description supersede the earlier pending-authorization notice in the unchanged curated ZIP.

**Current archive:** [10.5281/zenodo.25010220](https://doi.org/10.5281/zenodo.25010220), version `jag-revision-v2`, published 2026-12-09 under CC BY 4.0. Its curated ZIP is byte-identical to the GitHub release asset (18,073,703 bytes; MD5 `5599b2d59ffacfd4c3973ea565ccda88`; SHA-256 `364135cabe989b5aaa8a65131775c84602059f8ad9aa2deabb4556c70e22789b`). This is a manually deposited new version, not an assertion that automatic GitHub-to-Zenodo synchronization is enabled.

DOI 10.5281/zenodo.21404212 denotes the previous repository archive; 10.5281/zenodo.21270143 denotes a separate earlier project archive. Neither denotes `jag-revision-v2`. The historical availability wording below must not be used for this revision.

---

## Historical repository description

This repository contains the reproducible manuscript-support package for a
public-data, secondary evidence audit and candidate prioritization study in
proliferative diabetic retinopathy (PDR).

The project is framed as a retrospective audit of a frozen, project-defined
430-gene candidate universe. It is not a same-patient multimodal fusion study
and does not claim independent molecular validation, clinical prediction or
treatment readiness.

## Main contents

- `outputs/jtm_manuscript_round6_discussion_enhanced.docx`: Round 6 scientific manuscript.
- `outputs/jtm_manuscript_round6_blinded.docx`: blinded manuscript version.
- `outputs/jtm_discussion_round6.docx`: standalone revised Discussion.
- `outputs/jtm_references_round6.docx`: standalone reconstructed references.
- `outputs/*.tsv`: reconstructed candidate universe, shortlist derivation and sensitivity outputs.
- `outputs/figures/`: main figure files in PDF, SVG and PNG formats.
- `reports/`: Round 6 discussion/reference audit, literature log, gene evidence map, method-reference audit and QC reports.
- `scripts/round6/build_round6_discussion_package.py`: script used to regenerate Round 6 manuscript-support files.
- `scripts/qc/check_round6_discussion_references.py`: Round 6 QC checks.

## Reproducibility boundary

The archived 430-gene universe can be reconstructed from frozen primary-ranking
outputs. The earlier upstream reduction from broader candidate exports to this
430-gene universe is not fully recoverable. The manuscript therefore describes
the work as a frozen-universe secondary evidence audit.

## Data availability

This repository contains scripts, processed summary tables, manuscript files,
figures and audit reports. It does not include restricted raw public-data
downloads, large single-cell objects or controlled-access resources.

Raw public datasets should be obtained from their original repositories using
the accessions reported in the manuscript and audit files.

## Citation and archival DOI

The manuscript-support archive corresponding to this repository is available
through Zenodo:

https://doi.org/10.5281/zenodo.21404212

Suggested data-availability wording:

`The analysis code and processed, non-restricted manuscript-support files are available at GitHub: https://github.com/seefreewind/pdr-public-multiomics-prioritization. The version corresponding to this manuscript has been archived at Zenodo: https://doi.org/10.5281/zenodo.21404212. Raw public datasets should be obtained from the original repositories using the accessions reported in the manuscript.`
