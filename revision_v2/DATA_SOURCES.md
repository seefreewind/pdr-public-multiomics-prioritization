# Data sources and release boundaries

This release distributes derived results and minimal saved inputs for downstream replay. It excludes full raw datasets, FinnGen genome-wide statistics and EyeGEx expression-weight files.

| Source | Role | Access |
| --- | --- | --- |
| GSE165784, GSE245561 | PDR fibrovascular-membrane single-cell discovery and saved annotation context | NCBI GEO, search each accession |
| GSE102485, GSE94019, GSE60436 | External bulk transcriptomic contrasts | NCBI GEO, search each accession |
| GSE160306 / GSE160310 | Retinal bulk and linked series context | NCBI GEO, search each accession |
| FinnGen R13 diabetic-retinopathy endpoints | Candidate-level human association evidence | https://www.finngen.fi/en/access_results |
| EyeGEx retinal expression weights | Retinal TWAS context and candidate-level summaries | Original EyeGEx/FUSION resources documented in the study |
| DRAC2022 / OCTA resources | Unpaired imaging-informed biological context | Original dataset resources; no paired image-omics data here |
| Ocular proteomic resources | Secondary annotation and reconstructed eligibility context | Original study repositories; no raw proteome redistribution |

`replay_inputs/` contains archived candidate-level statistics and public sample/barcode labels required by the declared commands. `tables/` contains cleaned supplementary workbook TSV exports. These are processed outputs, not newly generated experimental observations. Absolute workstation prefixes in three source tables were replaced by portable provenance labels; numeric strings and scientific identifiers were retained.

Historical source scripts in `replay_inputs/historical/` provide functions for the current figure wrapper. Their inclusion does not certify the upstream analysis. Preserve source attribution and original third-party access/license terms. Historical orientation, feature-identity and candidate-selection timing gaps remain unresolved.
