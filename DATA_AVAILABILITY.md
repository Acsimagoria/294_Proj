# Data and code availability

All analyses use public data from cancer cell line studies and public annotation databases. No unpublished experimental dataset is included in this project.

## Data

| Dataset | Source and release |
| --- | --- |
| ProCan-DepMapSanger proteomics | [Figshare release v1](https://doi.org/10.6084/m9.figshare.19345397.v1), [averaged intensities](https://ndownloader.figshare.com/files/34411172), [model mapping](https://ndownloader.figshare.com/files/34411133), [ProCan release 2025-02-11](https://cog.sanger.ac.uk/cmp/download/Proteomics_20250211.zip) |
| ProCan individual DIA-MS runs | Same study archive, [run mapping](https://ndownloader.figshare.com/files/34411136), [replicate intensities](https://ndownloader.figshare.com/files/34411235), [readme](https://ndownloader.figshare.com/files/36155439) |
| Cell Model Passports RNA | [Merged RSEM counts and TPM, 2026-03-23](https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip) |
| Cell Model Passports annotations | [Model metadata, 2026-10-13](https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv), [gene identifiers, 2024-12-12](https://cog.sanger.ac.uk/cmp/download/gene_identifiers_20241212.csv), [growth rates, 2022-09-07](https://cog.sanger.ac.uk/cmp/download/growth_rate_20220907.csv), [copy-number catalogue](https://cellmodelpassports.sanger.ac.uk/downloads). The original donor script also lists [the CNV summary](https://cog.sanger.ac.uk/cmp/download/cnv_summary_latest.csv.gz). |
| CCLE TMT proteomics | Nusinow et al., 2020, [Gygi lab normalized protein matrix](https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz) |
| DepMap 24Q2 RNA | [Model.csv](https://ndownloader.figshare.com/files/46489732), [log-transformed expression](https://ndownloader.figshare.com/files/46490878), [release documentation](https://ndownloader.figshare.com/files/46500415) |
| Complex Portal | [Human complex table](https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv). Used in the partner prediction analyses. |
| CORUM | [CORUM database](https://mips.helmholtz-muenchen.de/corum/), [human TSV](https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt) (2026-11-23 snapshot in the lineage archive). The latent-model analyses used a CORUM GMT from [Enrichr](https://maayanlab.cloud/Enrichr/). |
| HGNC | [Approved gene identifiers](https://www.genenames.org/download/), snapshot retrieved 2026-11-23 for the lineage analysis |
| UbiBrowser | [UbiBrowser 3.0 literature E3-substrate relationships](http://ubibrowser.bio-it.cn/ubibrowser_v30/download/literature/literature.E3.txt.gz), snapshot retrieved 2026-11-23 |
| gnomAD | [v2.1.1 loss-of-function constraint metrics by gene](https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz) |
| UniProt | [UniProtKB](https://www.uniprot.org/), reviewed human protein annotations |
| STRING | [STRING downloads](https://string-db.org/cgi/download), optional interaction-network analysis |

The donor archive did not contain the exact release identifiers for its gene-level copy-number table, CORUM GMT, UniProt annotation table or optional STRING files. The catalogue links identify the sources, but a current export may differ from the original snapshot. The partner input checksums are in `partner_prediction/inputs/SHA256.json` and the source-file fingerprints are in `partner_prediction/inputs/sources.json`. The lineage and partner measurement panels were assembled separately.

## Code

This repository contains the scripts for the partner measurement and held-out tissue analyses, together with the original proteomics latent-model study under [exploratory/latent_models](exploratory/latent_models/README.md). The main entry point is `python run.py`. The latent-model study has its own inputs and environment documented in its README. Its original summary and selected numerical logs are included there. Raw matrices and fitted weights for that study are obtained or generated separately.

For submission, the repository can be shared as a GitHub link or archived as a tar.gz containing its source files.
