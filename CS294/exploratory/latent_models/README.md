# Protein latent models and cross-study prediction

This directory contains the original model and analysis scripts for the protein representation study. It is independent of the repository's partner prediction and lineage pipelines. [REPORTED_RESULTS.md](REPORTED_RESULTS.md) contains the corrected December 16 summary, and `reported_scores/` contains selected stdout from the original analyses. The data sources for both parts of the project are listed in [DATA_AVAILABILITY.md](../../DATA_AVAILABILITY.md).

## Environment and inputs

Use a separate Python 3.11 environment for this work. Install a PyTorch build appropriate for the machine and the packages listed in `requirements.txt`. The original setup log recorded PyTorch 2.14.1 with CUDA 12.6. Scripts that train models can require a GPU and several hours.

Run commands from this directory. The download scripts retrieve the fixed public file versions listed in the source where available.

```sh
python -m pip install -r requirements.txt
mkdir -p data/raw data/ext data/annot out logs paper/tab
bash src/download.sh
bash src/download_ext.sh
```

Unpack the ProCan and RNA archives in `data/raw/`. Use the ProCan protein matrix with the header containing UniProt IDs and gene symbols for the distribution analysis. Run `s2_rna_prep.py` with the expected-count and TPM files extracted from the merged RNA archive and the matching model list. The TPM file is already log2(TPM+1).

The ancillary analyses expect the following files, which the GitHub snapshot did not contain. The exact release identifiers of four inputs are unavailable in that snapshot.

| Local path | Source |
| --- | --- |
| `data/ext/corum/corum_enrichr.gmt` | Enrichr CORUM GMT, human complexes |
| `data/ext/gnomad/lof_v211.bgz` | gnomAD v2.1.1 gene constraint table |
| `data/raw/cnv_genes.csv.gz` | Cell Model Passports gene-level copy-number table |
| `data/annot/human_sp.tsv.gz` | Reviewed human UniProt annotation TSV |
| `data/raw/string_info.txt.gz`, `data/raw/string_links.txt.gz` | Optional human STRING annotations and links |

See the source file for the expected columns. The gene-level copy-number input differs from the CNV summary file retrieved by the download script. The additional annotations are listed in the data availability document.

## Analysis scripts

The original filenames are retained because scripts and launch recipes refer to each other by name.

| Analysis | Scripts in `src/` |
| --- | --- |
| Distribution analysis and RNA preparation | `s1_dist.py`, `s2_rna_prep.py`, `s3_scvi.py`, `s8_ccle_prep.py` |
| Latent representations, reconstruction and evaluation | `protvae.py`, `train_protvae.py`, `train_v2.py`, `train_v3.py`, `train_v4.py`, `s4_map.py`, `s5_decompose.py`, `s5b_decompose.py`, `s5c_fast.py`, `s7_leakfree.py` |
| Cross-platform transfer and calibration | `s9_crossplatform.py` through `s16_transfer.py`, `s26_calibration.py` |
| Measurement reliability, partners and direct-target controls | `s21_reliability.py`, `s22_graph.py`, `s22b_ceiling.py`, `s23_slopes.py`, `s27_budget.py`, `s27b_rna_within.py` |
| Tissue transfer and panel selection | `s18_dist_lineage.py`, `s24_tissue.py`, `s25_anchors.py`, `s25b_controls.py`, `s28_screened.py`, `s29_sanity.py` |
| Additional biological and technical checks | `s6_interpret.py`, `s31_zeroshot.py`, `s32_regulators.py`, `s33_compare.py`, `s34_technical.py`, `s35_dimension.py`, `s36_embed.py` |

The original Slurm recipes and rerun scripts record training options, model configurations and output locations. Activate the environment before submitting jobs from this directory, and select a cluster partition if required. The recipes describe several rounds of experiments and are not a single one-command workflow. The original numerical check is `python src/audit_paper.py` after regenerating its expected output files. The supplied snapshot did not include the paper tree, raw matrices, intermediate output tables or checkpoints, so the plotting, table-generation and audit scripts require those regenerated outputs.

## Provenance

Source snapshot e83e90a39203a75dd4eb7ffd5dbf03db21412b22. The scientific Python code retains its original model implementations, parameters, data selection and metrics. Local project paths were made relative and site-specific environment activation and scheduler partitions removed. The manifest records each source script's original and packaged hashes. No new model was fitted or result substituted during packaging. The accompanying numerical logs are evidence from individual original runs. Where an older output differs from the corrected summary, consult the corrections in that summary.
