# Microglial *Cst7* Heterogeneity and Lysosomal Programs After Spinal Cord Injury

Analysis scripts accompanying the manuscript:

> **Single-Cell and Spatial Transcriptomics Characterize Microglial *Cst7* Expression Heterogeneity and Associated Lysosomal Programs After Spinal Cord Injury**

## Repository Structure

```text
sci-microglia-cst7/
├── README.md
├── LICENSE
├── .gitignore
├── config/
│   ├── config.R                                    # Shared paths, random seed, and curated gene panels
│   ├── helpers.R                                   # Reusable statistical, decomposition, scoring, GSEA, and spatial functions
│   ├── gene_panels.csv                             # Tabular definitions of all curated gene panels
│   └── session_info.txt                            # R 4.6.0 environment and core package versions
├── analysis_r/                                     # Primary analysis pipeline (Figs. 1-5; Figs. S1-S5)
│   ├── 01_scrna_qc_integration_annotation.R        # Per-library QC, Harmony integration, DoubletFinder, and annotations
│   ├── 02_microglia_screen_and_decomposition.R     # Cross-cohort pseudobulk screen and primary Kitagawa decomposition
│   ├── 03_within_microglia_cst7_programs.R         # Primary 7 dpi Cst7-high vs. Other Cst7+ GSEA and module regressions
│   ├── 04_snrna_and_visium_spatial.R               # 7 dpi snRNA-seq profiling and Visium spatial Models A-C
│   └── 05_bulk_rnaseq_enrichment.R                 # Two-cohort 7 dpi bulk RNA-seq DESeq2, GSEA, and CAMERA
└── sensitivity_r/                                  # Robustness and sensitivity analyses (Figs. S6-S13)
    ├── 01_resolution_lineage_reembedding.R         # Multi-resolution (4-21 clusters), exclude-2,081, mtRNA cutoff, and re-embedding
    ├── 02_continuous_activation_and_9genes.R       # Continuous Cst7 activation-adjusted models, paired GSEA, and 9-gene panel
    └── 03_spatial_lineage_spline_gls.R             # Visium 6-lineage, 2D spline, spatial GLS, lesion-zone, and Moran's I
```

## Public Datasets

All public transcriptomic datasets analyzed by these scripts are available from NCBI Gene Expression Omnibus (GEO). Raw sequencing matrices, intermediate `.rds` objects, and supplementary numerical source tables (Online Resource 1) are not stored in this repository.

| GEO Series | Modality | Injury Model / Samples Used | Reference | Link |
|---|---|---|---|---|
| `GSE162610` | scRNA-seq (10x Genomics) | Contusion SCI (10 libraries, 0–7 dpi) | Milich et al., *J Exp Med* 2021 | https://identifiers.org/geo:GSE162610 |
| `GSE189070` | scRNA-seq (10x Genomics) | Hemisection SCI (8 libraries, 0–90 dpi) | Hou et al., *FASEB J* 2022 | https://identifiers.org/geo:GSE189070 |
| `GSE196928` | scRNA-seq & Bulk RNA-seq | Contusion SCI (`GSM5904827` 7 dpi scRNA-seq; vehicle arm bulk `GSM5904811`–`GSM5904817`) | Brennan et al., *Nat Commun* 2022 | https://identifiers.org/geo:GSE196928 |
| `GSE234774` | snRNA-seq & 10x Visium | Crush SCI (`GSM7474487`–`GSM7474488` 7 dpi snRNA-seq; 36 Visium sections across 9 mice) | Skinnider et al., *Nature* 2024 | https://identifiers.org/geo:GSE234774 |
| `GSE249615` | Bulk RNA-seq | Contusion SCI (3 sham, 3 SCI at 7 dpi: `GSM7951655`–`GSM7951660`) | Ke et al., *Front Cell Neurosci* 2024 | https://identifiers.org/geo:GSE249615 |

## Expected Local Inputs

Place downloaded GEO matrices and metadata files under `data/` in the repository root (or set environment variables `SCI_CST7_DATA_DIR` and `SCI_CST7_OUT_DIR`). Each script checks for its required inputs and stops with a descriptive error if absent:

- `data/sample_metadata_18gsm.csv`: 18-library scRNA-seq manifest exported from `Table S2 Sample Metadata` in Online Resource 1 (`gsm`, `dataset`, `injury_time`, `dpi`).
- `data/GSE162610/<GSM>/` and `data/GSE189070/<GSM>/`: 10x Genomics count directories downloaded from GEO.
- `data/cell_annotation_metadata_table_s15.csv`: cell-level annotations exported from `Table S15 Cell Metadata` in Online Resource 1 (or pre-assembled `data/seurat_final_143947.rds`).
- `data/microglia_pseudobulk_ensembl_counts.rds`: Ensembl-keyed per-library summed raw microglial UMI matrices (`counts_162`, `counts_189`, preparation factor `prep_162`, and optional `counts_162_excl2081`, `counts_189_excl2081`).
- `data/microglia_7dpi_three_libraries.rds`: named list (`GSM5904827`, `GSM4955367`, `GSM4955368`) containing raw `counts`, LogNormalize `norm` (`scale.factor = 10000`), and `meta` (`nCount_RNA`, `subtype`, `reassigned_from_astrocyte`).
- `data/GSE234774/snrna_7dpi_counts.rds` and `snrna_7dpi_metadata.csv`: filtered count matrix and author hierarchical labels for `GSM7474487` and `GSM7474488`.
- `data/visium_7dpi_12sections_spots.csv`: 7 dpi Visium spot table exported from `Table S14 Visium Spot Data` in Online Resource 1 (plus optional `data/GSE234774/visium_7dpi_counts.rds` to score the six lineage signatures from raw counts).
- `data/GSE249615/counts_7dpi.rds` and `data/GSE196928/counts_7dpi.rds`: lists containing raw integer `counts`, sample `meta` (`condition`: `Sham`/`SCI`, vehicle arm only for `GSE196928`), and named Entrez mapping vector `entrez_map`.

## Running the Analysis

Execute scripts from the repository root using `Rscript --vanilla`:

```bash
# Primary analyses (Figs. 1-5; Supplementary Figs. S1-S5)
Rscript --vanilla analysis_r/01_scrna_qc_integration_annotation.R
Rscript --vanilla analysis_r/02_microglia_screen_and_decomposition.R
Rscript --vanilla analysis_r/03_within_microglia_cst7_programs.R
Rscript --vanilla analysis_r/04_snrna_and_visium_spatial.R
Rscript --vanilla analysis_r/05_bulk_rnaseq_enrichment.R

# Robustness and sensitivity analyses (Supplementary Figs. S6-S13)
Rscript --vanilla sensitivity_r/01_resolution_lineage_reembedding.R
Rscript --vanilla sensitivity_r/02_continuous_activation_and_9genes.R
Rscript --vanilla sensitivity_r/03_spatial_lineage_spline_gls.R
```

## Mapping Between Scripts and Manuscript Outputs

| Script | Main Figures | Supplementary Figures | Online Resource 1 Tables |
|---|---|---|---|
| `analysis_r/01_scrna_qc_integration_annotation.R` | Fig. 1a | Fig. S1 | Tables S2, S15 |
| `analysis_r/02_microglia_screen_and_decomposition.R` | Figs. 1b–e, 2 | Fig. S2 | Tables S3, S4, S7 |
| `analysis_r/03_within_microglia_cst7_programs.R` | Fig. 3 | Fig. S3 | Tables S3, S6, S8, S9 |
| `analysis_r/04_snrna_and_visium_spatial.R` | Fig. 4 | Fig. S4 | Tables S3, S12, S14 |
| `analysis_r/05_bulk_rnaseq_enrichment.R` | Fig. 5 | Fig. S5 | Tables S3, S5, S11 |
| `sensitivity_r/01_resolution_lineage_reembedding.R` | Figs. 1–3 | Figs. S6–S10 | Tables S3, S7, S8 |
| `sensitivity_r/02_continuous_activation_and_9genes.R` | Fig. 3 | Figs. S11–S12 | Tables S3, S6, S8–S10 |
| `sensitivity_r/03_spatial_lineage_spline_gls.R` | Fig. 4 | Fig. S13 | Tables S3, S6, S12 |

## Software Environment

Analyses were run in **R 4.6.0**. Core package versions are recorded in [`config/session_info.txt`](config/session_info.txt).

## License

This code is released under the [MIT License](LICENSE).
