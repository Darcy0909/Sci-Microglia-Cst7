# Cross-cohort 7 dpi microglial pseudobulk differential expression (edgeR QL)
# and primary four-state Kitagawa decomposition (Fig. 1b-e; Fig. 2; Fig. S2).

source("config/config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "02_microglia_screen_decomposition")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Cross-cohort 7 dpi microglial pseudobulk screen (Fig. 1b).
# GSE162610 compares two uninjured (GSM4955359, GSM4955360) vs. two 7-dpi (GSM4955367, GSM4955368)
# 10x 3' v2 libraries adjusted for sample preparation; GSE189070 descriptively compares 7-dpi
# (GSM5694215) vs. uninjured (GSM5694211) TMM log2 CPM (prior.count = 1).
p_pb <- file.path(data_dir, "microglia_pseudobulk_ensembl_counts.rds")
if (file.exists(p_pb)) {
  pb_in <- readRDS(p_pb)
  pb_primary <- run_pseudobulk_screen(pb_in$counts_162, pb_in$counts_189, pb_in$prep_162)
  write_csv_clean(pb_primary, file.path(res_dir, "pseudobulk_screen_primary_10772.csv"))
}

# 2. Library-level temporal expression summary and primary four-state Kitagawa decomposition (Fig. 2).
p_seu <- file.path(out_dir, "01_scrna_integration", "seurat_final_143947.rds")
if (!file.exists(p_seu)) p_seu <- file.path(data_dir, "seurat_final_143947.rds")
if (!file.exists(p_seu)) {
  stop("Missing reviewed single-cell Seurat object: ", p_seu,
       ". Run analysis_r/01_scrna_qc_integration_annotation.R or prepare per README.md.")
}

seu <- readRDS(p_seu)
mg <- subset(seu, subset = celltype_broad_final == "Microglia")
rm(seu)
invisible(gc())

counts_cst7 <- as.numeric(LayerData(mg, assay = "RNA", layer = "counts")["Cst7", ])
log_cst7 <- as.numeric(LayerData(mg, assay = "RNA", layer = "data")["Cst7", ])

cell_df <- data.frame(
  cell_id = colnames(mg),
  dataset = as.character(mg$dataset),
  gsm = as.character(mg$sample),
  day = ifelse(mg$injury_time == "Uninjured", 0, as.numeric(gsub("[^0-9.]", "", mg$dpi))),
  primary_state = as.character(mg$celltype_final),
  cst7_pos = as.integer(counts_cst7 > 0),
  cst7_log = log_cst7,
  stringsAsFactors = FALSE
)

lib_summary <- do.call(rbind, lapply(split(cell_df, cell_df$gsm), function(dg) {
  data.frame(
    dataset = dg$dataset[1],
    gsm = dg$gsm[1],
    day = dg$day[1],
    n_microglia = nrow(dg),
    cst7_pct_detected = 100 * mean(dg$cst7_pos),
    cst7_mean_logRNA = mean(dg$cst7_log),
    stringsAsFactors = FALSE
  )
}))
lib_summary <- lib_summary[order(lib_summary$dataset, lib_summary$day, lib_summary$gsm), ]
write_csv_clean(lib_summary, file.path(res_dir, "microglia_cst7_timecourse_by_library.csv"))

primary_dec <- do.call(rbind, lapply(split(cell_df, cell_df$dataset), function(dc) {
  rbind(
    kitagawa_decompose(dc, "primary_state", "pct_positive"),
    kitagawa_decompose(dc, "primary_state", "mean_logRNA")
  )
}))
write_csv_clean(primary_dec, file.path(res_dir, "primary_kitagawa_decomposition.csv"))
