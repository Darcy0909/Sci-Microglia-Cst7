# Single-nucleus RNA-seq cell-type profiling (GSE234774, 7 dpi) and primary
# 10x Visium spatial regression Models A-C across 12 sections (Fig. 4; Fig. S4).

source("config/config.R")

suppressPackageStartupMessages({
  library(Matrix)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "04_snrna_and_spatial_primary")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# 1. 7 dpi snRNA-seq cell-type profiling across hierarchical author annotations (Fig. 4a).
summarize_snrna_7dpi <- function(counts_mat, nuclei_meta,
                                 genes = c("Cst7", "P2ry12", "Tmem119", "Hexb",
                                           "Adgre1", "Ctsd", "Apoe", "Trem2"),
                                 layers = c("layer2", "layer3")) {
  genes_avail <- intersect(genes, rownames(counts_mat))
  sub_cnt <- as.matrix(counts_mat[genes_avail, nuclei_meta$barcode, drop = FALSE])
  norm_mat <- log1p(sweep(sub_cnt, 2L, nuclei_meta$nCount_RNA / 10000, "/"))

  all_layers <- paste0("layer", 1:5)
  rows <- list()
  for (ly in layers) {
    parent_cols <- all_layers[seq_len(match(ly, all_layers) - 1L)]
    key_cols <- intersect(c("gsm", parent_cols, ly), names(nuclei_meta))
    grp_key <- do.call(paste, c(nuclei_meta[key_cols], sep = "||"))
    idx_list <- split(seq_len(nrow(nuclei_meta)), grp_key)

    for (ids in idx_list) {
      first_i <- ids[1L]
      n_nuc <- length(ids)
      n_det <- rowSums(sub_cnt[, ids, drop = FALSE] > 0)
      mean_expr <- rowMeans(norm_mat[, ids, drop = FALSE])
      rows[[length(rows) + 1L]] <- data.frame(
        gsm = nuclei_meta$gsm[first_i],
        annotation_level = ly,
        parent_layer = if (length(parent_cols) > 0L) nuclei_meta[[parent_cols[length(parent_cols)]]][first_i] else NA_character_,
        cell_type = as.character(nuclei_meta[[ly]][first_i]),
        n_nuclei = n_nuc,
        gene = genes_avail,
        n_detected = as.integer(n_det),
        pct_detected = 100 * n_det / n_nuc,
        mean_log_expression = as.numeric(mean_expr),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

p_sn_cnt <- file.path(data_dir, "GSE234774", "snrna_7dpi_counts.rds")
p_sn_met <- file.path(data_dir, "GSE234774", "snrna_7dpi_metadata.csv")
if (file.exists(p_sn_cnt) && file.exists(p_sn_met)) {
  sn_counts <- readRDS(p_sn_cnt)
  sn_meta <- read.csv(p_sn_met)
  write_csv_clean(summarize_snrna_7dpi(sn_counts, sn_meta),
                  file.path(res_dir, "snrna_7dpi_celltype_expression.csv"))
  rm(sn_counts)
  invisible(gc())
}

# 2. Primary Visium spatial models A-C across all 12 sections and 8 H&E-pass sections (Fig. 4d; Fig. S4).
p_spots <- file.path(data_dir, "visium_7dpi_12sections_spots.csv")
if (!file.exists(p_spots)) {
  stop("Missing 7 dpi Visium spot table: ", p_spots,
       ". Export Table S14 from Online Resource 1 or prepare per README.md.")
}

spots <- read.csv(p_spots)
modules <- names(spatial_module_go)
sections <- unique(spots$section_id)
sec_rows <- list()

for (sid in sections) {
  d <- spots[spots$section_id == sid, , drop = FALSE]
  d$depth <- as.numeric(scale(log1p(d$nCount_Spatial)))
  d$nfeat <- as.numeric(scale(log1p(d$nFeature_Spatial)))
  d$myeloid_z <- as.numeric(scale(d$Myeloid_abundance_score))

  for (mod in modules) {
    d$y <- d[[paste0(mod, "_score")]]
    y_sd <- sd(d$y)

    models_abc <- list(
      A_Unadjusted = lm(y ~ Cst7_pos, data = d),
      B_Depth_Features = lm(y ~ Cst7_pos + depth + nfeat, data = d),
      C_Myeloid = lm(y ~ Cst7_pos + depth + nfeat + myeloid_z, data = d)
    )
    for (m_nm in names(models_abc)) {
      fit <- models_abc[[m_nm]]
      st <- extract_spatial_coef(fit, y_sd)
      ci <- confint(fit, parm = "Cst7_pos", level = 0.95) / y_sd
      sec_rows[[length(sec_rows) + 1L]] <- data.frame(
        animal_id = d$animal_id[1], section_id = sid, HE_QC_status = d$HE_QC_status[1],
        n_spots = nrow(d), module = mod, model = m_nm,
        beta = st["beta"], se = st["se"], beta_std = st["beta_std"], se_std = st["se_std"],
        ci95_low_std = unname(ci[1]), ci95_high_std = unname(ci[2]),
        p_value = st["p_value"], vif_cst7 = calc_vif_term(fit, "Cst7_pos"),
        stringsAsFactors = FALSE
      )
    }
  }
}

sec_df <- do.call(rbind, sec_rows)
anim_all <- aggregate(beta_std ~ animal_id + module + model, data = sec_df, FUN = mean)
anim_pass <- aggregate(beta_std ~ animal_id + module + model,
                       data = subset(sec_df, HE_QC_status == "Pass"), FUN = mean)

write_csv_clean(sec_df, file.path(res_dir, "spatial_models_abc_by_section.csv"))
write_csv_clean(anim_all, file.path(res_dir, "spatial_models_abc_by_animal_all12.csv"))
write_csv_clean(anim_pass, file.path(res_dir, "spatial_models_abc_by_animal_hepass8.csv"))
