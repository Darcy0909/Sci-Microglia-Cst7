# Single-cell sensitivity analyses (Figs. S6-S10):
# (1) multi-resolution Louvain clustering (0.1, 0.2, 0.5, 1.0; 4-21 clusters) Kitagawa decomposition;
# (2) excluding the 2,081 reassigned cells from pseudobulk screening, 7 dpi decomposition, and Fig. 3 modules;
# (3) GSE189070 mitochondrial RNA cutoff sensitivity (<25%, <10%, <5%);
# (4) de novo post-doublet Harmony re-embedding concordance (ARI/NMI) and microglial decomposition.

source("config/config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(edgeR)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "06_sensitivity_scrna")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

p_seu <- file.path(out_dir, "01_scrna_integration", "seurat_final_143947.rds")
if (!file.exists(p_seu)) p_seu <- file.path(data_dir, "seurat_final_143947.rds")
if (!file.exists(p_seu)) {
  stop("Missing reviewed Seurat object: ", p_seu,
       ". Run analysis_r/01_scrna_qc_integration_annotation.R or prepare per README.md.")
}

final_obj <- readRDS(p_seu)
mg <- subset(final_obj, subset = celltype_broad_final == "Microglia")

counts_cst7 <- as.numeric(LayerData(mg, assay = "RNA", layer = "counts")["Cst7", ])
log_cst7 <- as.numeric(LayerData(mg, assay = "RNA", layer = "data")["Cst7", ])

cell_df <- data.frame(
  cell_id = colnames(mg),
  dataset = as.character(mg$dataset),
  gsm = as.character(mg$sample),
  day = ifelse(mg$injury_time == "Uninjured", 0, as.numeric(gsub("[^0-9.]", "", mg$dpi))),
  percent_mt = as.numeric(mg$percent.mt),
  primary_state = as.character(mg$celltype_final),
  reassigned_from_astro = as.logical(mg$reassigned_from_astrocyte),
  cst7_pos = as.integer(counts_cst7 > 0),
  cst7_log = log_cst7,
  stringsAsFactors = FALSE
)

# 1. Multi-resolution Louvain clustering decomposition on the fixed 62,893-microglia Harmony graph (Fig. S6).
mg <- FindNeighbors(mg, reduction = "harmony", dims = 1:30, verbose = FALSE)
resolutions <- c(0.1, 0.2, 0.5, 1.0)
for (r in resolutions) {
  set.seed(seed_default)
  mg <- FindClusters(mg, resolution = r, verbose = FALSE)
  cell_df[[paste0("res_", r)]] <- as.character(Idents(mg))
}

multires_7dpi <- do.call(rbind, lapply(resolutions, function(r) {
  col_r <- paste0("res_", r)
  out_r <- do.call(rbind, lapply(split(cell_df, cell_df$dataset), function(dc) {
    sub7 <- dc[dc$day %in% c(0, 7), , drop = FALSE]
    rbind(
      kitagawa_decompose(sub7, col_r, "pct_positive"),
      kitagawa_decompose(sub7, col_r, "mean_logRNA")
    )
  }))
  out_r$resolution <- r
  out_r$n_clusters_global <- length(unique(cell_df[[col_r]]))
  out_r
}))
write_csv_clean(multires_7dpi, file.path(res_dir, "multires_7dpi_decomposition.csv"))

# 2. Exclusion of the 2,081 reassigned cells (Fig. S8).
excl_df <- cell_df[!cell_df$reassigned_from_astro & cell_df$day %in% c(0, 7), , drop = FALSE]
excl_dec <- do.call(rbind, lapply(split(excl_df, excl_df$dataset), function(dc) {
  rbind(
    kitagawa_decompose(dc, "primary_state", "pct_positive"),
    kitagawa_decompose(dc, "primary_state", "mean_logRNA")
  )
}))
write_csv_clean(excl_dec, file.path(res_dir, "exclude2081_7dpi_decomposition.csv"))

p_pb <- file.path(data_dir, "microglia_pseudobulk_ensembl_counts.rds")
if (file.exists(p_pb)) {
  pb_in <- readRDS(p_pb)
  if (!is.null(pb_in$counts_162_excl2081) && !is.null(pb_in$counts_189_excl2081)) {
    pb_excl <- run_pseudobulk_screen(pb_in$counts_162_excl2081, pb_in$counts_189_excl2081, pb_in$prep_162)
    write_csv_clean(pb_excl, file.path(res_dir, "pseudobulk_screen_exclude2081.csv"))
  }
}

p_f3 <- file.path(data_dir, "microglia_7dpi_three_libraries.rds")
if (file.exists(p_f3)) {
  lib_list <- readRDS(p_f3)
  common_pool <- setdiff(Reduce(intersect, lapply(lib_list, function(x) rownames(x$norm))), "Cst7")
  ex_rows <- list()
  for (gsm in c("GSM4955367", "GSM4955368")) {
    z <- lib_list[[gsm]]
    if (!("reassigned_from_astrocyte" %in% names(z$meta))) next
    keep <- !as.logical(z$meta$reassigned_from_astrocyte)
    raw_k <- z$counts[, keep, drop = FALSE]
    norm_k <- z$norm[, keep, drop = FALSE]
    meta_k <- z$meta[keep, , drop = FALSE]

    sc_z <- scale(score_modules_seurat(raw_k, norm_k, functional_modules, common_pool))
    sel <- select_shared_subtype_positive(as.numeric(raw_k["Cst7", ]),
                                          as.numeric(norm_k["Cst7", ]), meta_k$subtype)
    ii <- sel$sup_pos
    df_k <- data.frame(
      high = sel$high_flag,
      depth = log1p(meta_k$nCount_RNA[ii]),
      subtype = droplevels(factor(meta_k$subtype[ii])),
      sc_z[ii, , drop = FALSE],
      check.names = FALSE
    )
    for (m_nm in names(functional_modules)) {
      fit <- lm(as.formula(paste0("`", m_nm, "` ~ high + depth + subtype")), data = df_k)
      cf <- coef(summary(fit))["high", ]
      ci <- confint(fit, parm = "high", level = 0.95)
      ex_rows[[length(ex_rows) + 1L]] <- data.frame(
        gsm = gsm, n_reassigned_removed = sum(!keep),
        n_high_excl = sum(df_k$high == 1L), n_other_excl = sum(df_k$high == 0L),
        module = m_nm, beta = unname(cf["Estimate"]), se = unname(cf["Std. Error"]),
        ci95_low = unname(ci[1]), ci95_high = unname(ci[2]), p_value = unname(cf["Pr(>|t|)"]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(ex_rows) > 0L) {
    write_csv_clean(do.call(rbind, ex_rows), file.path(res_dir, "exclude2081_fig3_module_sensitivity.csv"))
  }
}

# 3. GSE189070 mitochondrial RNA cutoff sensitivity (<25%, <10%, <5%; Fig. S9).
df_189 <- cell_df[cell_df$dataset == "GSE189070" & cell_df$day %in% c(0, 7), , drop = FALSE]
mt_cutoffs <- c(25, 10, 5)
mt_rows <- do.call(rbind, lapply(mt_cutoffs, function(thr) {
  sub_mt <- df_189[df_189$percent_mt < thr, , drop = FALSE]
  dec_mt <- rbind(
    kitagawa_decompose(sub_mt, "primary_state", "pct_positive"),
    kitagawa_decompose(sub_mt, "primary_state", "mean_logRNA")
  )
  dec_mt$mt_cutoff_pct <- thr
  dec_mt$n_7dpi_retained <- sum(sub_mt$day == 7)
  dec_mt
}))
write_csv_clean(mt_rows, file.path(res_dir, "gse189070_mt_cutoff_decomposition.csv"))

# 4. De novo post-doublet Harmony re-embedding concordance and microglial decomposition (Fig. S10).
p_post <- file.path(out_dir, "01_scrna_integration", "seurat_post_doublet_145889.rds")
if (!file.exists(p_post)) p_post <- file.path(data_dir, "seurat_post_doublet_145889.rds")
if (file.exists(p_post)) {
  post_df <- readRDS(p_post)
  orig_global_cl <- setNames(as.character(post_df$seurat_clusters), colnames(post_df))

  set.seed(seed_default)
  post_df <- FindVariableFeatures(post_df, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  hvgs <- VariableFeatures(post_df)
  post_df <- ScaleData(post_df, features = hvgs, verbose = FALSE)
  post_df <- RunPCA(post_df, features = hvgs, npcs = 50, verbose = FALSE)
  set.seed(seed_default)
  post_df <- RunHarmony(post_df, group.by.vars = "sample", plot_convergence = FALSE)

  new_harm <- Embeddings(post_df, "harmony")[, 1:30, drop = FALSE]
  post_df <- FindNeighbors(post_df, reduction = "harmony", dims = 1:30, verbose = FALSE)
  set.seed(seed_default)
  post_df <- FindClusters(post_df, resolution = 0.2, verbose = FALSE)
  new_global_cl <- setNames(as.character(post_df$seurat_clusters), colnames(post_df))
  rm(post_df)
  invisible(gc())

  rev_ids <- colnames(final_obj)
  ari_g <- adjusted_rand_index(orig_global_cl[rev_ids], new_global_cl[rev_ids])
  nmi_g <- normalized_mutual_info(orig_global_cl[rev_ids], new_global_cl[rev_ids])

  mg_ids <- rev_ids[as.character(final_obj$celltype_broad_final) == "Microglia"]
  mg_carrier <- CreateSeuratObject(
    counts = LayerData(final_obj, assay = "RNA", layer = "counts")[1, mg_ids, drop = FALSE],
    min.cells = 0, min.features = 0
  )
  mg_carrier[["harmony"]] <- CreateDimReducObject(embeddings = new_harm[mg_ids, , drop = FALSE],
                                                  key = "harmony_", assay = "RNA")
  set.seed(seed_default)
  mg_carrier <- FindNeighbors(mg_carrier, reduction = "harmony", dims = 1:30, verbose = FALSE)
  set.seed(seed_default)
  mg_carrier <- FindClusters(mg_carrier, resolution = 0.1, verbose = FALSE)

  orig_mg_state <- as.character(final_obj$celltype_final[match(mg_ids, rev_ids)])
  new_mg_cl <- as.character(mg_carrier$seurat_clusters)
  ari_m <- adjusted_rand_index(orig_mg_state, new_mg_cl)
  nmi_m <- normalized_mutual_info(orig_mg_state, new_mg_cl)

  concordance <- data.frame(
    comparison = c("Global clusters on reviewed cells (resolution 0.2; 19 original vs. 18 post-doublet)",
                   "Fixed 62,893 microglia in new Harmony space (resolution 0.1; 4 states vs. 6 clusters)"),
    n_cells_evaluated = c(length(rev_ids), length(mg_ids)),
    ARI = c(ari_g, ari_m),
    NMI = c(nmi_g, nmi_m),
    stringsAsFactors = FALSE
  )
  write_csv_clean(concordance, file.path(res_dir, "reembedding_concordance.csv"))

  cell_df$reembedded_cluster <- new_mg_cl[match(cell_df$cell_id, mg_ids)]
  reem_dec <- do.call(rbind, lapply(split(cell_df, cell_df$dataset), function(dc) {
    sub7 <- dc[dc$day %in% c(0, 7), , drop = FALSE]
    rbind(
      kitagawa_decompose(sub7, "reembedded_cluster", "pct_positive"),
      kitagawa_decompose(sub7, "reembedded_cluster", "mean_logRNA")
    )
  }))
  reem_dec$n_clusters_global <- length(unique(cell_df$reembedded_cluster))
  write_csv_clean(reem_dec, file.path(res_dir, "reembedded_7dpi_decomposition.csv"))
}
