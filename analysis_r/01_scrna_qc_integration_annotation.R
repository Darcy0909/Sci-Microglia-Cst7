# Primary single-cell RNA-seq preprocessing, Harmony integration, DoubletFinder
# filtering, and application of reviewed cell-type annotations (Fig. 1a; Fig. S1).

source("config/config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(DoubletFinder)
  library(Matrix)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "01_scrna_integration")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load per-library raw counts and apply dataset-specific QC thresholds.
# GSE162610: min.cells = 5, min.features = 300; >200 and <6000 genes, >200 and <30000 UMIs, <5% mt.
# GSE189070: cohort min.cells = 3; >200 and <5000 genes, >200 and <40000 UMIs, <25% mt.
load_and_qc_cohort <- function(sample_sheet, cohort_name) {
  objs <- lapply(seq_len(nrow(sample_sheet)), function(i) {
    s <- sample_sheet[i, ]
    counts <- Read10X(file.path(data_dir, cohort_name, s$gsm))
    min_c <- if (cohort_name == "GSE162610") 5L else 0L
    min_f <- if (cohort_name == "GSE162610") 300L else 0L
    obj <- CreateSeuratObject(counts = counts, project = s$gsm,
                              min.cells = min_c, min.features = min_f)
    obj$sample <- s$gsm
    obj$dataset <- cohort_name
    obj$injury_time <- s$injury_time
    obj$dpi <- s$dpi
    obj$group <- ifelse(s$injury_time == "Uninjured", "Control", "SCI")
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
    obj
  })
  names(objs) <- sample_sheet$gsm

  if (cohort_name == "GSE162610") {
    objs <- lapply(objs, function(x) {
      subset(x, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
               nCount_RNA > 200 & nCount_RNA < 30000 & percent.mt < 5)
    })
    merged <- merge(objs[[1]], y = objs[-1], add.cell.ids = paste0("GSE162610_", names(objs)))
  } else {
    merged <- merge(objs[[1]], y = objs[-1], add.cell.ids = paste0("GSE189070_", names(objs)))
    merged <- JoinLayers(merged)
    keep_genes <- Matrix::rowSums(LayerData(merged, layer = "counts") > 0) >= 3L
    merged <- merged[keep_genes, ]
    merged <- subset(merged, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
                       nCount_RNA > 200 & nCount_RNA < 40000 & percent.mt < 25)
  }
  merged
}

p_meta <- file.path(data_dir, "sample_metadata_18gsm.csv")
if (!file.exists(p_meta)) {
  stop("Missing 18-library sample metadata table: ", p_meta,
       ". Export the 18 scRNA-seq rows from Table S2 in Online Resource 1.")
}

sample_meta <- read.csv(p_meta)
obj162 <- load_and_qc_cohort(subset(sample_meta, dataset == "GSE162610"), "GSE162610")
obj189 <- load_and_qc_cohort(subset(sample_meta, dataset == "GSE189070"), "GSE189070")

# Merge cohorts on native gene symbols without cross-version symbol remapping.
combined <- merge(obj162, y = obj189)
combined <- JoinLayers(combined)
rm(obj162, obj189)
invisible(gc())

# 2. Normalization, PCA (50 PCs), Harmony integration, and initial clustering (dims 1:30, res = 0.2).
combined <- NormalizeData(combined, normalization.method = "LogNormalize", scale.factor = 10000)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)
combined <- ScaleData(combined, features = VariableFeatures(combined))
combined <- RunPCA(combined, features = VariableFeatures(combined), npcs = 50, verbose = FALSE)
combined <- RunHarmony(combined, group.by.vars = "sample", plot_convergence = FALSE)
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:30, verbose = FALSE)
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:30, verbose = FALSE)
combined <- FindClusters(combined, resolution = 0.2, verbose = FALSE)

# 3. Per-library DoubletFinder filtering (pN = 0.25, 7.5% expected rate before homotypic adjustment).
run_doubletfinder_by_gsm <- function(seu) {
  gsms <- unique(seu$sample)
  df_calls <- lapply(gsms, function(g) {
    set.seed(seed_default)
    sub_obj <- subset(seu, subset = sample == g)
    sub_obj <- NormalizeData(sub_obj, verbose = FALSE)
    sub_obj <- FindVariableFeatures(sub_obj, nfeatures = 2000, verbose = FALSE)
    sub_obj <- ScaleData(sub_obj, verbose = FALSE)
    sub_obj <- RunPCA(sub_obj, npcs = 30, verbose = FALSE)
    sub_obj <- FindNeighbors(sub_obj, dims = 1:30, verbose = FALSE)
    sub_obj <- FindClusters(sub_obj, resolution = 0.2, verbose = FALSE)

    sweep_res <- paramSweep(sub_obj, PCs = 1:30, sct = FALSE)
    sweep_sum <- summarizeSweep(sweep_res, GT = FALSE)
    bcmvn <- find.pK(sweep_sum)
    pk_opt <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

    exp_rate <- 0.075
    homotypic <- modelHomotypic(sub_obj$seurat_clusters)
    n_exp <- round(exp_rate * ncol(sub_obj) * (1 - homotypic))
    sub_obj <- doubletFinder(sub_obj, PCs = 1:30, pN = 0.25, pK = pk_opt,
                             nExp = n_exp, reuse.pANN = NULL, sct = FALSE)

    pann_col <- grep("^pANN_", colnames(sub_obj@meta.data), value = TRUE)[1]
    cls_col <- grep("^DF.classifications_", colnames(sub_obj@meta.data), value = TRUE)[1]
    data.frame(
      cell_id = colnames(sub_obj),
      gsm = g,
      pANN = sub_obj@meta.data[[pann_col]],
      pANN_within_gsm_rank = rank(sub_obj@meta.data[[pann_col]]) / ncol(sub_obj),
      df_class = sub_obj@meta.data[[cls_col]],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, df_calls)
}

df_table <- run_doubletfinder_by_gsm(combined)
write_csv_clean(df_table, file.path(res_dir, "doubletfinder_calls_by_cell.csv"))

idx_df <- match(colnames(combined), df_table$cell_id)
combined$df_class <- df_table$df_class[idx_df]
combined$pANN_rank <- df_table$pANN_within_gsm_rank[idx_df]

singlets <- subset(combined, subset = df_class == "Singlet")
saveRDS(singlets, file.path(res_dir, "seurat_post_doublet_145889.rds"))

# 4. Apply reviewed cell-type annotations and microglial state labels from Table S15
#    (143,947 reviewed singlets after excluding 1,842 cluster 15 and 100 unresolved cells).
p_ann <- file.path(data_dir, "cell_annotation_metadata_table_s15.csv")
if (file.exists(p_ann)) {
  ann <- read.csv(p_ann)
  ann <- ann[ann$atlas_status == "Primary_Integrated_Atlas", , drop = FALSE]
  final_obj <- subset(singlets, cells = intersect(ann$cell_id, colnames(singlets)))
  ix_a <- match(colnames(final_obj), ann$cell_id)
  final_obj$celltype_broad_final <- ann$celltype_broad_final[ix_a]
  final_obj$celltype_final <- ann$celltype_final[ix_a]
  final_obj$reassigned_from_astrocyte <- as.logical(ann$reassigned_from_astrocyte[ix_a])
  saveRDS(final_obj, file.path(res_dir, "seurat_final_143947.rds"))
}
