# Two-cohort 7 dpi whole-tissue bulk RNA-seq analysis (GSE249615 and GSE196928):
# DESeq2 differential expression, Wald-ranked fgseaMultilevel (GO BP/CC, 15-1,500 genes),
# and limma::camera using unified highest-baseMean Entrez deduplication (Fig. 5; Fig. S5).

source("config/config.R")

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(BiocParallel)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(GO.db)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "05_bulk_rnaseq")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

build_bulk_go_sets <- function(entrez_ids) {
  go_map <- suppressMessages(
    AnnotationDbi::select(org.Mm.eg.db, keys = unique(na.omit(as.character(entrez_ids))),
                          keytype = "ENTREZID", columns = c("GOALL", "ONTOLOGYALL"))
  )
  go_map <- unique(go_map[!is.na(go_map$GOALL) & go_map$ONTOLOGYALL %in% c("BP", "CC"),
                          c("ENTREZID", "GOALL")])
  split(go_map$ENTREZID, go_map$GOALL)
}

run_bulk_cohort <- function(counts_mat, col_meta, entrez_map, cohort_name, go_full) {
  col_meta$condition <- factor(col_meta$condition, levels = c("Sham", "SCI"))
  keep <- rowSums(counts_mat >= 10L) >= min(table(col_meta$condition))
  counts_f <- counts_mat[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = col_meta, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("condition", "SCI", "Sham")))
  res$gene <- rownames(res)
  res$entrez <- as.character(unname(entrez_map[res$gene]))
  res$cohort <- cohort_name
  res$ci95_low <- res$log2FoldChange - qnorm(0.975) * res$lfcSE
  res$ci95_high <- res$log2FoldChange + qnorm(0.975) * res$lfcSE

  # Retain the single entry with the highest mean normalized count (baseMean) for duplicated
  # Entrez IDs and share the identical deduplicated gene index across GSEA and CAMERA.
  has_ent <- !is.na(res$entrez) & nzchar(res$entrez)
  ord_bm <- order(-ifelse(is.finite(res$baseMean), res$baseMean, -Inf), res$gene)
  res_ord <- res[ord_bm, , drop = FALSE]
  res_dedup <- res_ord[has_ent[ord_bm] & !duplicated(res_ord$entrez), , drop = FALSE]
  dedup_genes <- res_dedup$gene

  rnk_df <- res_dedup[is.finite(res_dedup$stat), , drop = FALSE]
  rnk <- sort(setNames(rnk_df$stat, rnk_df$entrez), decreasing = TRUE)
  sets_use <- lapply(go_full, function(v) intersect(v, names(rnk)))
  sets_use <- sets_use[lengths(sets_use) >= 15L & lengths(sets_use) <= 1500L]

  set.seed(seed_default)
  fg <- as.data.frame(fgsea::fgseaMultilevel(
    pathways = sets_use, stats = rnk, minSize = 15L, maxSize = 1500L,
    gseaParam = 1, eps = 1e-10, nPermSimple = 1000L,
    BPPARAM = BiocParallel::SerialParam()
  ))
  fg$leadingEdge <- vapply(fg$leadingEdge, paste, character(1), collapse = ";")
  fg$cohort <- cohort_name

  y_dge <- calcNormFactors(DGEList(counts = counts_f), method = "TMM")
  design <- model.matrix(~ condition, data = col_meta)
  v <- voom(y_dge, design, plot = FALSE)
  v_ent <- v[dedup_genes, ]
  rownames(v_ent$E) <- res_dedup$entrez

  idx_cam <- ids2indices(sets_use, identifiers = rownames(v_ent$E))
  cam <- camera(v_ent, index = idx_cam, design = design, contrast = "conditionSCI", inter.gene.cor = 0.01)
  cam$pathway <- rownames(cam)
  cam$cohort <- cohort_name

  list(deseq2 = res, gsea = fg, camera = cam)
}

p_b1 <- file.path(data_dir, "GSE249615", "counts_7dpi.rds")
p_b2 <- file.path(data_dir, "GSE196928", "counts_7dpi.rds")
if (!file.exists(p_b1) || !file.exists(p_b2)) {
  stop("Missing bulk RNA-seq input .rds files. See README.md for preparing: ",
       p_b1, " and ", p_b2)
}

b1 <- readRDS(p_b1)
b2 <- readRDS(p_b2)
go_full <- build_bulk_go_sets(c(b1$entrez_map, b2$entrez_map))

r1 <- run_bulk_cohort(b1$counts, b1$meta, b1$entrez_map, "GSE249615", go_full)
r2 <- run_bulk_cohort(b2$counts, b2$meta, b2$entrez_map, "GSE196928", go_full)

write_csv_clean(rbind(r1$deseq2, r2$deseq2), file.path(res_dir, "bulk_deseq2_full.csv"))
write_csv_clean(rbind(r1$gsea, r2$gsea), file.path(res_dir, "bulk_gsea_full.csv"))
write_csv_clean(rbind(r1$camera, r2$camera), file.path(res_dir, "bulk_camera_full.csv"))
