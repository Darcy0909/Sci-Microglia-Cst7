# Primary within-library 7 dpi microglial Cst7 stratification (>=75th percentile
# Cst7-high vs. Other Cst7+), limma + fgseaMultilevel pathway enrichment, and
# functional module score regressions across three 7 dpi libraries (Fig. 3; Fig. S3).

source("config/config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(limma)
  library(fgsea)
  library(BiocParallel)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(GO.db)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "03_within_microglia_cst7")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

libs_7dpi <- c("GSM5904827", "GSM4955367", "GSM4955368")
in_rds <- file.path(data_dir, "microglia_7dpi_three_libraries.rds")
if (!file.exists(in_rds)) {
  stop("Missing 7 dpi three-library microglial input: ", in_rds,
       ". See README.md for preparing microglia_7dpi_three_libraries.rds.")
}

lib_list <- readRDS(in_rds)

# Common background gene pool shared across the three 7 dpi libraries (excluding Cst7).
common_pool <- setdiff(Reduce(intersect, lapply(lib_list, function(x) rownames(x$norm))), "Cst7")
sym_map <- map_unique_entrez(unique(c(common_pool, "Cst7")))
go_full <- build_go_sets_all(sym_map$ENTREZID)

# Primary shared-subtype Cst7-positive sets (>=10 high and >=10 other positive cells per subtype).
cst7_sel <- lapply(libs_7dpi, function(gsm) {
  z <- lib_list[[gsm]]
  select_shared_subtype_positive(as.numeric(z$counts["Cst7", ]),
                                 as.numeric(z$norm["Cst7", ]), z$meta$subtype)
})
names(cst7_sel) <- libs_7dpi

# Shared 7,965-gene eligible universe detected in >=max(10 cells, 1%) in all three libraries.
elig_by_lib <- lapply(libs_7dpi, function(gsm) {
  z <- lib_list[[gsm]]
  ii <- cst7_sel[[gsm]]$sup_pos
  det_n <- Matrix::rowSums(z$counts[, ii, drop = FALSE] > 0)
  min_det <- max(10L, ceiling(0.01 * length(ii)))
  intersect(setdiff(names(det_n)[det_n >= min_det], "Cst7"), sym_map$SYMBOL)
})
shared_fig3_universe <- Reduce(intersect, elig_by_lib)
entrez_fig3 <- sym_map$ENTREZID[match(shared_fig3_universe, sym_map$SYMBOL)]

gsea_rows <- list()
mod_rows <- list()

for (gsm in libs_7dpi) {
  z <- lib_list[[gsm]]
  ii <- cst7_sel[[gsm]]$sup_pos
  high_flag <- cst7_sel[[gsm]]$high_flag

  # 1. Within-library limma (adjusted for log(1 + total UMIs) and microglial subtype) + fgseaMultilevel.
  df_gsea <- data.frame(
    high = high_flag,
    depth = log1p(z$meta$nCount_RNA[ii]),
    subtype = droplevels(factor(z$meta$subtype[ii]))
  )
  expr_sub <- as.matrix(z$norm[shared_fig3_universe, ii, drop = FALSE])
  fg <- run_gsea_contrast(expr_sub, model.matrix(~ high + depth + subtype, df_gsea),
                          "high", entrez_fig3, go_full, min_size = 15L, max_size = 500L)
  fg$gsm <- gsm
  gsea_rows[[length(gsea_rows) + 1L]] <- fg

  # 2. Functional module scores standardized across all microglia in each library.
  sc_z <- scale(score_modules_seurat(z$counts, z$norm, functional_modules, common_pool))
  df_mod <- cbind(df_gsea, as.data.frame(sc_z[ii, , drop = FALSE], check.names = FALSE))

  specs <- list(
    Unadjusted = "high",
    UMI_depth = "high + depth",
    Depth_subtype = "high + depth + subtype"
  )
  for (sp_nm in names(specs)) {
    for (m_nm in names(functional_modules)) {
      df_mod$y <- df_mod[[m_nm]]
      fit <- lm(as.formula(paste("y ~", specs[[sp_nm]])), data = df_mod)
      cf <- coef(summary(fit))["high", ]
      ci <- confint(fit, parm = "high", level = 0.95)
      mod_rows[[length(mod_rows) + 1L]] <- data.frame(
        gsm = gsm, model = sp_nm, module = m_nm,
        n_cells = nrow(df_mod), n_subtypes = nlevels(df_mod$subtype),
        beta_sd = unname(cf["Estimate"]), se_sd = unname(cf["Std. Error"]),
        ci95_low = unname(ci[1]), ci95_high = unname(ci[2]),
        t_value = unname(cf["t value"]), p_value = unname(cf["Pr(>|t|)"]),
        stringsAsFactors = FALSE
      )
    }
  }
}

mod_df <- do.call(rbind, mod_rows)
mod_df$fdr_bh <- NA_real_
for (sp_nm in unique(mod_df$model)) {
  ix <- which(mod_df$model == sp_nm)
  mod_df$fdr_bh[ix] <- p.adjust(mod_df$p_value[ix], method = "BH")
}

write_csv_clean(do.call(rbind, gsea_rows), file.path(res_dir, "primary_binary_gsea_all.csv"))
write_csv_clean(mod_df, file.path(res_dir, "primary_binary_module_models.csv"))
