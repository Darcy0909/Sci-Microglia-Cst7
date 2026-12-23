# Continuous Cst7 activation-adjusted modeling, paired 7,945-gene continuous GSEA,
# and nine-gene comparator specificity benchmarking (Figs. S11-S12).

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

res_dir <- file.path(out_dir, "07_sensitivity_activation_specificity")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

libs_7dpi <- c("GSM5904827", "GSM4955367", "GSM4955368")
in_rds <- file.path(data_dir, "microglia_7dpi_three_libraries.rds")
if (!file.exists(in_rds)) {
  stop("Missing 7 dpi three-library microglial input: ", in_rds,
       ". See README.md for preparing microglia_7dpi_three_libraries.rds.")
}

lib_list <- readRDS(in_rds)

# Common background pool shared across all three 7 dpi libraries (excluding Cst7).
common_pool <- setdiff(Reduce(intersect, lapply(lib_list, function(x) rownames(x$norm))), "Cst7")
sym_map <- map_unique_entrez(unique(c(common_pool, "Cst7")))
go_full <- build_go_sets_all(sym_map$ENTREZID)

# Literature-based activation covariates with gene-set cross-exclusion from the shared background pool:
# (a) 10 homeostatic + 11 non-lysosomal injury-activation markers for continuous Cst7 models;
# (b) unified 10 homeostatic + 9 injury-activation markers excluding all 9 comparators (Spp1, Gpnmb removed).
homeo_use <- intersect(homeostatic_markers, common_pool)
act_use <- intersect(injury_activation_markers, common_pool)
outcome_genes <- unique(unlist(functional_modules))

cov_pool_cst7 <- setdiff(common_pool, outcome_genes)
out_pool_cst7 <- setdiff(common_pool, c(homeo_use, act_use))

homeo_comp <- setdiff(homeo_use, comparator_genes)
act_comp <- setdiff(act_use, comparator_genes)
cov_pool_comp <- setdiff(common_pool, c(outcome_genes, comparator_genes))
out_pool_comp <- setdiff(common_pool, c(comparator_genes, homeo_comp, act_comp))

# Primary shared-subtype Cst7-positive cells per library (n = 1,193; 2,054; 2,666).
cst7_sel <- lapply(libs_7dpi, function(gsm) {
  z <- lib_list[[gsm]]
  select_shared_subtype_positive(as.numeric(z$counts["Cst7", ]),
                                 as.numeric(z$norm["Cst7", ]), z$meta$subtype)
})
names(cst7_sel) <- libs_7dpi

elig_by_lib <- lapply(libs_7dpi, function(gsm) {
  z <- lib_list[[gsm]]
  ii <- cst7_sel[[gsm]]$sup_pos
  det_n <- Matrix::rowSums(z$counts[, ii, drop = FALSE] > 0)
  min_det <- max(10L, ceiling(0.01 * length(ii)))
  intersect(setdiff(names(det_n)[det_n >= min_det], "Cst7"), sym_map$SYMBOL)
})
shared_fig3_universe <- Reduce(intersect, elig_by_lib)
paired_gsea_universe <- setdiff(shared_fig3_universe, c("Cst7", homeo_use, act_use))
base_sym_9g <- c(shared_fig3_universe, "Cst7")

cont_mod_rows <- list()
cont_gsea_rows <- list()
comp_mod_rows <- list()
comp_gsea_rows <- list()

for (gsm in libs_7dpi) {
  z <- lib_list[[gsm]]
  raw_mat <- z$counts
  norm_mat <- z$norm
  meta <- z$meta

  # 1. Continuous Cst7 models (Primary: Cst7-positive; Sensitivity: all 7 dpi microglia; Fig. S11).
  sc_func_z <- scale(score_modules_seurat(raw_mat, norm_mat, functional_modules, out_pool_cst7))
  sc_act_z <- scale(score_modules_seurat(
    raw_mat, norm_mat, list(Homeostatic = homeo_use, InjuryAct = act_use), cov_pool_cst7
  ))

  st_tab_all <- table(meta$subtype)
  idx_all <- which(as.character(meta$subtype) %in% names(st_tab_all)[st_tab_all >= 2L])
  idx_primary <- cst7_sel[[gsm]]$sup_pos
  scopes <- list(Primary_Cst7_Positive = idx_primary, Sensitivity_All_Microglia = idx_all)

  for (pop in names(scopes)) {
    ii <- scopes[[pop]]
    sub_df <- data.frame(
      x_z = as.numeric(scale(as.numeric(norm_mat["Cst7", ii]))),
      depth = log1p(meta$nCount_RNA[ii]),
      subtype = droplevels(factor(meta$subtype[ii])),
      homeo_z = as.numeric(scale(sc_act_z[ii, "Homeostatic"])),
      injury_z = as.numeric(scale(sc_act_z[ii, "InjuryAct"])),
      sc_func_z[ii, , drop = FALSE],
      check.names = FALSE
    )

    m_res <- fit_linear_pair(sub_df, names(functional_modules), "x_z", include_subtype = TRUE)
    m_res$gsm <- gsm
    m_res$scope <- pop
    cont_mod_rows[[length(cont_mod_rows) + 1L]] <- m_res

    if (pop == "Primary_Cst7_Positive") {
      ent <- sym_map$ENTREZID[match(paired_gsea_universe, sym_map$SYMBOL)]
      expr_sub <- as.matrix(norm_mat[paired_gsea_universe, ii, drop = FALSE])
      d1 <- model.matrix(~ x_z + depth + subtype, data = sub_df)
      d2 <- model.matrix(~ x_z + depth + subtype + homeo_z + injury_z, data = sub_df)
      g1 <- run_gsea_contrast(expr_sub, d1, "x_z", ent, go_full); g1$model <- "Model1_Base"; g1$gsm <- gsm
      g2 <- run_gsea_contrast(expr_sub, d2, "x_z", ent, go_full); g2$model <- "Model2_Activation_Adjusted"; g2$gsm <- gsm
      cont_gsea_rows[[length(cont_gsea_rows) + 1L]] <- rbind(g1, g2)
    }
  }

  # 2. Nine-gene comparator panel (Binary Base, Continuous All, Continuous Positive, Binary GSEA; Fig. S12).
  sc_func_u <- scale(score_modules_seurat(raw_mat, norm_mat, functional_modules, out_pool_comp))
  sc_act_u <- scale(score_modules_seurat(
    raw_mat, norm_mat, list(Homeostatic = homeo_comp, InjuryAct = act_comp), cov_pool_comp
  ))

  for (g in comparator_genes) {
    if (!(g %in% rownames(raw_mat))) next
    g_cnt <- as.numeric(raw_mat[g, ])
    g_log <- as.numeric(norm_mat[g, ])
    sel_g <- select_shared_subtype_positive(g_cnt, g_log, meta$subtype)

    # 2a. Binary base module model (primary stratification framework).
    if (sel_g$status %in% c("multi_subtype", "single_subtype_only")) {
      ii <- sel_g$sup_pos
      d_bin <- data.frame(
        high = sel_g$high_flag,
        depth = log1p(meta$nCount_RNA[ii]),
        subtype = droplevels(factor(meta$subtype[ii])),
        sc_func_u[ii, , drop = FALSE],
        check.names = FALSE
      )
      rhs_b <- if (sel_g$n_sup_st >= 2L) "high + depth + subtype" else "high + depth"
      for (m_nm in names(functional_modules)) {
        d_bin$y <- d_bin[[m_nm]]
        fb <- lm(as.formula(paste("y ~", rhs_b)), data = d_bin)
        cf <- coef(summary(fb))["high", ]
        ci <- confint(fb, parm = "high", level = 0.95)
        comp_mod_rows[[length(comp_mod_rows) + 1L]] <- data.frame(
          gene = g, gsm = gsm, analysis_type = "Binary_Base", model_note = sel_g$status,
          module = m_nm, n_cells = nrow(d_bin), n_subtypes = sel_g$n_sup_st,
          beta = unname(cf["Estimate"]), se = unname(cf["Std. Error"]),
          ci95_low = unname(ci[1]), ci95_high = unname(ci[2]),
          t_value = unname(cf["t value"]), p_value = unname(cf["Pr(>|t|)"]),
          vif_predictor = calc_vif_term(fb, "high"), stringsAsFactors = FALSE
        )
      }
    }

    # 2b. Continuous all-microglia models (Base and Unified Activation-Adjusted).
    if (sd(g_log[idx_all]) > 0) {
      d_all <- data.frame(
        x_z = as.numeric(scale(g_log[idx_all])),
        depth = log1p(meta$nCount_RNA[idx_all]),
        subtype = droplevels(factor(meta$subtype[idx_all])),
        homeo_z = as.numeric(scale(sc_act_u[idx_all, "Homeostatic"])),
        injury_z = as.numeric(scale(sc_act_u[idx_all, "InjuryAct"])),
        sc_func_u[idx_all, , drop = FALSE],
        check.names = FALSE
      )
      m_all <- fit_linear_pair(d_all, names(functional_modules), "x_z", include_subtype = TRUE,
                               tag1 = "Continuous_All_Base", tag2 = "Continuous_All_ActAdj")
      m_all$gene <- g; m_all$gsm <- gsm; m_all$analysis_type <- m_all$model
      m_all$model_note <- "All 7 dpi microglia"
      comp_mod_rows[[length(comp_mod_rows) + 1L]] <- m_all[, c(
        "gene", "gsm", "analysis_type", "model_note", "module", "n_cells", "n_subtypes",
        "beta", "se", "ci95_low", "ci95_high", "t_value", "p_value", "vif_predictor"
      )]
    }

    # 2c. Continuous candidate-positive models (eligible subtypes).
    if (sel_g$status %in% c("multi_subtype", "single_subtype_only") && sd(g_log[sel_g$sup_pos]) > 0) {
      ii <- sel_g$sup_pos
      d_pos <- data.frame(
        x_z = as.numeric(scale(g_log[ii])),
        depth = log1p(meta$nCount_RNA[ii]),
        subtype = droplevels(factor(meta$subtype[ii])),
        homeo_z = as.numeric(scale(sc_act_u[ii, "Homeostatic"])),
        injury_z = as.numeric(scale(sc_act_u[ii, "InjuryAct"])),
        sc_func_u[ii, , drop = FALSE],
        check.names = FALSE
      )
      m_pos <- fit_linear_pair(d_pos, names(functional_modules), "x_z",
                               include_subtype = (sel_g$n_sup_st >= 2L),
                               tag1 = "Continuous_Pos_Base", tag2 = "Continuous_Pos_ActAdj")
      m_pos$gene <- g; m_pos$gsm <- gsm; m_pos$analysis_type <- m_pos$model
      m_pos$model_note <- sel_g$status
      comp_mod_rows[[length(comp_mod_rows) + 1L]] <- m_pos[, c(
        "gene", "gsm", "analysis_type", "model_note", "module", "n_cells", "n_subtypes",
        "beta", "se", "ci95_low", "ci95_high", "t_value", "p_value", "vif_predictor"
      )]
    }

    # 2d. Symmetric binary GSEA on base_sym_9g excluding tested gene g (post-intersection 15-500 GO size).
    if (sel_g$status %in% c("multi_subtype", "single_subtype_only")) {
      ii <- sel_g$sup_pos
      sub_bin <- data.frame(
        high = sel_g$high_flag,
        depth = log1p(meta$nCount_RNA[ii]),
        subtype = droplevels(factor(meta$subtype[ii]))
      )
      u_sym <- setdiff(base_sym_9g, g)
      det_g <- Matrix::rowSums(raw_mat[u_sym, ii, drop = FALSE] > 0)
      elig_g <- u_sym[det_g >= max(10L, ceiling(0.01 * length(ii)))]
      ent_g <- sym_map$ENTREZID[match(elig_g, sym_map$SYMBOL)]
      expr_g <- as.matrix(norm_mat[elig_g, ii, drop = FALSE])

      fm_bin <- if (sel_g$n_sup_st >= 2L) ~ high + depth + subtype else ~ high + depth
      fg_g <- run_gsea_contrast(expr_g, model.matrix(fm_bin, sub_bin), "high", ent_g, go_full)
      fg_g$gsm <- gsm
      fg_g$gene <- g
      fg_g$binary_status <- sel_g$status
      comp_gsea_rows[[length(comp_gsea_rows) + 1L]] <- fg_g
    }
  }
}

cont_mod_df <- do.call(rbind, cont_mod_rows)
cont_mod_df$fdr_bh <- NA_real_
for (sc_nm in unique(cont_mod_df$scope)) {
  for (mod_id in unique(cont_mod_df$model)) {
    ix <- which(cont_mod_df$scope == sc_nm & cont_mod_df$model == mod_id)
    cont_mod_df$fdr_bh[ix] <- p.adjust(cont_mod_df$p_value[ix], method = "BH")
  }
}

comp_mod_df <- do.call(rbind, comp_mod_rows)
comp_mod_df$fdr_bh <- NA_real_
for (at in unique(comp_mod_df$analysis_type)) {
  ix <- which(comp_mod_df$analysis_type == at & is.finite(comp_mod_df$p_value))
  if (length(ix) > 0L) comp_mod_df$fdr_bh[ix] <- p.adjust(comp_mod_df$p_value[ix], method = "BH")
}

write_csv_clean(cont_mod_df, file.path(res_dir, "continuous_cst7_module_models.csv"))
write_csv_clean(do.call(rbind, cont_gsea_rows), file.path(res_dir, "continuous_cst7_gsea_all.csv"))
write_csv_clean(comp_mod_df, file.path(res_dir, "comparator_9genes_module_models.csv"))
write_csv_clean(do.call(rbind, comp_gsea_rows), file.path(res_dir, "comparator_9genes_binary_gsea_all.csv"))
