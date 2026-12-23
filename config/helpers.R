# Reusable statistical, decomposition, scoring, GSEA, and spatial helper functions
# shared across analysis_r/ and sensitivity_r/.

# 1. Clustering concordance indices (ARI and NMI).
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  sum_comb <- function(x) sum(x * (x - 1) / 2)
  t_ij <- sum_comb(tab)
  t_i <- sum_comb(rowSums(tab))
  t_j <- sum_comb(colSums(tab))
  expected <- t_i * t_j / (n * (n - 1) / 2)
  max_idx <- 0.5 * (t_i + t_j)
  (t_ij - expected) / (max_idx - expected)
}

normalized_mutual_info <- function(a, b) {
  tab <- table(a, b)
  p_ij <- tab / sum(tab)
  p_i <- rowSums(p_ij)
  p_j <- colSums(p_ij)
  nz <- p_ij > 0
  mi <- sum(p_ij[nz] * log(p_ij[nz] / (outer(p_i, p_j)[nz])))
  h_i <- -sum(p_i[p_i > 0] * log(p_i[p_i > 0]))
  h_j <- -sum(p_j[p_j > 0] * log(p_j[p_j > 0]))
  2 * mi / (h_i + h_j)
}

# 2. Cross-cohort 7 dpi microglial pseudobulk screen (edgeR QL + descriptive GSE189070).
run_pseudobulk_screen <- function(counts_162, counts_189, prep_162) {
  prep_dge <- function(mat, n_min) {
    y <- edgeR::DGEList(counts = mat)
    raw_cpm <- edgeR::cpm(y, normalized.lib.sizes = FALSE)
    keep <- rowSums(mat >= 10 & raw_cpm >= 1) >= n_min
    edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  }

  ids_162 <- c("GSM4955359", "GSM4955360", "GSM4955367", "GSM4955368")
  y162 <- prep_dge(counts_162[, ids_162, drop = FALSE], n_min = 2L)
  y189 <- prep_dge(counts_189[, c("GSM5694211", "GSM5694215"), drop = FALSE], n_min = 1L)

  group <- factor(c("Uninjured", "Uninjured", "SCI", "SCI"), levels = c("Uninjured", "SCI"))
  prep <- factor(prep_162)
  design <- model.matrix(~ prep + group)

  y162 <- edgeR::estimateDisp(y162, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y162, design, robust = TRUE)
  de162 <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = "groupSCI"), n = Inf, sort.by = "none")$table

  log162 <- edgeR::cpm(y162, log = TRUE, prior.count = 1)
  log189 <- edgeR::cpm(y189, log = TRUE, prior.count = 1)

  shared <- intersect(rownames(de162), rownames(log189))
  all_162 <- rownames(de162)
  out <- data.frame(
    ensembl = all_162,
    tested_in_both_cohorts = all_162 %in% shared,
    log2FC_162610 = de162[all_162, "logFC"],
    FDR_162610 = de162[all_162, "FDR"],
    delta_std_162610 = log162[all_162, "GSM4955367"] - log162[all_162, "GSM4955359"],
    delta_enr_162610 = log162[all_162, "GSM4955368"] - log162[all_162, "GSM4955360"],
    delta_189070 = ifelse(all_162 %in% shared,
                          log189[all_162, "GSM5694215"] - log189[all_162, "GSM5694211"],
                          NA_real_),
    stringsAsFactors = FALSE
  )
  out$min_effect <- ifelse(out$tested_in_both_cohorts,
                           pmin(out$log2FC_162610, out$delta_189070),
                           NA_real_)
  out$concordant_candidate <- out$tested_in_both_cohorts &
    out$FDR_162610 < 0.05 &
    out$log2FC_162610 >= 0.5 &
    out$delta_189070 >= 0.5
  out[order(-out$concordant_candidate, -ifelse(is.na(out$min_effect), -Inf, out$min_effect),
            out$FDR_162610, out$ensembl), ]
}

# 3. Symmetric Kitagawa decomposition with explicit emergent/vanished state turnover.
kitagawa_decompose <- function(df_cohort, state_col, metric = c("pct_positive", "mean_logRNA")) {
  metric <- match.arg(metric)
  gsms <- unique(df_cohort$gsm)
  base_gsms <- unique(df_cohort$gsm[df_cohort$day == 0])
  target_gsms <- unique(df_cohort$gsm[df_cohort$day > 0])
  states <- sort(unique(as.character(df_cohort[[state_col]])))

  q <- matrix(0, nrow = length(states), ncol = length(gsms), dimnames = list(states, gsms))
  m <- matrix(0, nrow = length(states), ncol = length(gsms), dimnames = list(states, gsms))

  for (g in gsms) {
    dg <- df_cohort[df_cohort$gsm == g, , drop = FALSE]
    n_g <- nrow(dg)
    for (st in states) {
      ii <- which(as.character(dg[[state_col]]) == st)
      if (length(ii) > 0L) {
        q[st, g] <- length(ii) / n_g
        m[st, g] <- if (metric == "pct_positive") 100 * mean(dg$cst7_pos[ii]) else mean(dg$cst7_log[ii])
      }
    }
  }

  # Equal-library uninjured reference within each cohort.
  q0 <- rowMeans(q[, base_gsms, drop = FALSE])
  r0 <- rowMeans((q * m)[, base_gsms, drop = FALSE])
  m0 <- ifelse(q0 > 0, r0 / q0, NA_real_)
  M0 <- sum(r0)

  do.call(rbind, lapply(target_gsms, function(g) {
    qi <- q[, g]
    mi <- m[, g]
    Mi <- sum(qi * mi)
    diff_obs <- Mi - M0

    shared <- (q0 > 0) & (qi > 0)
    emergent <- (q0 == 0) & (qi > 0)
    vanished <- (q0 > 0) & (qi == 0)

    within_shared <- sum(((qi[shared] + q0[shared]) / 2) * (mi[shared] - m0[shared]))
    comp_shared <- sum(((mi[shared] + m0[shared]) / 2) * (qi[shared] - q0[shared]))
    turn_emergent <- sum(qi[emergent] * mi[emergent])
    turn_vanished <- -sum(r0[vanished])
    comp_conservative <- comp_shared + turn_emergent + turn_vanished

    data.frame(
      dataset = df_cohort$dataset[1],
      gsm = g,
      day = df_cohort$day[match(g, df_cohort$gsm)],
      metric = metric,
      n_states_shared = sum(shared),
      n_states_emergent = sum(emergent),
      n_states_vanished = sum(vanished),
      pct_cells_shared = 100 * sum(qi[shared]),
      baseline = M0,
      observed = Mi,
      difference = diff_obs,
      within_state = within_shared,
      composition_shared = comp_shared,
      turnover_net = turn_emergent + turn_vanished,
      composition_conservative = comp_conservative,
      within_pct = 100 * within_shared / diff_obs,
      stringsAsFactors = FALSE
    )
  }))
}

# 4. Within-microglia scoring, VIF, Entrez/GO mapping, and GSEA helpers.
calc_vif_term <- function(fit_lm, term_name) {
  mm <- model.matrix(fit_lm)
  if (!term_name %in% colnames(mm)) return(NA_real_)
  y_t <- mm[, term_name]
  x_other <- mm[, setdiff(colnames(mm), term_name), drop = FALSE]
  fit_aux <- lm.fit(x_other, y_t)
  r2 <- 1 - sum(fit_aux$residuals^2) / sum((y_t - mean(y_t))^2)
  if (!is.finite(r2) || r2 >= 1) return(Inf)
  1 / (1 - r2)
}

score_modules_seurat <- function(raw_mat, norm_mat, feature_list, pool_genes,
                                 nbin = 24L, ctrl = 100L, seed = 42L) {
  obj <- Seurat::CreateSeuratObject(counts = raw_mat[pool_genes, , drop = FALSE],
                                    min.cells = 0, min.features = 0)
  Seurat::LayerData(obj, assay = "RNA", layer = "data") <- norm_mat[pool_genes, , drop = FALSE]
  obj <- Seurat::AddModuleScore(obj, features = unname(feature_list), pool = pool_genes,
                                nbin = nbin, ctrl = ctrl, seed = seed, name = "MOD_", search = FALSE)
  out <- as.matrix(obj@meta.data[, paste0("MOD_", seq_along(feature_list)), drop = FALSE])
  colnames(out) <- names(feature_list)
  out
}

build_go_sets_all <- function(entrez_universe) {
  go_map <- suppressMessages(
    AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db,
                          keys = unique(as.character(entrez_universe)),
                          keytype = "ENTREZID", columns = "GOALL")
  )
  go_map <- unique(go_map[!is.na(go_map$GOALL), c("ENTREZID", "GOALL")])
  split(go_map$ENTREZID, go_map$GOALL)
}

map_unique_entrez <- function(symbols) {
  mm <- suppressMessages(
    AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db, keys = unique(symbols),
                          keytype = "SYMBOL", columns = "ENTREZID")
  )
  mm <- mm[!is.na(mm$ENTREZID) & nzchar(mm$ENTREZID), c("SYMBOL", "ENTREZID"), drop = FALSE]
  mm[!duplicated(mm$SYMBOL) & !duplicated(mm$ENTREZID), , drop = FALSE]
}

select_shared_subtype_positive <- function(raw_g, log_g, subtype_vec) {
  pos_idx <- which(raw_g > 0)
  if (length(pos_idx) < 20L) {
    return(list(status = "inestimable", pos_idx = pos_idx, sup_pos = integer(0),
                cut_val = NA_real_, n_sup_st = 0L, high_flag = integer(0)))
  }
  cut_val <- unname(quantile(log_g[pos_idx], probs = 0.75, type = 7, names = FALSE))
  is_high_all <- as.integer(log_g[pos_idx] >= cut_val)
  tab_sz <- table(factor(subtype_vec[pos_idx]), factor(is_high_all, levels = c(0, 1)))
  sh_st <- rownames(tab_sz)[tab_sz[, "0"] >= 10L & tab_sz[, "1"] >= 10L]
  sup_pos <- pos_idx[as.character(subtype_vec[pos_idx]) %in% sh_st]
  n_st <- length(sh_st)
  status <- if (n_st >= 2L) "multi_subtype" else if (n_st == 1L) "single_subtype_only" else "inestimable"
  list(
    status = status, pos_idx = pos_idx, sup_pos = sup_pos,
    cut_val = cut_val, n_sup_st = n_st,
    high_flag = as.integer(log_g[sup_pos] >= cut_val)
  )
}

run_gsea_contrast <- function(expr_mat, design_mat, coef_name, entrez_ids, go_full,
                              min_size = 15L, max_size = 500L) {
  fit <- limma::eBayes(limma::lmFit(expr_mat, design_mat), trend = TRUE)
  t_stat <- setNames(fit$t[, coef_name], as.character(entrez_ids))
  rnk <- sort(t_stat[is.finite(t_stat)], decreasing = TRUE)

  sets <- lapply(go_full, function(v) intersect(v, names(rnk)))
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]

  set.seed(seed_default)
  fg <- as.data.frame(fgsea::fgseaMultilevel(
    pathways = sets, stats = rnk, minSize = min_size, maxSize = max_size,
    gseaParam = 1, eps = 1e-10, nPermSimple = 1000L,
    BPPARAM = BiocParallel::SerialParam()
  ))
  fg$leadingEdge <- vapply(fg$leadingEdge, paste, character(1), collapse = ";")
  fg$n_genes_ranked <- length(rnk)
  fg$n_go_tested <- length(sets)
  fg
}

fit_linear_pair <- function(df, score_cols, pred_col, include_subtype = TRUE,
                            tag1 = "Model1_Base", tag2 = "Model2_Activation_Adjusted") {
  out <- list()
  rhs1 <- if (include_subtype) paste(pred_col, "+ depth + subtype") else paste(pred_col, "+ depth")
  rhs2 <- paste(rhs1, "+ homeo_z + injury_z")
  for (m in score_cols) {
    df$y <- df[[m]]
    for (tag in c(tag1, tag2)) {
      fm <- as.formula(paste("y ~", if (tag == tag1) rhs1 else rhs2))
      fit <- lm(fm, data = df)
      cf <- coef(summary(fit))[pred_col, ]
      ci <- confint(fit, parm = pred_col, level = 0.95)
      out[[length(out) + 1L]] <- data.frame(
        module = m, model = tag, n_cells = nrow(df),
        n_subtypes = if ("subtype" %in% names(df)) nlevels(droplevels(df$subtype)) else 1L,
        beta = unname(cf["Estimate"]), se = unname(cf["Std. Error"]),
        ci95_low = unname(ci[1]), ci95_high = unname(ci[2]),
        t_value = unname(cf["t value"]), p_value = unname(cf["Pr(>|t|)"]),
        vif_predictor = calc_vif_term(fit, pred_col),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

# 5. Spatial weights, Moran's I, GLS convergence ladder, and lineage scoring.
build_hex_weights <- function(x_mm, y_mm, max_dist_mm = 0.12) {
  dmat <- as.matrix(dist(cbind(x_mm, y_mm)))
  adj <- (dmat > 0) & (dmat <= max_dist_mm)
  W <- Matrix::Matrix(adj * 1.0, sparse = TRUE)
  rs <- Matrix::rowSums(W)
  inv_rs <- ifelse(rs > 0, 1 / rs, 0)
  W_std <- Matrix::Diagonal(x = inv_rs) %*% W
  list(W = W_std, n_neighbors = as.integer(rs), S0 = sum(W_std))
}

calc_moran_i <- function(x, W_obj, n_perm = 499L, seed = 42L) {
  ok <- is.finite(x)
  if (sum(ok) < 10L || sd(x[ok]) == 0 || W_obj$S0 <= 0) {
    return(c(I = NA_real_, p = NA_real_))
  }
  n <- length(x)
  z <- x - mean(x)
  denom <- sum(z^2)
  I_obs <- (n / W_obj$S0) * as.numeric(crossprod(z, as.numeric(W_obj$W %*% z))) / denom

  set.seed(seed)
  perm_I <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    zp <- z[sample.int(n)]
    perm_I[b] <- (n / W_obj$S0) * as.numeric(crossprod(zp, as.numeric(W_obj$W %*% zp))) / denom
  }
  p_two <- (1 + sum(abs(perm_I - mean(perm_I)) >= abs(I_obs - mean(perm_I)))) / (n_perm + 1)
  c(I = I_obs, p = p_two)
}

fit_spatial_gls <- function(fm, dat) {
  f1 <- tryCatch(
    nlme::gls(fm, data = dat,
              correlation = nlme::corExp(form = ~ x_mm + y_mm, nugget = TRUE),
              method = "REML",
              control = nlme::glsControl(msMaxIter = 200L, maxIter = 200L)),
    error = function(e) NULL
  )
  if (!is.null(f1)) return(list(fit = f1, tier = "Tier1_default_nlminb"))

  f2 <- tryCatch(
    nlme::gls(fm, data = dat,
              correlation = nlme::corExp(form = ~ x_mm + y_mm, nugget = TRUE),
              method = "REML",
              control = nlme::glsControl(opt = "optim", optimMethod = "BFGS",
                                         msMaxIter = 500L, maxIter = 500L)),
    error = function(e) NULL
  )
  if (!is.null(f2)) return(list(fit = f2, tier = "Tier2_optim_BFGS"))

  f3 <- tryCatch(
    nlme::gls(fm, data = dat,
              correlation = nlme::corExp(value = c(0.3, 0.3), form = ~ x_mm + y_mm, nugget = TRUE),
              method = "REML",
              control = nlme::glsControl(opt = "optim", optimMethod = "BFGS",
                                         msMaxIter = 500L, maxIter = 500L)),
    error = function(e) NULL
  )
  if (!is.null(f3)) return(list(fit = f3, tier = "Tier3_init_range0.3_nugget0.3"))

  list(fit = NULL, tier = "failed")
}

extract_spatial_coef <- function(fit, y_sd, predictor = "Cst7_pos") {
  sm <- summary(fit)
  tab <- if (inherits(fit, "gls")) sm$tTable else coef(sm)
  est <- unname(tab[predictor, 1])
  se  <- unname(tab[predictor, 2])
  p   <- unname(tab[predictor, 4])
  c(beta = est, se = se, beta_std = est / y_sd, se_std = se / y_sd, p_value = p)
}

score_spatial_lineages <- function(counts_7dpi, background_pool, outcome_genes) {
  lineage_pool <- setdiff(intersect(background_pool, rownames(counts_7dpi)),
                          unique(c("Cst7", outcome_genes)))
  lineage_use <- lapply(spatial_lineage_panels, function(gs) intersect(gs, lineage_pool))
  sp_obj <- Seurat::CreateSeuratObject(counts = counts_7dpi, min.cells = 0, min.features = 0)
  sp_obj <- Seurat::NormalizeData(sp_obj, normalization.method = "LogNormalize",
                                  scale.factor = 10000, verbose = FALSE)
  sp_obj <- Seurat::AddModuleScore(sp_obj, features = unname(lineage_use), pool = lineage_pool,
                                   nbin = 24L, ctrl = 100L, seed = seed_default, name = "LIN_")
  out <- as.data.frame(sp_obj@meta.data[, paste0("LIN_", seq_along(lineage_use)), drop = FALSE])
  colnames(out) <- paste0("lin_", names(lineage_use))
  out
}
