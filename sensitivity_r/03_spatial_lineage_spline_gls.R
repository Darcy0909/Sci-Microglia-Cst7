# Extended 7 dpi Visium spatial sensitivity analyses (Fig. S13):
# Model D1 (six lineage signatures replacing the single myeloid score),
# Model D2 (+ natural cubic coordinate splines with 4 df per axis + x:y interaction),
# Model E (exponential spatial generalized least squares with nugget via REML),
# four-section discrete lesion-zone fixed-effect models (OLS and spatial GLS),
# and hexagonal 1-ring 499-permutation two-sided Moran's I diagnostics.

source("config/config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(splines)
  library(nlme)
})

set.seed(seed_default)

res_dir <- file.path(out_dir, "08_sensitivity_spatial")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

p_spots <- file.path(data_dir, "visium_7dpi_12sections_spots.csv")
if (!file.exists(p_spots)) {
  stop("Missing 7 dpi Visium spot table: ", p_spots,
       ". Export Table S14 from Online Resource 1 or prepare per README.md.")
}

spots <- read.csv(p_spots)
modules <- names(spatial_module_go)
lineage_cols <- paste0("lin_", names(spatial_lineage_panels))

# Compute physical Visium hexagonal coordinates (mm; 100 um center-to-center pitch).
if (!all(c("x_mm", "y_mm") %in% names(spots))) {
  spots$x_mm <- 0.05 * spots$array_col
  spots$y_mm <- 0.05 * sqrt(3) * spots$array_row
}

# Score the six literature-based lineage signatures if not yet attached.
if (!all(lineage_cols %in% names(spots))) {
  p_mtx <- file.path(data_dir, "GSE234774", "visium_7dpi_counts.rds")
  if (!file.exists(p_mtx)) {
    stop("Lineage signature columns missing from spots table and ", p_mtx, " not found.")
  }
  v_obj <- readRDS(p_mtx)
  lin_scores <- score_spatial_lineages(v_obj$counts, v_obj$background_pool, v_obj$outcome_genes)
  for (lc in lineage_cols) spots[[lc]] <- lin_scores[[lc]]
  rm(v_obj)
  invisible(gc())
}

sections <- unique(spots$section_id)
sec_rows <- list()
diag_rows <- list()
zone_rows <- list()

for (sid in sections) {
  d <- spots[spots$section_id == sid, , drop = FALSE]
  d$depth <- as.numeric(scale(log1p(d$nCount_Spatial)))
  d$nfeat <- as.numeric(scale(log1p(d$nFeature_Spatial)))
  d$myeloid_z <- as.numeric(scale(d$Myeloid_abundance_score))
  for (lc in lineage_cols) d[[paste0(lc, "_z")]] <- as.numeric(scale(d[[lc]]))

  W_obj <- build_hex_weights(d$x_mm, d$y_mm, max_dist_mm = 0.12)
  lin_rhs <- paste(paste0(lineage_cols, "_z"), collapse = " + ")
  spline_rhs <- "splines::ns(x_mm, df = 4) + splines::ns(y_mm, df = 4) + x_mm:y_mm"

  for (mod in modules) {
    d$y <- d[[paste0(mod, "_score")]]
    y_sd <- sd(d$y)

    f_c  <- y ~ Cst7_pos + depth + nfeat + myeloid_z
    f_d1 <- as.formula(paste("y ~ Cst7_pos + depth + nfeat +", lin_rhs))
    f_d2 <- as.formula(paste("y ~ Cst7_pos + depth + nfeat +", lin_rhs, "+", spline_rhs))

    m_c  <- lm(f_c, data = d)
    m_d1 <- lm(f_d1, data = d)
    m_d2 <- lm(f_d2, data = d)
    g_e  <- fit_spatial_gls(f_d2, d)

    models_lin <- list(
      C_Myeloid = m_c,
      D1_Six_Lineages = m_d1,
      D2_Lineages_2DSpline = m_d2
    )
    for (m_nm in names(models_lin)) {
      fit <- models_lin[[m_nm]]
      st <- extract_spatial_coef(fit, y_sd)
      ci <- confint(fit, parm = "Cst7_pos", level = 0.95) / y_sd
      sec_rows[[length(sec_rows) + 1L]] <- data.frame(
        animal_id = d$animal_id[1], section_id = sid, HE_QC_status = d$HE_QC_status[1],
        n_spots = nrow(d), module = mod, model = m_nm,
        beta = st["beta"], se = st["se"], beta_std = st["beta_std"], se_std = st["se_std"],
        ci95_low_std = unname(ci[1]), ci95_high_std = unname(ci[2]),
        p_value = st["p_value"], stringsAsFactors = FALSE
      )
    }

    mi_raw <- calc_moran_i(d$y, W_obj, n_perm = 499L, seed = seed_default)
    mi_c   <- calc_moran_i(as.numeric(residuals(m_c)), W_obj, n_perm = 499L, seed = seed_default)
    mi_d2  <- calc_moran_i(as.numeric(residuals(m_d2)), W_obj, n_perm = 499L, seed = seed_default)

    if (!is.null(g_e$fit)) {
      st_e <- extract_spatial_coef(g_e$fit, y_sd)
      ci_e <- confint(g_e$fit, parm = "Cst7_pos", level = 0.95) / y_sd
      sec_rows[[length(sec_rows) + 1L]] <- data.frame(
        animal_id = d$animal_id[1], section_id = sid, HE_QC_status = d$HE_QC_status[1],
        n_spots = nrow(d), module = mod, model = "E_Spatial_GLS",
        beta = st_e["beta"], se = st_e["se"], beta_std = st_e["beta_std"], se_std = st_e["se_std"],
        ci95_low_std = unname(ci_e[1]), ci95_high_std = unname(ci_e[2]),
        p_value = st_e["p_value"], stringsAsFactors = FALSE
      )
      r_white <- as.numeric(residuals(g_e$fit, type = "normalized"))
      mi_e <- calc_moran_i(r_white, W_obj, n_perm = 499L, seed = seed_default)
      cpar <- coef(g_e$fit$modelStruct$corStruct, unconstrained = FALSE)
      range_est <- unname(cpar["range"])
      nugget_est <- unname(cpar["nugget"])
      boundary_flag <- is.na(range_est) || range_est < 0.02 || range_est > 20 ||
        is.na(nugget_est) || nugget_est < 0.001 || nugget_est > 0.999
    } else {
      mi_e <- c(I = NA_real_, p = NA_real_)
      range_est <- NA_real_; nugget_est <- NA_real_; boundary_flag <- TRUE
    }

    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      animal_id = d$animal_id[1], section_id = sid, HE_QC_status = d$HE_QC_status[1],
      module = mod, gls_converged = !is.null(g_e$fit), gls_tier = g_e$tier,
      gls_range_mm = range_est, gls_nugget = nugget_est,
      boundary_param_flag = boundary_flag,
      moran_I_raw = mi_raw["I"], moran_p_raw = mi_raw["p"],
      moran_I_ModelC = mi_c["I"], moran_p_ModelC = mi_c["p"],
      moran_I_ModelD2 = mi_d2["I"], moran_p_ModelD2 = mi_d2["p"],
      moran_I_ModelE_whitened = mi_e["I"], moran_p_ModelE_whitened = mi_e["p"],
      stringsAsFactors = FALSE
    )

    # Discrete anatomical lesion-zone sensitivity on four annotated sections from two animals.
    if ("lesion_zone" %in% names(d) && sum(!is.na(d$lesion_zone)) == nrow(d) &&
        length(unique(d$lesion_zone)) > 1L) {
      d$lesion_zone <- factor(d$lesion_zone)
      f_zone <- as.formula(paste("y ~ Cst7_pos + depth + nfeat +", lin_rhs, "+ lesion_zone"))
      mz <- lm(f_zone, data = d)
      st_ols <- extract_spatial_coef(mz, y_sd)
      ci_ols <- confint(mz, parm = "Cst7_pos", level = 0.95) / y_sd
      gz <- fit_spatial_gls(f_zone, d)
      st_gls <- if (!is.null(gz$fit)) extract_spatial_coef(gz$fit, y_sd) else rep(NA_real_, 5)

      zone_rows[[length(zone_rows) + 1L]] <- data.frame(
        animal_id = d$animal_id[1], section_id = sid, HE_QC_status = d$HE_QC_status[1],
        module = mod, n_spots = nrow(d), n_zones = nlevels(d$lesion_zone),
        ols_beta_std = st_ols["beta_std"], ols_se_std = st_ols["se_std"],
        ols_ci95_low_std = unname(ci_ols[1]), ols_ci95_high_std = unname(ci_ols[2]),
        gls_converged = !is.null(gz$fit),
        gls_beta_std = st_gls["beta_std"], gls_se_std = st_gls["se_std"],
        stringsAsFactors = FALSE
      )
    }
  }
}

sec_df <- do.call(rbind, sec_rows)
anim_all <- aggregate(beta_std ~ animal_id + module + model, data = sec_df, FUN = mean)
anim_pass <- aggregate(beta_std ~ animal_id + module + model,
                       data = subset(sec_df, HE_QC_status == "Pass"), FUN = mean)

write_csv_clean(sec_df, file.path(res_dir, "spatial_sensitivity_by_section.csv"))
write_csv_clean(anim_all, file.path(res_dir, "spatial_sensitivity_by_animal_all12.csv"))
write_csv_clean(anim_pass, file.path(res_dir, "spatial_sensitivity_by_animal_hepass8.csv"))
write_csv_clean(do.call(rbind, diag_rows), file.path(res_dir, "spatial_gls_moran_diagnostics.csv"))
if (length(zone_rows) > 0L) {
  write_csv_clean(do.call(rbind, zone_rows), file.path(res_dir, "spatial_lesion_zone_4sections.csv"))
}
