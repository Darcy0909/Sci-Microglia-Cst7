# Shared paths, gene panels, and analytical constants.

data_dir <- Sys.getenv("SCI_CST7_DATA_DIR", "data")
out_dir  <- Sys.getenv("SCI_CST7_OUT_DIR", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

seed_default <- 42L

mg_states <- c("IM", "Homeos", "Div_Mg", "IFN_Mg")

# Functional modules evaluated in 7 dpi microglia (22 genes; Cst7 excluded).
functional_modules <- list(
  Phagocytosis = c("Mertk", "Trem2", "Tyrobp", "Cd68", "Fcgr1"),
  Lysosome = c("Ctsb", "Ctsd", "Ctsl", "Ctss", "Lamp1", "Lamp2", "Hexb"),
  Lipid_metabolism = c("Apoe", "Lpl", "Abca1", "Npc2", "Lipa"),
  Inflammatory_response = c("Tnf", "Il1b", "Cxcl2", "Ccl3", "Nfkbia")
)

# Literature-based microglial activation covariates non-overlapping with functional_modules and Cst7.
homeostatic_markers <- c(
  "P2ry12", "Tmem119", "Cx3cr1", "Siglech", "Gpr34",
  "Sall1", "Olfml3", "P2ry13", "Selplg", "Fcrls"
)

# 11 retained non-lysosomal injury-activation markers (Clec7a absent from matrices).
injury_activation_markers <- c(
  "Spp1", "Gpnmb", "Igf1", "Itgax", "Fabp5", "Lgals3",
  "Cd9", "Fth1", "Ftl1", "Cd44", "Vim"
)

# Nine-gene comparator panel evaluated under the same within-microglia framework.
comparator_genes <- c(
  "Cst7", "Gpnmb", "Ms4a7", "Cd5l", "Spp1",
  "Ch25h", "Wfdc17", "Ifi27l2a", "Top2a"
)

# Canonical lineage signatures for Visium spatial composition adjustment
# (46 retained genes with zero overlap against Cst7 and the three spatial GO outcomes).
spatial_lineage_panels <- list(
  Microglia_sig = c("P2ry12", "Tmem119", "Siglech", "Cx3cr1", "Sall1", "Gpr34", "Fcrls", "Olfml3"),
  Macrophage_sig = c("Ccr2", "Plac8", "Ly6c2", "Ms4a7", "Pf4", "Mrc1", "F13a1", "Cd163"),
  Astrocyte_sig = c("Aqp4", "Aldh1l1", "Slc1a3", "Sox9", "Gja1", "S100b", "Acsbg1"),
  Oligodendrocyte_sig = c("Mbp", "Plp1", "Mog", "Mag", "Mobp", "Cnp", "Ermn", "Opalin"),
  Neuron_sig = c("Snap25", "Syt1", "Rbfox3", "Slc17a6", "Gad1", "Nefl", "Nefm", "Tubb3"),
  Vascular_stromal_sig = c("Cldn5", "Pecam1", "Flt1", "Col1a1", "Col1a2", "Dcn", "Lum")
)

# Spatial pathway modules (GO-derived, excluding Cst7).
spatial_module_go <- c(
  Lysosome = "GO:0005764",
  Antigen_processing_and_presentation = "GO:0019882",
  Glycoprotein_catabolic_process = "GO:0006516"
)

write_csv_clean <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, path, row.names = FALSE, na = "")
}

# Load shared statistical and scoring helpers when available.
if (file.exists("config/helpers.R")) {
  source("config/helpers.R")
}
