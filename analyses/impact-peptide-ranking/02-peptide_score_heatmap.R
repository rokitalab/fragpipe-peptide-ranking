library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(readxl)
library(optparse)
ht_opt$message = FALSE

option_list <- list(
  make_option("--patient_id", type = "character", default = "IMPACT002"),
  make_option("--input_dir", type = "character", default = "cavatica-local")
)

opt <- parse_args(OptionParser(option_list = option_list))

patientid <- opt$patient_id

fragpipe_dir <- normalizePath(opt$input_dir, mustWork = FALSE)
results_dir <- file.path(fragpipe_dir, patientid)

peptide_with_all_stats <- readxl::read_excel(file.path(paste0(results_dir, "/", patientid, "_peptide_stats_summary.xlsx")))

#============================
# 7) ranking peptides
#============================

# collapse to one peptide per row
peptide_rank_input <- peptide_with_all_stats %>%
  group_by(PeptideSequence) %>%
  summarise(
    Nondegenerate = case_when(
      any(protxml_any_nondegenerate_evidence == FALSE, na.rm = TRUE) ~ "no",
      any(protxml_any_nondegenerate_evidence == TRUE,  na.rm = TRUE) ~ "yes",
      TRUE ~ "unknown"
    ),
    protxml_ever_degenerate =
      any(protxml_any_nondegenerate_evidence == FALSE, na.rm = TRUE),
    Original = first(na.omit(Original)),
    Protein = first(na.omit(Protein)),
    sample = paste(sort(unique(na.omit(sample))), collapse = ";"),
    fdrs = paste(sort(unique(na.omit(fdr))), collapse = ";"),
    
    seen_fdr_005 = any(fdr == 0.05, na.rm = TRUE),
    seen_fdr_01  = any(fdr == 0.1, na.rm = TRUE),
    n_fdrs = dplyr::n_distinct(fdr[!is.na(fdr)]),
    
    protxml_best_nsp_adjusted_probability =
      if (all(is.na(protxml_best_nsp_adjusted_probability))) NA_real_ else max(protxml_best_nsp_adjusted_probability, na.rm = TRUE),
    protxml_best_initial_probability =
      if (all(is.na(protxml_best_initial_probability))) NA_real_ else max(protxml_best_initial_probability, na.rm = TRUE),
    
    psm_best_Probability =
      if (all(is.na(psm_best_Probability))) NA_real_ else max(psm_best_Probability, na.rm = TRUE),
    psm_best_Hyperscore =
      if (all(is.na(psm_best_Hyperscore))) NA_real_ else max(psm_best_Hyperscore, na.rm = TRUE),
    psm_best_Nextscore =
      if (all(is.na(psm_best_Nextscore))) NA_real_ else max(psm_best_Nextscore, na.rm = TRUE),
    psm_best_SpectralSim =
      if (all(is.na(psm_best_SpectralSim))) NA_real_ else max(psm_best_SpectralSim, na.rm = TRUE),
    psm_best_RTScore =
      if (all(is.na(psm_best_RTScore))) NA_real_ else max(psm_best_RTScore, na.rm = TRUE),
    psm_best_Expectation =
      if (all(is.na(psm_best_Expectation))) NA_real_ else min(psm_best_Expectation, na.rm = TRUE),
    
    psm_n_fractions =
      if (all(is.na(psm_n_fractions))) NA_real_ else max(psm_n_fractions, na.rm = TRUE),
    psm_total_entries =
      if (all(is.na(psm_total_entries))) NA_real_ else max(psm_total_entries, na.rm = TRUE),
    
    msstats_intensity =
      if (all(is.na(msstats_intensity))) NA_real_ else max(msstats_intensity, na.rm = TRUE),
    psm_best_Intensity =
      if (all(is.na(psm_best_Intensity))) NA_real_ else max(psm_best_Intensity, na.rm = TRUE),
  
    .groups = "drop"
  )


# perform ranking
pct_rank01 <- function(x, min_score = 0.1) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  pr <- dplyr::percent_rank(replace(x, is.na(x), min(x, na.rm = TRUE)))
  min_score + pr * (1 - min_score)
}

inv_pct_rank01 <- function(x, min_score = 0.1) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  pr <- 1 - dplyr::percent_rank(replace(x, is.na(x), max(x, na.rm = TRUE)))
  min_score + pr * (1 - min_score)
}

pct_rank01_abundance <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  dplyr::percent_rank(x)
}


ranked_peptides <- peptide_rank_input %>%
  mutate(
    # choose best available ProteinProphet probability
        protxml_best_probability = case_when(
          !is.na(protxml_best_nsp_adjusted_probability) ~
            protxml_best_nsp_adjusted_probability,
          !is.na(protxml_best_initial_probability) ~
            protxml_best_initial_probability,
          TRUE ~ NA_real_
        ),
    score_protxml       = pct_rank01(protxml_best_probability),
    score_protxml_nsp   = pct_rank01(protxml_best_nsp_adjusted_probability),
    score_protxml_init  = pct_rank01(protxml_best_initial_probability),
    score_psm_prob      = pct_rank01(psm_best_Probability),
    score_hyperscore    = pct_rank01(psm_best_Hyperscore),
    score_nextscore     = pct_rank01(psm_best_Nextscore),
    score_spectralsim   = pct_rank01(psm_best_SpectralSim),
    score_rtscore       = pct_rank01(psm_best_RTScore),
    score_expect        = inv_pct_rank01(psm_best_Expectation),
    score_fractions     = pct_rank01(psm_n_fractions),
    score_entries       = pct_rank01(psm_total_entries),
    score_msstats_int   = pct_rank01_abundance(msstats_intensity),
    score_psm_int       = pct_rank01(psm_best_Intensity),
    
    score_fdr = case_when(
      seen_fdr_005 ~ 1.0,
      seen_fdr_01  ~ 0.5,
      TRUE ~ 0
    ),
    
    identification_score = rowMeans(
      cbind(score_protxml, score_psm_prob, score_expect),
      na.rm = TRUE
    ),
    spectral_score = rowMeans(
      cbind(score_hyperscore, score_nextscore, score_spectralsim, score_rtscore),
      na.rm = TRUE
    ),
    reproducibility_score = rowMeans(
      cbind(score_fractions, score_entries),
      na.rm = TRUE
    ),
    
    abundance_score =
      0.7 * coalesce(score_msstats_int, 0) +
      0.3 * coalesce(score_psm_int, 0),
    
    score_degeneracy_penalty = case_when(
      protxml_ever_degenerate ~ -0.05,
      TRUE ~ 0
    ),
    
    peptide_rank_score =
      0.35 * coalesce(identification_score, 0) +
      0.30 * coalesce(spectral_score, 0) +
      0.15 * coalesce(reproducibility_score, 0) +
      0.10 * coalesce(score_fdr, 0) +
      0.10 * coalesce(abundance_score, 0) +
      coalesce(score_degeneracy_penalty, 0)
  ) %>%

  arrange(desc(peptide_rank_score))

# add tiers
ranked_peptides <- ranked_peptides %>%
  mutate(
    tier = case_when(
      # Tier 1: very high confidence, strong spectra, strict FDR
      identification_score >= 0.75 &
        spectral_score       >= 0.75 &
        psm_best_Hyperscore  >= 30  &
        psm_best_Expectation  <= 1e-4  &
        psm_best_SpectralSim >= 0.85 &
        score_fdr            >= 1.0  ~ "Tier 1",
      
      # Tier 2: high confidence, reasonable spectra
      identification_score >= 0.50 &
        spectral_score       >= 0.50 &
        psm_best_Hyperscore  >= 20 &
        psm_best_Expectation  <= 1e-3 &
        psm_best_SpectralSim >= 0.70 ~ "Tier 2",
      
      # Tier 3: moderate confidence, reasonable spectra
      identification_score >= 0.50 &
        spectral_score       >= 0.50 &
        psm_best_Hyperscore  >= 12 &
        psm_best_Expectation  <= 1e-2 &
        psm_best_SpectralSim >= 0.50 ~ "Tier 3",
      
      # Tier 4: everything else (lower confidence)
      TRUE                              ~ "Tier 4"
    ),
    tier = factor(tier, levels = c("Tier 1", "Tier 2", "Tier 3", "Tier 4"))
  )

writexl::write_xlsx(ranked_peptides, file.path(paste0(results_dir, "/", patientid, "_peptide_ranking.xlsx")))

#============================
# 1) HEATMAP INPUT
#============================

heatmap_df <- ranked_peptides %>%
  mutate(
    fdr_group = case_when(
      seen_fdr_005 & seen_fdr_01 ~ "0.05+0.1",
      seen_fdr_005 ~ "0.05 only",
      seen_fdr_01 ~ "0.1 only",
      TRUE ~ "unknown"
    ),
    fraction_group = case_when(
      is.na(psm_n_fractions) ~ "unknown",
      psm_n_fractions >= 4 ~ "4+",
      psm_n_fractions == 3 ~ "3",
      psm_n_fractions == 2 ~ "2",
      psm_n_fractions == 1 ~ "1",
      TRUE ~ "unknown"
    )
  ) %>%
  arrange(desc(peptide_rank_score)) %>%
  distinct(PeptideSequence, .keep_all = TRUE)

#============================
# 2) MAIN MATRIX
#============================

mat <- heatmap_df %>%
  transmute(
    `Rank score` = peptide_rank_score,
    
    `PSM expectation` = score_expect,
    `PSM Prob (Peptide-Spectrum Match)` = score_psm_prob,
    `Peptide Prob (Peptide Accuracy)` = score_protxml_init,
    `NSP-Adj Prob (Peptide-Protein Match)` = score_protxml_nsp,
    `IDENTIFICATION score` = identification_score,
    
    `PSM Hyperscore` = score_hyperscore,
    `PSM Nextscore` = score_nextscore,
    `PSM SpectralSim` = score_spectralsim,
    `PSM RTScore` = score_rtscore,
    `SPECTRAL score` = spectral_score,
    
    `N Fractions score` = score_fractions,
    `Total PSM Obs score` = score_entries,
    `REPRODUCIBILITY score` = reproducibility_score,
    
    `PSM intensity (Peptide)` = score_psm_int,
    `MSstats intensity (Protein)` = score_msstats_int,
    `ABUNDANCE` = abundance_score,
    
    `FDR` = score_fdr
  ) %>%
  as.matrix()

rownames(mat) <- ifelse(
  is.na(heatmap_df$Original) | heatmap_df$Original == "",
  heatmap_df$PeptideSequence,
  paste0("*", heatmap_df$PeptideSequence)
)

#============================
# 3) ROW ANNOTATIONS
#============================

row_ha <- rowAnnotation(
  Tier = heatmap_df$tier,
  FDR = heatmap_df$fdr_group,
  Fractions = heatmap_df$fraction_group,
  Nondegenerate = heatmap_df$Nondegenerate,
  col = list(
    Tier = c(
        "Tier 1" = "#009E73",
        "Tier 2" = "#F0E442",
        "Tier 3" = "#D55E00",
        "Tier 4" = "#7570b3"
      ),
    FDR = c(
      "0.05+0.1" = "#009E73",
      "0.05 only" = "#d95f02",
      "0.1 only" = "#7570b3",
      "unknown" = "grey85"
    ),
    Fractions = c(
      "1" = "#fddbc7",
      "2" = "#f4a582",
      "3" = "#ca0020",
      "4+" = "darkred",
      "unknown" = "grey85"
    ),
    Nondegenerate = c(
      "yes" = "#009E73",    # green
      "no" = "#D55E00"    # red
    )
  ),
  gp = gpar(col = "black", lwd = 0.4),
  annotation_legend_param = list(
    border = "black",
    labels_gp = gpar(fontsize = 9),
    title_gp  = gpar(fontsize = 10, fontface = "bold")
  ),
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 10),
  simple_anno_size = unit(0.35, "cm"),
  na_col = "grey85"
)

# MSstats intensity legend to show missing data
na_legend <- Legend(
  title = "MSstats Intensity",
  labels = "None",
  legend_gp = gpar(
    fill = "grey85",     # NA cell color
    col  = "black",      # border color
    lwd  = 0.8           # border width
  ),
  border = "black",
  labels_gp = gpar(fontsize = 9),
  title_gp  = gpar(fontsize = 10, fontface = "bold")
)

#============================
# 4) SAMPLE/RUN PRESENCE
#============================
# all peptide rows in heatmap order
peptide_order <- heatmap_df %>%
  distinct(PeptideSequence)

# full run/sample universe from the full table
#sample_run_ref <- peptide_with_all_stats %>%
#  distinct(sample, run) %>%
#  mutate(sample_run = paste0("run", run, "_", sample)) %>%
#  arrange(run, sample)

sample_run_ref <- peptide_with_all_stats %>%
  select(sample) %>%
  unique()

sample_run_levels <- sample_run_ref$sample

# observed peptide presences
presence_long <- peptide_with_all_stats %>%
  distinct(PeptideSequence, sample) %>%
  mutate(
    sample_run = sample,
    value = 1L
  ) %>%
  select(PeptideSequence, sample_run, value)

# complete to all peptides x all sample_run combos
presence_complete <- tidyr::expand_grid(
  PeptideSequence = peptide_order$PeptideSequence,
  sample_run = sample_run_levels
) %>%
  left_join(presence_long, by = c("PeptideSequence", "sample_run")) %>%
  mutate(value = dplyr::coalesce(value, 0L))

# wide matrix
presence_mat <- presence_complete %>%
  tidyr::pivot_wider(
    names_from = sample_run,
    values_from = value
  ) %>%
  select(PeptideSequence, all_of(sample_run_levels))

presence_mat <- as.matrix(presence_mat[, -1, drop = FALSE])
rownames(presence_mat) <- rownames(mat)

stopifnot(nrow(presence_mat) == nrow(mat))
#============================
# 5) COLUMN GROUPING
#============================

col_groups <- factor(
  c(
    "Overall",
    "Identification", "Identification", "Identification", "Identification", "Identification",
    "Spectral", "Spectral", "Spectral", "Spectral", "Spectral",
    "Reproducibility", "Reproducibility", "Reproducibility",
    "Abundance", "Abundance", "Abundance",
    "FDR"
  ),
  levels = c("Overall", "Identification", "Spectral", "Reproducibility", "Abundance", "FDR")
)


#============================
# 6) GROUP LABELS (BOTTOM)
#============================

bottom_ha <- HeatmapAnnotation(
  group = anno_block(
    panel_fun = function(index, level) {
      grid.lines(
        x = unit(c(0, 1), "npc"),
        y = unit(1, "npc"),
        gp = gpar(col = "black", lwd = 1)
      )
      grid.text(
        label = as.character(level)[1],
        x = unit(0.5, "npc"),
        y = unit(0.6, "npc"),
        gp = gpar(fontsize = 8, fontface = "bold")
      )
    },
    gp = gpar(fill = NA, col = NA)
  ),
  which = "column",
  show_annotation_name = FALSE,
  annotation_height = unit(6, "mm")
)

#============================
# 7) MAIN HEATMAP
#============================

main_ht <- Heatmap(
  mat,
  col = colorRamp2(c(0, 0.5, 1), c("white", "#9ecae1", "#08519c")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = heatmap_df$tier,
  row_gap = unit(3, "mm"),
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 8
    ),
  left_annotation = row_ha,
  column_split = col_groups,
  column_gap = unit(5, "mm"),
  show_column_names = TRUE,
  column_names_side = "top",
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(col = "black", lwd = 0.8),
  bottom_annotation = bottom_ha,
  column_title = "IMPACT002 tumor-specific peptide heatmap",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  heatmap_legend_param = list(
    title = "Weight",
    legend_gp = gpar(col = "black", lwd = 1),
    border = "black"
  )
)


#============================
# 8) PRESENCE HEATMAP
#============================

presence_ht <- Heatmap(
  presence_mat,
  name = "present",
  col = c("0" = "white", "1" = "grey"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_side = "top",
  column_names_gp = gpar(fontsize = 8),
  width = unit(max(2, ncol(presence_mat) * 0.25), "cm"),
  rect_gp = gpar(col = "black"),
  heatmap_legend_param = list(
    at = c(0, 1),
    labels = c("no", "yes"),
    title = "Sample",
    border = "black"
    )
)

ht_list <- main_ht + presence_ht

pdf(file.path(paste0(results_dir, "/", patientid, "_peptide_heatmap.pdf")), height = 13, width = 10)
draw(ht_list, merge_legends = TRUE)
dev.off()

