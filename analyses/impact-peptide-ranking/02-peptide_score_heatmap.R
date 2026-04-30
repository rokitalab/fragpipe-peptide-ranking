library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(readxl)
library(optparse)

source("util.R")

ht_opt$message = FALSE

option_list <- list(
  make_option("--patient_id", type = "character", default = "IMPACT002"),
  make_option("--input_dir", type = "character", default = "cavatica-local"),
  make_option("--pdf_height", type = "double", default = NA_real_),
  make_option("--strict_na", type = "logical", default = FALSE),
  make_option("--show_fractions", type = "logical", default = FALSE)
)

opt <- parse_args(OptionParser(option_list = option_list))

show_fractions <- isTRUE(opt$show_fractions)

patientid <- opt$patient_id

fragpipe_dir <- normalizePath(opt$input_dir, mustWork = FALSE)
results_dir <- file.path(fragpipe_dir, patientid)

peptide_with_all_stats <- readxl::read_excel(file.path(paste0(results_dir, "/", patientid, "_peptide_stats_summary.xlsx")))

if (isTRUE(opt$strict_na)) {
  strict_na_cols <- c(
    "PeptideSequence",
    "perc_best_score",
    "perc_best_qvalue",
    "perc_best_pep",
    "psm_best_Hyperscore",
    "psm_best_Nextscore",
    "psm_best_SpectralSim",
    "psm_best_RTScore",
    "psm_best_Intensity"
  )

  validate_required_cols(peptide_with_all_stats, strict_na_cols)
  validate_no_na(peptide_with_all_stats, strict_na_cols)
}

#============================
# 7) ranking peptides
#============================

# collapse to one peptide per row
peptide_rank_input <- peptide_with_all_stats %>%
  group_by(PeptideSequence) %>%
  summarise(
    Protein = first(na.omit(Protein)),
    `Prev AA` = if (all(is.na(`Prev AA`))) NA_character_ else first(na.omit(`Prev AA`)),
    `Next AA` = if (all(is.na(`Next AA`))) NA_character_ else first(na.omit(`Next AA`)),
    Protein.Start = if (all(is.na(Protein.Start))) NA_real_ else first(na.omit(Protein.Start)),
    Protein.End = if (all(is.na(Protein.End))) NA_real_ else first(na.omit(Protein.End)),
    `Peptide Length` = if (all(is.na(`Peptide Length`))) NA_real_ else first(na.omit(`Peptide Length`)),
    sample = paste(sort(unique(na.omit(sample))), collapse = ";"),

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

    psm_best_Intensity =
      if (all(is.na(psm_best_Intensity))) NA_real_ else max(psm_best_Intensity, na.rm = TRUE),

    perc_best_score =
      if (all(is.na(perc_best_score))) NA_real_ else max(perc_best_score, na.rm = TRUE),
    perc_best_qvalue =
      if (all(is.na(perc_best_qvalue))) NA_real_ else min(perc_best_qvalue, na.rm = TRUE),
    perc_best_pep =
      if (all(is.na(perc_best_pep))) NA_real_ else min(perc_best_pep, na.rm = TRUE),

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

extract_splice_chr_start_end <- function(protein_values) {
  values <- as.character(protein_values)
  n <- length(values)

  chr <- rep(NA_character_, n)
  start <- rep(NA_real_, n)
  end <- rep(NA_real_, n)

  splice_pat <- "^chr[^:]+:(?:\\d+-\\d+_\\d+-\\d+|\\d+_\\d+)_.+_phase[0-2]$"
  snv_or_fusion_pat <- "peptMutPos=|Protein_fusion_site:"

  for (i in seq_len(n)) {
    value <- values[i]
    if (is.na(value) || value == "" || grepl(snv_or_fusion_pat, value)) {
      next
    }
    if (!grepl(splice_pat, value)) {
      next
    }

    chr[i] <- sub("^(chr[^:]+):.*$", "\\1", value)

    match_four_coords <- regmatches(
      value,
      regexec("^chr[^:]+:(\\d+)-(\\d+)_(\\d+)-(\\d+)_.+_phase[0-2]$", value)
    )[[1]]

    if (length(match_four_coords) == 5) {
      coords <- as.numeric(match_four_coords[2:5])
      start[i] <- min(coords)
      end[i] <- max(coords)
      next
    }

    match_two_coords <- regmatches(
      value,
      regexec("^chr[^:]+:(\\d+)_(\\d+)_.+_phase[0-2]$", value)
    )[[1]]

    if (length(match_two_coords) == 3) {
      coords <- as.numeric(match_two_coords[2:3])
      start[i] <- min(coords)
      end[i] <- max(coords)
    }
  }

  tibble(
    Chr = chr,
    Start = start,
    End = end
  )
}


ranked_peptides <- peptide_rank_input %>%
  mutate(
    # delta score: gap between top hit and runner-up
    psm_best_delta_hyperscore = psm_best_Hyperscore - psm_best_Nextscore,

    # ── Identification Confidence (Percolator) ──────────────────────────────
    score_perc_score  = pct_rank01(perc_best_score),
    score_perc_pep    = inv_pct_rank01(perc_best_pep),
    score_perc_qvalue = inv_pct_rank01(perc_best_qvalue),

    # ── Match Quality ───────────────────────────────────────────────────────
    score_hyperscore       = pct_rank01(psm_best_Hyperscore),
    score_delta_hyperscore = pct_rank01(psm_best_delta_hyperscore),

    # ── Orthogonal Consistency ──────────────────────────────────────────────
    score_spectralsim = pct_rank01(psm_best_SpectralSim),
    score_rtscore     = pct_rank01(psm_best_RTScore),

    # ── Abundance ───────────────────────────────────────────────────────────
    score_psm_int = pct_rank01_abundance(psm_best_Intensity),

    # retained for reference only (not used in composite score)
    score_psm_prob  = pct_rank01(psm_best_Probability),
    score_expect    = inv_pct_rank01(psm_best_Expectation),
    score_nextscore = pct_rank01(psm_best_Nextscore),

    # ── Category scores ─────────────────────────────────────────────────────
    identification_score = rowMeans(
      cbind(score_perc_score, score_perc_pep, score_perc_qvalue),
      na.rm = TRUE
    ),
    match_quality_score = rowMeans(
      cbind(score_hyperscore, score_delta_hyperscore),
      na.rm = TRUE
    ),
    consistency_score = rowMeans(
      cbind(score_spectralsim, score_rtscore),
      na.rm = TRUE
    ),
    abundance_score = coalesce(score_psm_int, 0),

    # ── Final rank score: 0.5 × Identification + 0.5 × Abundance ───────────
    peptide_rank_score =
      0.5 * coalesce(identification_score, 0) +
      0.5 * coalesce(abundance_score, 0)
  ) %>%

  arrange(desc(peptide_rank_score))

# add neutral groups
ranked_peptides <- ranked_peptides %>%
  mutate(
    peptide_group = case_when(
      # Force no-abundance peptides into Group D
      abundance_score == 0 ~ "Group D",

      # Group A: highest rank score with strict q-value confidence
      peptide_rank_score >= 0.75 &
        !is.na(perc_best_qvalue) & perc_best_qvalue <= 0.01 ~ "Group A",

      # Group B: strong rank score with good q-value confidence
      peptide_rank_score >= 0.5 &
        !is.na(perc_best_qvalue) & perc_best_qvalue <= 0.05 ~ "Group B",

      # Group C: moderate rank score with moderate q-value confidence
      peptide_rank_score >= 0.25 &
        !is.na(perc_best_qvalue) & perc_best_qvalue <= 0.10 ~ "Group C",

      # Group D: everything else
      TRUE ~ "Group D"
    ),
    peptide_group = factor(peptide_group, levels = c("Group A", "Group B", "Group C", "Group D"))
  ) %>%
  select(-any_of(c("score_fractions", "score_entries", "reproducibility_score")))

ranked_peptides_output <- ranked_peptides %>%
  bind_cols(extract_splice_chr_start_end(.$Protein)) %>%
  relocate(any_of(c(
    "Prev AA",
    "Next AA",
    "Protein.Start",
    "Protein.End",
    "Peptide Length"
  )), .after = "PeptideSequence") %>%
  relocate(any_of("Protein"), .after = "Peptide Length") %>%
  relocate(any_of(c("Chr", "Start", "End")), .after = "Protein")

openxlsx::write.xlsx(
  ranked_peptides_output,
  file.path(paste0(results_dir, "/", patientid, "_peptide_ranking.xlsx")),
  keepNA = TRUE,
  na.string = "NA"
)

#============================
# 1) HEATMAP INPUT
#============================

heatmap_df <- ranked_peptides %>%
  mutate(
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

    `Percolator score`       = score_perc_score,
    `Percolator PEP`         = score_perc_pep,
    `Percolator q-value`     = score_perc_qvalue,
    `IDENTIFICATION score`   = identification_score,

    `PSM Hyperscore`         = score_hyperscore,
    `PSM delta score`        = score_delta_hyperscore,
    `MATCH QUALITY score`    = match_quality_score,

    `PSM SpectralSim`        = score_spectralsim,
    `PSM RTScore`            = score_rtscore,
    `CONSISTENCY score`      = consistency_score,

    `ABUNDANCE (PSM peptide intensity)` = abundance_score
  ) %>%
  as.matrix()

rownames(mat) <- heatmap_df$PeptideSequence

#============================
# 3) ROW ANNOTATIONS
#============================

if (show_fractions) {
  row_ha <- rowAnnotation(
    `Group (q-value)` = heatmap_df$peptide_group,
    Fractions = heatmap_df$fraction_group,
    col = list(
      `Group (q-value)` = c(
          "Group A" = "#009E73",
          "Group B" = "#F0E442",
          "Group C" = "#D55E00",
          "Group D" = "#7570b3"
        ),
      Fractions = c(
        "1" = "#fddbc7",
        "2" = "#f4a582",
        "3" = "#ca0020",
        "4+" = "darkred",
        "unknown" = "grey85"
      )
    ),
    gp = gpar(col = "black", lwd = 0.4),
    annotation_legend_param = list(
      `Group (q-value)` = list(
        at = c("Group A", "Group B", "Group C", "Group D"),
        labels = c(
          "A (<=0.01)",
          "B (<=0.05)",
          "C (<=0.10)",
          "D (>0.10)"
        ),
        border = "black",
        labels_gp = gpar(fontsize = 9),
        title_gp = gpar(fontsize = 10, fontface = "bold")
      ),
      Fractions = list(
        border = "black",
        labels_gp = gpar(fontsize = 9),
        title_gp = gpar(fontsize = 10, fontface = "bold")
      )
    ),
    annotation_name_side = "top",
    annotation_name_gp = gpar(fontsize = 10),
    simple_anno_size = unit(0.35, "cm"),
    na_col = "grey85"
  )
} else {
  row_ha <- rowAnnotation(
    `Group (q-value)` = heatmap_df$peptide_group,
    col = list(
      `Group (q-value)` = c(
          "Group A" = "#009E73",
          "Group B" = "#F0E442",
          "Group C" = "#D55E00",
          "Group D" = "#7570b3"
        )
    ),
    gp = gpar(col = "black", lwd = 0.4),
    annotation_legend_param = list(
      `Group (q-value)` = list(
        at = c("Group A", "Group B", "Group C", "Group D"),
        labels = c(
          "A (<=0.01)",
          "B (<=0.05)",
          "C (<=0.10)",
          "D (>0.10)"
        ),
        border = "black",
        labels_gp = gpar(fontsize = 9),
        title_gp = gpar(fontsize = 10, fontface = "bold")
      )
    ),
    annotation_name_side = "top",
    annotation_name_gp = gpar(fontsize = 10),
    simple_anno_size = unit(0.35, "cm"),
    na_col = "grey85"
  )
}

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
    "Identification", "Identification", "Identification", "Identification",
    "Quality", "Quality", "Quality",
    "Consistency", "Consistency", "Consistency",
    "Abundance"
  ),
  levels = c("Overall", "Identification", "Quality", "Consistency", "Abundance")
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
        gp = gpar(fontsize = 7, fontface = "bold")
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
  row_split = heatmap_df$peptide_group,
  row_title = NULL,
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
  width = unit(ncol(mat) * 0.7, "cm"),
  rect_gp = gpar(col = "black", lwd = 0.8),
  bottom_annotation = bottom_ha,
  column_title = paste0(patientid, " tumor-specific peptide heatmap"),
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

n_peptides <- nrow(heatmap_df)
auto_pdf_height <- 5 + 0.10 * n_peptides
pdf_height <- ifelse(is.na(opt$pdf_height), auto_pdf_height, opt$pdf_height)
pdf_height <- max(6, min(20, pdf_height))

pdf(file.path(paste0(results_dir, "/", patientid, "_peptide_heatmap.pdf")), height = pdf_height, width = 9)
draw(ht_list, merge_legends = TRUE)
dev.off()

