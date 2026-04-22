library(tidyverse)
library(purrr)
library(stringr)
library(readr)
library(xml2)
library(tibble)
library(optparse)

source("util.R")

option_list <- list(
  make_option("--input_dir", type = "character", default = "cavatica-local"),
  make_option("--patient_id", type = "character", default = "IMPACT002"),
  make_option("--ba_list", type = "character", default = "config/ba_dirs_impact002.txt"),
  make_option("--strict_na", type = "logical", default = FALSE)
)

opt <- parse_args(OptionParser(option_list = option_list))

fragpipe_dir <- normalizePath(opt$input_dir, mustWork = FALSE)
patientid    <- opt$patient_id
ba_list_file <- normalizePath(opt$ba_list, mustWork = FALSE)

# read directory names from file
ba_dirs <- read_lines(ba_list_file) %>%
  str_trim() %>%
  discard(~ .x == "") %>%
  discard(~ str_detect(.x, "^#"))

# construct full paths (handles recursive structure)
dirs <- file.path(fragpipe_dir, ba_dirs) %>%
  keep(~ dir.exists(.x) && str_detect(basename(.x), "_results$"))

results_dir <- file.path(fragpipe_dir, patientid)

if (!dir.exists(results_dir)) dir.create(results_dir)

#============================
# helpers
#============================

empty_protxml_tbl <- function() {
  tibble(
    PeptideSequence = character(),
    charge = integer(),
    initial_probability = numeric(),
    nsp_adjusted_probability = numeric(),
    fpkm_adjusted_probability = numeric(),
    peptide_group_designator = character(),
    weight = numeric(),
    group_weight = numeric(),
    is_nondegenerate_evidence = character(),
    n_enzymatic_termini = integer(),
    n_sibling_peptides = numeric(),
    n_sibling_peptides_bin = character(),
    n_instances = integer(),
    exp_tot_instances = numeric(),
    is_contributing_evidence = character(),
    calc_neutral_pep_mass = numeric(),
    sample = character(),
    task_id = character(),
    fdr = numeric(),
    source_xml = character()
  )
}

empty_protxml_summary_tbl <- function() {
  tibble(
    sample = character(),
    task_id = character(),
    fdr = numeric(),
    PeptideSequence = character(),
    protxml_n_entries = integer(),
    protxml_min_charge = integer(),
    protxml_max_charge = integer(),
    protxml_best_initial_probability = numeric(),
    protxml_best_nsp_adjusted_probability = numeric(),
    protxml_best_fpkm_adjusted_probability = numeric(),
    protxml_best_weight = numeric(),
    protxml_best_group_weight = numeric(),
    protxml_max_n_instances = integer(),
    protxml_max_n_sibling_peptides = numeric(),
    protxml_min_enzymatic_termini = integer(),
    protxml_any_nondegenerate_evidence = logical(),
    protxml_any_contributing_evidence = logical(),
    protxml_min_calc_neutral_pep_mass = numeric(),
    protxml_max_calc_neutral_pep_mass = numeric()
  )
}

safe_read_csv <- function(path) {
  read_csv(path, show_col_types = FALSE)
}

safe_read_tsv <- function(path) {
  read_tsv(path, show_col_types = FALSE)
}

normalize_spectrum_id <- function(x) {
  x_chr <- as.character(x)
  out <- x_chr

  # FragPipe spectrum IDs are usually run.scan.scan.charge; remove zero-padding
  # in numeric tokens so psm.tsv and percolator IDs match reliably.
  for (i in seq_along(x_chr)) {
    value <- x_chr[i]
    if (is.na(value) || value == "") {
      next
    }

    parts <- strsplit(value, "\\.", fixed = FALSE)[[1]]
    if (length(parts) < 4) {
      out[i] <- value
      next
    }

    numeric_idx <- suppressWarnings(!is.na(as.numeric(parts)))
    if (any(numeric_idx)) {
      parts[numeric_idx] <- as.character(as.integer(parts[numeric_idx]))
    }

    out[i] <- paste(parts, collapse = ".")
  }

  out
}

extract_prot_fdr <- function(dir) {
  wf_file <- list.files(
    dir,
    pattern = "fragpipe\\.workflow$",
    full.names = TRUE,
    recursive = TRUE
  )
  
  if (length(wf_file) == 0) {
    warning("No workflow file found in: ", dir)
    return(NA_real_)
  }
  
  lines <- read_lines(wf_file[1])
  
  line <- lines[str_detect(lines, "^phi-report\\.filter=")]
  
  if (length(line) == 0) {
    warning("No phi-report.filter line in: ", wf_file[1])
    return(NA_real_)
  }
  
  str_extract(line, "(?<=--prot\\s)\\d+\\.?\\d*") %>%
    as.numeric()
}

#============================
# 1) parse metadata from result directories
#============================
parse_dir_meta <- function(dir) {
  base <- basename(dir)
  
  tibble(
    dir = dir,
    sample = str_extract(base, "^BA_[^_]+"),
    task_id = str_extract(base, "[a-f0-9-]{36}"),
    fdr = extract_prot_fdr(dir)
  )
}

meta <- map_dfr(dirs, parse_dir_meta)

#============================
# 2) read root peptide TSVs first
#============================

peptide_files <- list.files(
  fragpipe_dir,
  pattern = "_combined_peptide_control_filtered\\.tsv$",
  full.names = TRUE,
  recursive = FALSE
)

parse_peptide_file_meta <- function(file) {
  base <- basename(file)
  
  tibble(
    file = file,
    sample = str_extract(base, "^BA_[^_]+"),
    task_id = str_extract(base, "[a-f0-9-]{36}")
  )
}

peptide_meta <- map_dfr(peptide_files, parse_peptide_file_meta) %>%
  left_join(
    meta %>% distinct(sample, task_id, fdr),
    by = c("sample", "task_id")
  )

peptide_df <- map_dfr(seq_len(nrow(peptide_meta)), function(i) {
  file_path <- peptide_meta$file[i]
  
  dat <- safe_read_tsv(file_path) %>%
    mutate(
      sample = peptide_meta$sample[i],
      task_id = peptide_meta$task_id[i],
      fdr = peptide_meta$fdr[i],
      source_file = basename(file_path)
    ) %>%
    select(-`Entry Name`, 
           -`Protein ID`,
           -Gene, 
           -`Protein Description`,
           -starts_with("Rood_IMPACT_DDA"))
  
  if ("Peptide Sequence" %in% names(dat)) {
    dat <- dat %>% rename(PeptideSequence = `Peptide Sequence`)
  }
  if ("Start" %in% names(dat) && !"Protein.Start" %in% names(dat)) {
    dat <- dat %>% rename(Protein.Start = Start)
  }
  if ("End" %in% names(dat) && !"Protein.End" %in% names(dat)) {
    dat <- dat %>% rename(Protein.End = End)
  }
  
  dat
})

if ("PeptideSequence" %in% names(peptide_df)) {
  peptide_df <- peptide_df %>% mutate(PeptideSequence = as.character(PeptideSequence))
}
if ("Protein" %in% names(peptide_df)) {
  peptide_df <- peptide_df %>% mutate(Protein = as.character(Protein))
}

peptide_keys_basic <- peptide_df %>%
  distinct(sample, task_id, fdr, PeptideSequence)

peptide_keys_extended <- peptide_df %>%
  select(any_of(c(
    "sample", "task_id", "fdr",
    "Protein", "PeptideSequence",
    "Protein.Start", "Protein.End"
  ))) %>%
  distinct()

#============================
# 3) read stats tables and filter immediately
#============================

read_and_tag_stats <- function(file_name) {
  map_dfr(seq_len(nrow(meta)), function(i) {
    d <- meta$dir[i]
    
    file_path1 <- file.path(d, "results", file_name)
    file_path2 <- file.path(d, file_name)
    
    file_path <- case_when(
      file.exists(file_path1) ~ file_path1,
      file.exists(file_path2) ~ file_path2,
      TRUE ~ NA_character_
    )
    
    if (is.na(file_path)) {
      message("Skipping missing: ", d, " / ", file_name)
      return(NULL)
    }
    
    dat <- safe_read_csv(file_path)
    
    if ("BioReplicate" %in% names(dat)) {
      dat <- dat %>%
        mutate(
          BioReplicate = stringr::str_pad(as.character(BioReplicate), width = 2, pad = "0")
        )
    }
    
    if ("ProteinName" %in% names(dat) && !"Protein" %in% names(dat)) {
      dat <- dat %>% rename(Protein = ProteinName)
    }
    
    if ("PeptideSequence" %in% names(dat)) {
      dat <- dat %>% mutate(PeptideSequence = as.character(PeptideSequence))
    }
    if ("Protein" %in% names(dat)) {
      dat <- dat %>% mutate(Protein = as.character(Protein))
    }
    
    dat <- dat %>%
      mutate(
        sample = meta$sample[i],
        task_id = meta$task_id[i],
        fdr = meta$fdr[i],
        source_dir = basename(d)
      )
    
    join_cols <- intersect(
      c("sample", "task_id", "fdr", "Protein", "PeptideSequence", "Protein.Start", "Protein.End"),
      names(dat)
    )
    join_cols <- intersect(join_cols, names(peptide_keys_extended))
    
    if (length(join_cols) == 0) {
      return(dat)
    }
    
    dat %>%
      semi_join(peptide_keys_extended, by = join_cols)
  })
}

msstats <- read_and_tag_stats("msstats.csv") %>%
  select(-FragmentIon,
         -ProductCharge,
         -Run) %>%
  dplyr::rename(msstats_intensity = Intensity) %>%
  # add fraction column
  mutate(fraction = ifelse(stringr::str_detect(Condition, "_F\\d{2}$"), Condition,
    paste0(Condition, "_F", BioReplicate))
    )

stats_join_keys <- intersect(
  c("sample", "task_id", "fdr", "Protein", "PeptideSequence", "Protein.Start", "Protein.End"),
  intersect(names(msstats), names(peptide_df))
)

msstats_joinable <- if (nrow(msstats) > 0) {
  msstats %>%
    distinct(across(all_of(stats_join_keys)), .keep_all = TRUE)
} else {
  msstats
}

#============================
# 4) read and summarize protXML peptide identification evidence
#============================

read_protxml_peptides <- function(xml_file, sample, task_id, fdr) {
  if (!file.exists(xml_file)) {
    return(empty_protxml_tbl())
  }
  
  doc <- tryCatch(
    read_xml(xml_file),
    error = function(e) {
      message("Failed to read ", xml_file, ": ", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(doc)) {
    return(empty_protxml_tbl())
  }
  
  peptide_nodes <- xml_find_all(doc, ".//*[local-name()='peptide']")
  
  if (length(peptide_nodes) == 0) {
    return(empty_protxml_tbl())
  }
  
  tibble(
    PeptideSequence = xml_attr(peptide_nodes, "peptide_sequence"),
    charge = suppressWarnings(as.integer(xml_attr(peptide_nodes, "charge"))),
    initial_probability = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "initial_probability"))),
    nsp_adjusted_probability = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "nsp_adjusted_probability"))),
    fpkm_adjusted_probability = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "fpkm_adjusted_probability"))),
    peptide_group_designator = xml_attr(peptide_nodes, "peptide_group_designator"),
    weight = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "weight"))),
    group_weight = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "group_weight"))),
    is_nondegenerate_evidence = xml_attr(peptide_nodes, "is_nondegenerate_evidence"),
    n_enzymatic_termini = suppressWarnings(as.integer(xml_attr(peptide_nodes, "n_enzymatic_termini"))),
    n_sibling_peptides = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "n_sibling_peptides"))),
    n_sibling_peptides_bin = xml_attr(peptide_nodes, "n_sibling_peptides_bin"),
    n_instances = suppressWarnings(as.integer(xml_attr(peptide_nodes, "n_instances"))),
    exp_tot_instances = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "exp_tot_instances"))),
    is_contributing_evidence = xml_attr(peptide_nodes, "is_contributing_evidence"),
    calc_neutral_pep_mass = suppressWarnings(as.numeric(xml_attr(peptide_nodes, "calc_neutral_pep_mass"))),
    sample = sample,
    task_id = task_id,
    fdr = fdr,
    source_xml = basename(xml_file)
  ) %>%
    filter(!is.na(PeptideSequence), PeptideSequence != "")
}

prot_xml_df <- map_dfr(seq_len(nrow(meta)), function(i) {
  d <- meta$dir[i]
  xml_file <- file.path(d, "combined.prot.xml")
  
  if (!file.exists(xml_file)) {
    message("Skipping missing: ", xml_file)
    return(empty_protxml_tbl())
  }
  
  fi <- file.info(xml_file)
  if (is.na(fi$size) || fi$size == 0 || isTRUE(fi$isdir)) {
    message("Skipping missing/empty/invalid: ", xml_file)
    return(empty_protxml_tbl())
  }
  
  # file.access can be unreliable on some mounts, but keep it as a cheap guard
  if (file.access(xml_file, 4) != 0) {
    message("Skipping unreadable: ", xml_file)
    return(empty_protxml_tbl())
  }
  
  read_protxml_peptides(
    xml_file = xml_file,
    sample   = meta$sample[i],
    task_id  = meta$task_id[i],
    fdr      = meta$fdr[i]
  )
})


if (nrow(prot_xml_df) > 0) {
  prot_xml_df <- prot_xml_df %>%
    semi_join(
      peptide_keys_basic,
      by = c("sample", "task_id", "fdr", "PeptideSequence")
    )
}

prot_xml_summary <- if (nrow(prot_xml_df) > 0) {
  prot_xml_df %>%
    group_by(sample, task_id, fdr, PeptideSequence) %>%
    summarise(
      protxml_n_entries = n(),
      protxml_min_charge = if (all(is.na(charge))) NA_integer_ else min(charge, na.rm = TRUE),
      protxml_max_charge = if (all(is.na(charge))) NA_integer_ else max(charge, na.rm = TRUE),
      protxml_best_initial_probability = if (all(is.na(initial_probability))) NA_real_ else max(initial_probability, na.rm = TRUE),
      protxml_best_nsp_adjusted_probability = if (all(is.na(nsp_adjusted_probability))) NA_real_ else max(nsp_adjusted_probability, na.rm = TRUE),
      protxml_best_fpkm_adjusted_probability = if (all(is.na(fpkm_adjusted_probability))) NA_real_ else max(fpkm_adjusted_probability, na.rm = TRUE),
      protxml_best_weight = if (all(is.na(weight))) NA_real_ else max(weight, na.rm = TRUE),
      protxml_best_group_weight = if (all(is.na(group_weight))) NA_real_ else max(group_weight, na.rm = TRUE),
      protxml_max_n_instances = if (all(is.na(n_instances))) NA_integer_ else max(n_instances, na.rm = TRUE),
      protxml_max_n_sibling_peptides = if (all(is.na(n_sibling_peptides))) NA_real_ else max(n_sibling_peptides, na.rm = TRUE),
      protxml_min_enzymatic_termini = if (all(is.na(n_enzymatic_termini))) NA_integer_ else min(n_enzymatic_termini, na.rm = TRUE),
      protxml_any_nondegenerate_evidence = any(is_nondegenerate_evidence == "Y", na.rm = TRUE),
      protxml_any_contributing_evidence = any(is_contributing_evidence == "Y", na.rm = TRUE),
      protxml_min_calc_neutral_pep_mass = if (all(is.na(calc_neutral_pep_mass))) NA_real_ else min(calc_neutral_pep_mass, na.rm = TRUE),
      protxml_max_calc_neutral_pep_mass = if (all(is.na(calc_neutral_pep_mass))) NA_real_ else max(calc_neutral_pep_mass, na.rm = TRUE),
      .groups = "drop"
    )
} else {
  empty_protxml_summary_tbl()
}

#============================
# 5) read fraction-level psm.tsv files
#============================

read_fraction_psm <- function(results_dir, sample, task_id, fdr) {
  psm_files <- list.files(
    results_dir,
    pattern = "^psm\\.tsv$",
    full.names = TRUE,
    recursive = TRUE
  )
  
  if (length(psm_files) == 0) {
    return(tibble())
  }
  
  map_dfr(psm_files, function(psm_file) {
    frac_dir <- basename(dirname(psm_file))
    
    dat <- read_tsv(psm_file, show_col_types = FALSE)
    
    if ("Peptide" %in% names(dat)) {
      dat <- dat %>% rename(PeptideSequence = Peptide)
    }
    if ("Charge" %in% names(dat)) {
      dat <- dat %>% rename(charge = Charge)
    }
    if ("Protein Start" %in% names(dat) && !"Protein.Start" %in% names(dat)) {
      dat <- dat %>% rename(Protein.Start = `Protein Start`)
    }
    if ("Protein End" %in% names(dat) && !"Protein.End" %in% names(dat)) {
      dat <- dat %>% rename(Protein.End = `Protein End`)
    }
    
    keep_cols <- intersect(
      c(
        "Spectrum",
        "PeptideSequence",
        "Modified Peptide",
        "Prev AA",
        "Next AA",
        "Peptide Length",
        "charge",
        "fraction",
        "Protein.Start",
        "Protein.End",
        "SpectralSim",
        "Hyperscore",
        "Nextscore",
        "Probability",
        "RTScore",
        "Expectation",
        "Intensity",
        "Protein",
        "Mapped Genes",
        "Mapped Proteins",
        "Is Unique"
      ),
      names(dat)
    )
    
    dat %>%
      select(all_of(keep_cols)) %>%
      {
        if ("Spectrum" %in% names(.)) {
          mutate(., Spectrum = normalize_spectrum_id(Spectrum))
        } else {
          .
        }
      } %>%
      mutate(
        fraction = frac_dir,
        sample = sample,
        task_id = task_id,
        fdr = fdr,
        psm_source_file = psm_file
      )
  })
}

psm_df <- map_dfr(seq_len(nrow(meta)), function(i) {
  read_fraction_psm(
    results_dir = meta$dir[i],
    sample = meta$sample[i],
    task_id = meta$task_id[i],
    fdr = meta$fdr[i]
  )
})

# retain only peptides in final table
if (nrow(psm_df) > 0) {
  psm_df <- psm_df %>%
    mutate(
      PeptideSequence = as.character(PeptideSequence),
      Protein = if ("Protein" %in% names(.)) as.character(Protein) else Protein
    ) %>%
    semi_join(
      peptide_df %>% distinct(sample, task_id, fdr, PeptideSequence),
      by = c("sample", "task_id", "fdr", "PeptideSequence")
    )
}

#============================
# 5.1) read fraction-level percolator target PSM files
#============================

read_fraction_percolator <- function(results_dir, sample, task_id, fdr) {
  perc_files <- list.files(
    results_dir,
    pattern = "_percolator_target_psms\\.tsv$",
    full.names = TRUE,
    recursive = TRUE
  )

  if (length(perc_files) == 0) {
    return(tibble())
  }

  map_dfr(perc_files, function(perc_file) {
    frac_dir <- basename(dirname(perc_file))

    dat <- read_tsv(perc_file, show_col_types = FALSE)

    # PSMId format: {Spectrum}_{rank} — strip trailing rank integer
    dat %>%
      mutate(
        Spectrum = normalize_spectrum_id(str_replace(PSMId, "_\\d+$", "")),
        fraction = frac_dir,
        sample   = sample,
        task_id  = task_id,
        fdr      = fdr
      ) %>%
      select(
        sample, task_id, fdr, fraction, Spectrum,
        perc_score   = score,
        perc_qvalue  = `q-value`,
        perc_pep     = posterior_error_prob
      )
  })
}

perc_df <- map_dfr(seq_len(nrow(meta)), function(i) {
  read_fraction_percolator(
    results_dir = meta$dir[i],
    sample      = meta$sample[i],
    task_id     = meta$task_id[i],
    fdr         = meta$fdr[i]
  )
})

# join percolator features into psm_df on Spectrum key
if (nrow(perc_df) > 0 && "Spectrum" %in% names(psm_df)) {
  psm_df <- psm_df %>%
    left_join(
      perc_df,
      by = c("sample", "task_id", "fdr", "fraction", "Spectrum")
    )
}

# summarize psm
psm_fraction_summary <- if (nrow(psm_df) > 0) {
  psm_df %>%
    group_by(sample, task_id, fdr, PeptideSequence, fraction) %>%
    summarise(
      psm_n = n(),
      psm_best_Hyperscore = if ("Hyperscore" %in% names(cur_data()) && !all(is.na(Hyperscore))) max(Hyperscore, na.rm = TRUE) else NA_real_,
      psm_best_Nextscore = if ("Nextscore" %in% names(cur_data()) && !all(is.na(Nextscore))) max(Nextscore, na.rm = TRUE) else NA_real_,
      psm_best_Probability = if ("Probability" %in% names(cur_data()) && !all(is.na(Probability))) max(Probability, na.rm = TRUE) else NA_real_,
      psm_best_SpectralSim = if ("SpectralSim" %in% names(cur_data()) && !all(is.na(SpectralSim))) max(SpectralSim, na.rm = TRUE) else NA_real_,
      psm_best_RTScore = if ("RTScore" %in% names(cur_data()) && !all(is.na(RTScore))) max(RTScore, na.rm = TRUE) else NA_real_,
      psm_best_Expectation = if ("Expectation" %in% names(cur_data()) && !all(is.na(Expectation))) min(Expectation, na.rm = TRUE) else NA_real_,
      psm_best_Intensity = if ("Intensity" %in% names(cur_data()) && !all(is.na(Intensity))) max(Intensity, na.rm = TRUE) else NA_real_,
      perc_best_score  = if ("perc_score"  %in% names(cur_data()) && !all(is.na(perc_score)))  max(perc_score,  na.rm = TRUE) else NA_real_,
      perc_best_qvalue = if ("perc_qvalue" %in% names(cur_data()) && !all(is.na(perc_qvalue))) min(perc_qvalue, na.rm = TRUE) else NA_real_,
      perc_best_pep    = if ("perc_pep"    %in% names(cur_data()) && !all(is.na(perc_pep)))    min(perc_pep,    na.rm = TRUE) else NA_real_,
      .groups = "drop"
    )
} else {
  tibble(
    sample = character(),
    task_id = character(),
    fdr = numeric(),
    PeptideSequence = character(),
    fraction = character(),
    psm_n = integer(),
    psm_best_Hyperscore = numeric(),
    psm_best_Nextscore = numeric(),
    psm_best_Probability = numeric(),
    psm_best_SpectralSim = numeric(),
    psm_best_RTScore = numeric(),
    psm_best_Expectation = numeric(),
    psm_best_Intensity = numeric(),
    perc_best_score    = numeric(),
    perc_best_qvalue   = numeric(),
    perc_best_pep      = numeric()
  )
}

# peptide collapsed psm summary
psm_peptide_summary <- if (nrow(psm_fraction_summary) > 0) {
  psm_fraction_summary %>%
    group_by(sample, task_id, fdr, PeptideSequence) %>%
    summarise(
      psm_n_fractions = n_distinct(fraction),
      psm_total_entries = sum(psm_n, na.rm = TRUE),
      psm_best_Hyperscore = if (!all(is.na(psm_best_Hyperscore))) max(psm_best_Hyperscore, na.rm = TRUE) else NA_real_,
      psm_best_Nextscore = if (!all(is.na(psm_best_Nextscore))) max(psm_best_Nextscore, na.rm = TRUE) else NA_real_,
      psm_best_Probability = if (!all(is.na(psm_best_Probability))) max(psm_best_Probability, na.rm = TRUE) else NA_real_,
      psm_best_SpectralSim = if (!all(is.na(psm_best_SpectralSim))) max(psm_best_SpectralSim, na.rm = TRUE) else NA_real_,
      psm_best_RTScore = if (!all(is.na(psm_best_RTScore))) max(psm_best_RTScore, na.rm = TRUE) else NA_real_,
      psm_best_Expectation = if (!all(is.na(psm_best_Expectation))) min(psm_best_Expectation, na.rm = TRUE) else NA_real_,
      psm_best_Intensity = if (!all(is.na(psm_best_Intensity))) max(psm_best_Intensity, na.rm = TRUE) else NA_real_,
      perc_best_score  = if (!all(is.na(perc_best_score)))  max(perc_best_score,  na.rm = TRUE) else NA_real_,
      perc_best_qvalue = if (!all(is.na(perc_best_qvalue))) min(perc_best_qvalue, na.rm = TRUE) else NA_real_,
      perc_best_pep    = if (!all(is.na(perc_best_pep)))    min(perc_best_pep,    na.rm = TRUE) else NA_real_,
      psm_fraction_list = paste(sort(unique(fraction)), collapse = ";"),
      .groups = "drop"
    )
} else {
  tibble(
    sample = character(),
    task_id = character(),
    fdr = numeric(),
    PeptideSequence = character(),
    psm_n_fractions = integer(),
    psm_total_entries = integer(),
    psm_best_Hyperscore = numeric(),
    psm_best_Nextscore = numeric(),
    psm_best_Probability = numeric(),
    psm_best_SpectralSim = numeric(),
    psm_best_RTScore = numeric(),
    psm_best_Expectation = numeric(),
    psm_best_Intensity = numeric(),
    psm_fraction_list = character(),
    perc_best_score    = numeric(),
    perc_best_qvalue   = numeric(),
    perc_best_pep      = numeric()
  )
}

#============================
# 6) build final comprehensive sheet
#============================
peptide_with_all_stats <- peptide_df %>%
  left_join(
    msstats_joinable,
    by = stats_join_keys,
    suffix = c("", ".msstats")
  ) %>%
  left_join(
    prot_xml_summary,
    by = c("sample", "task_id", "fdr", "PeptideSequence")
  ) %>%
  left_join(
    psm_peptide_summary,
    by = c("sample", "task_id", "fdr", "PeptideSequence")
  ) %>%
  mutate(
    high_protxml_confidence = case_when(
      !is.na(protxml_best_nsp_adjusted_probability) ~ protxml_best_nsp_adjusted_probability >= 0.95,
      !is.na(protxml_best_initial_probability) ~ protxml_best_initial_probability >= 0.95,
      TRUE ~ NA
    )
  ) %>%
  select(c(
      "PeptideSequence",
      "fdr",
      "psm_best_Hyperscore",
      "psm_best_Nextscore",
      "psm_best_Probability",
      "psm_best_SpectralSim",
      "psm_best_RTScore",
      "psm_best_Expectation",
      "psm_best_Intensity",
      "perc_best_score",
      "perc_best_qvalue",
      "perc_best_pep",
      "sample",
      "Protein",
      "Prev AA",
      "Next AA",
      "Protein.Start",
      "Protein.End",
      "Peptide Length",
      "Mapped Genes",
      "Mapped Proteins",
      "psm_n_fractions",
      "psm_total_entries",
      "psm_fraction_list",
      "protxml_best_initial_probability",
      "protxml_best_nsp_adjusted_probability",
      "protxml_best_fpkm_adjusted_probability",
      "protxml_best_weight",
      "protxml_best_group_weight",
      "protxml_any_nondegenerate_evidence",
      "protxml_any_contributing_evidence",
      "protxml_max_n_instances",
      "protxml_max_n_sibling_peptides",
      "protxml_n_entries",
      "high_protxml_confidence",
      "msstats_intensity",
      "task_id",
      "source_file")#,
#    everything()
  )

if (isTRUE(opt$strict_na)) {
  strict_na_cols <- c(
    "PeptideSequence",
    "psm_best_Hyperscore",
    "psm_best_Nextscore",
    "psm_best_SpectralSim",
    "psm_best_RTScore",
    "psm_best_Intensity",
    "perc_best_score",
    "perc_best_qvalue",
    "perc_best_pep"
  )

  validate_required_cols(peptide_with_all_stats, strict_na_cols)
  validate_no_na(
    peptide_with_all_stats,
    strict_na_cols,
    extra_context_cols = c("sample", "task_id")
  )
}

writexl::write_xlsx(peptide_with_all_stats, file.path(paste0(results_dir, "/", patientid, "_peptide_stats_summary.xlsx")))

#============================
# 6) quick checks
#============================

cat("Peptide rows:", nrow(peptide_df), "\n")
cat("MSstats rows:", nrow(msstats), "\n")
cat("protXML rows:", nrow(prot_xml_df), "\n")
cat("Final rows:", nrow(peptide_with_all_stats), "\n")

cat("Root peptide files with missing fdr metadata:\n")
print(peptide_meta %>% filter(is.na(fdr)))

cat("Peptides absent from protXML summary:\n")
print(
  anti_join(
    peptide_df %>% distinct(sample, task_id, fdr, PeptideSequence),
    prot_xml_summary %>% distinct(sample, task_id, fdr, PeptideSequence),
    by = c("sample", "task_id", "fdr", "PeptideSequence")
  )
)

