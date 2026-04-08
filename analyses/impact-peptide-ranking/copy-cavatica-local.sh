#!/usr/bin/env bash
set -uo pipefail

# Usage:
#   bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact002 cavatica-local-impact002 config/ba_dirs_impact002.txt
#   bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact005 cavatica-local-impact005 config/ba_dirs_impact005.txt
#
# Assumes:
#   ./cavatica/projects/<project_path>/...
#   ./config/ba_dirs.txt
# Copies into:
#   ./cavatica-local/

PROJECT_PATH="${1:?Provide project path like childrens-bti/rood-impact-harmonization-impact002}"
DEST_DIR_ARG="${2:-cavatica-local}"
CFG_FILE_ARG="${3:-config/ba_dirs_impact002.txt}"

ROOT="$(pwd)"
CAVATICA_ROOT="$ROOT/../impact-peptide-ranking/cavatica"
SRC_ROOT="$CAVATICA_ROOT/projects/$PROJECT_PATH"

if [[ "$DEST_DIR_ARG" = /* ]]; then
  DEST_ROOT="$DEST_DIR_ARG"
else
  DEST_ROOT="$ROOT/$DEST_DIR_ARG"
fi

if [[ "$CFG_FILE_ARG" = /* ]]; then
  CFG_FILE="$CFG_FILE_ARG"
else
  CFG_FILE="$ROOT/$CFG_FILE_ARG"
fi

LOG_FILE="$DEST_ROOT/copy-cavatica-local.log"

if [[ ! -d "$SRC_ROOT" ]]; then
  echo "ERROR: project path not found: $SRC_ROOT" >&2
  exit 1
fi

if [[ ! -f "$CFG_FILE" ]]; then
  echo "ERROR: config file not found: $CFG_FILE" >&2
  exit 1
fi

mkdir -p "$DEST_ROOT"
: > "$LOG_FILE"

echo "Working dir  : $ROOT" | tee -a "$LOG_FILE"
echo "Source root  : $SRC_ROOT" | tee -a "$LOG_FILE"
echo "Dest root    : $DEST_ROOT" | tee -a "$LOG_FILE"
echo "Config file  : $CFG_FILE" | tee -a "$LOG_FILE"
echo | tee -a "$LOG_FILE"

# Read all lines first; strip CR from Windows line endings
mapfile -t BA_DIRS < <(sed 's/\r$//' "$CFG_FILE" | sed '/^[[:space:]]*#/d; /^[[:space:]]*$/d')

copied_dirs=0
copied_tsvs=0
failed=0

for raw_line in "${BA_DIRS[@]}"; do
  line="$(echo "$raw_line" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//')"
  [[ -z "$line" ]] && continue

  dir_name="$(basename "$line")"
  prefix="${dir_name%_results}"
  peptide_name="${prefix}_combined_peptide_control_filtered.tsv"

  echo "Processing: $dir_name" | tee -a "$LOG_FILE"

  # Copy results directory: direct path first (fast on mounted FS), fallback to find.
  if [[ -d "$SRC_ROOT/$dir_name" ]]; then
    src_dir="$SRC_ROOT/$dir_name"
  else
    src_dir="$(find "$SRC_ROOT" -type d -name "$dir_name" 2>/dev/null | head -n 1)"
  fi
  if [[ -z "${src_dir:-}" ]]; then
    echo "  WARNING: results dir not found: $dir_name" | tee -a "$LOG_FILE"
    failed=$((failed + 1))
  else
    dest_dir="$DEST_ROOT/$dir_name"
    mkdir -p "$dest_dir"
    if cp -a "$src_dir/." "$dest_dir/" >> "$LOG_FILE" 2>&1; then
      echo "  Copied dir: $src_dir -> $dest_dir" | tee -a "$LOG_FILE"
      copied_dirs=$((copied_dirs + 1))
    else
      echo "  ERROR copying dir: $src_dir" | tee -a "$LOG_FILE"
      failed=$((failed + 1))
    fi
  fi

  # Copy peptide TSV: direct path first, fallback to find.
  if [[ -f "$SRC_ROOT/$peptide_name" ]]; then
    src_tsv="$SRC_ROOT/$peptide_name"
  else
    src_tsv="$(find "$SRC_ROOT" -type f -name "$peptide_name" 2>/dev/null | head -n 1)"
  fi
  if [[ -z "${src_tsv:-}" ]]; then
    echo "  WARNING: peptide TSV not found: $peptide_name" | tee -a "$LOG_FILE"
    failed=$((failed + 1))
  else
    dest_tsv="$DEST_ROOT/$peptide_name"
    if cp -a "$src_tsv" "$dest_tsv" >> "$LOG_FILE" 2>&1; then
      echo "  Copied TSV: $src_tsv -> $dest_tsv" | tee -a "$LOG_FILE"
      copied_tsvs=$((copied_tsvs + 1))
    else
      echo "  ERROR copying TSV: $src_tsv" | tee -a "$LOG_FILE"
      failed=$((failed + 1))
    fi
  fi

  echo | tee -a "$LOG_FILE"
done

echo "Finished." | tee -a "$LOG_FILE"
echo "Copied dirs: $copied_dirs" | tee -a "$LOG_FILE"
echo "Copied TSVs: $copied_tsvs" | tee -a "$LOG_FILE"
echo "Warnings/errors: $failed" | tee -a "$LOG_FILE"
echo "Log: $LOG_FILE" | tee -a "$LOG_FILE"

