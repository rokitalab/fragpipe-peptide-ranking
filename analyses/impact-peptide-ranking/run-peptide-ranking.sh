#!/usr/bin/env bash
set -euo pipefail

########################################
# Defaults
########################################
PATIENT_ID=""

########################################
# Usage
########################################
usage() {
  echo "Usage:"
  echo "  $0 --patient_id <PATIENT_ID>"
  echo
  echo "Example:"
  echo "  $0 --patient_id IMPACT002"
  exit 1
}

########################################
# Parse command-line arguments
########################################
while [[ $# -gt 0 ]]; do
  case "$1" in
    --patient_id)
      PATIENT_ID="$2"
      shift 2
      ;;
    -h|--help)
      usage
      ;;
    *)
      echo "Unknown option: $1"
      usage
      ;;
  esac
done

########################################
# Validate arguments
########################################
if [[ -z "${PATIENT_ID}" ]]; then
  echo "ERROR: --patient_id is required"
  usage
fi

########################################
# Config
########################################
ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
INPUT_DIR="$ROOT_DIR/cavatica-local"
R_SCRIPT="$ROOT_DIR/01-fragpipe_peptide_xml_summary.R"
BA_LIST="$ROOT_DIR/config/ba_dirs_apr6.txt"
LOG_DIR="$ROOT_DIR/logs"
mkdir -p "$LOG_DIR"

LOG="${LOG_DIR}/${PATIENT_ID}_fragpipe_peptide_xml_summary.log"

########################################
# Sanity checks
########################################
if [[ ! -d "$INPUT_DIR" ]]; then
  echo "ERROR: INPUT_DIR does not exist: $INPUT_DIR" >&2
  exit 1
fi

if [[ ! -f "$R_SCRIPT" ]]; then
  echo "ERROR: R script not found: $R_SCRIPT" >&2
  exit 1
fi

if [[ ! -f "$BA_LIST" ]]; then
  echo "ERROR: BA directory list not found: $BA_LIST" >&2
  exit 1
fi

########################################
# Run once; R will iterate over ba_dirs_apr6.txt
########################################
echo "Running peptide XML summary for patient: $PATIENT_ID"
echo "Input root: $INPUT_DIR"
echo "BA list: $BA_LIST"
echo "Log: $LOG"

Rscript "$R_SCRIPT" \
  --input_dir "$INPUT_DIR" \
  --patient_id "$PATIENT_ID" \
  --ba_list "$BA_LIST" \
  > "$LOG" 2>&1

echo "Done. See log: $LOG"
