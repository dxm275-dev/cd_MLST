#!/usr/bin/env bash
#pipeline failsafe
set -euo pipefail

# Help/usage text (static program name "shovill")
print_usage() {
  cat <<EOF
Usage: shovil_assembly_shorted_r1-r2.sh --outdir TARGET_BASE_OUTDIR --r1 R1_FASTQ.gz --r2 R2_FASTQ.gz --cpus NSLOTS

  --outdir         -o  Base directory where per-sample shovill outdirs, skipped.txt and logs will be created.
  --r1                 Path to R1 FASTQ (trimmed). R1 file should be explicitly declared.
  --r2                 Path to R2 FASTQ (trimmed). R2 file should be explicitly declared.
  --cpus                Number of CPUs to pass to shovill (--cpus).
  --help           -h  Show this message and exit.

Example:
  shovil_assembly_shorted_r1-r2.sh --outdir /data/assemblies --r1 /data/fastq/sample.1.fastq.gz --r2 /data/fastq/sample.2.fastq.gz --cpus 8
EOF
}

# --------------------------
# Parse command-line options
# --------------------------
OUT=""; R1=""; R2=""; NSLOTS=""
while [[ $# -gt 0 ]]; do
  case $1 in
    --outdir|-o) OUT="$2"; shift 2;;
    --r1) R1="$2"; shift 2;;
    --r2) R2="$2"; shift 2;;
    --cpus) NSLOTS="$2"; shift 2;;
    --help|-h) print_usage; exit 0;;
    *) echo "Unknown: $1" >&2; print_usage; exit 1;;
  esac
done
[[ -z "$OUT" || -z "$R1" || -z "$R2" || -z "$NSLOTS" ]] && { print_usage; exit 1; }

# --------------------------
# Ensure shovill is available in PATH
# --------------------------
if ! which shovill >/dev/null 2>&1; then
  echo "ERROR: shovill not found in PATH. Please activate the environment that provides shovill." >&2
  exit 1
fi

# --------------------------
# Prepare output and skip log
# --------------------------
OUT="${OUT%/}"; mkdir -p "$OUT"
SKIPPED_FILE="${OUT}/skipped.txt"
touch  "${SKIPPED_FILE}"

# --------------------------
# Validate R1 & R2 Fastq.gz  inputs (record and skip if missing)
# --------------------------
if [[ ! -f "$R1" ]]; then
  echo "$(date '+%Y-%m-%dT%H:%M:%S%z')    R1_MISSING    ${R1}" >> "${SKIPPED_FILE}"
  echo "R1 not found: $R1 -- skipping (recorded in ${SKIPPED_FILE})" >&2
  exit 0
fi
if [[ ! -f "$R2" ]]; then
  echo "$(date '+%Y-%m-%dT%H:%M:%S%z')    R2_MISSING    ${R2}" >> "${SKIPPED_FILE}"
  echo "R2 not found: $R2 -- skipping (recorded in ${SKIPPED_FILE})" >&2
  exit 0
fi

# --------------------------
# Derive sample name from R1 filename
# --------------------------
fname="$(basename "$R1")"
sample="${fname%.1.fastq.gz}"
sample="${sample%.R1.fastq.gz}"
sample="${sample%.fastq.gz}"

# --------------------------
# Create per-sample outdir and run shovill
# --------------------------
outdir="$OUT/${sample}_shovill_outdir"; mkdir -p "$outdir"
echo "Running: shovill --outdir $outdir --R1 $R1 --R2 $R2 --force  --cpus $NSLOTS"
shovill --outdir "$outdir" --R1 "$R1" --R2 "$R2" --force  --cpus "$NSLOTS"
echo "Done: $sample -> $outdir"
