#!/usr/bin/env bash
#
# torsten.mlst.typer.sh
#
# Usage:
#   ./torsten.mlst.typer.sh --contigs-file /path/to/.../contigs.fa --outdir /path/to/out
#
# Main command
# ./mlst /path/to/Isolate_rundate_test/contigs.fa
#

set -euo pipefail

# Load mlst module (simple, unconditional)
module load mlst/2.23.0

print_usage() {
  cat <<EOF
Usage: $0 (--contigs-file <file>  --outdir <dir>

Options:
  --contigs-file    Path to a specific contigs.fa (preferred if provided)
  --outdir, -o      Output directory (required)
  --help, -h        Show this message
EOF
}

# Defaults
CONTIGS_FILE=""
OUTDIR=""

# Parse args
while [[ $# -gt 0 ]]; do
  case "$1" in
    --contigs-file) CONTIGS_FILE="$2"; shift 2;;
    --outdir|-o) OUTDIR="$2"; shift 2;;
    --help|-h) print_usage; exit 0;;
    *) echo "Unknown option: $1"; print_usage; exit 1;;
  esac
done

#if user didn't supply an output directory
if [[ -z "$OUTDIR" ]]; then
  echo "ERROR: --outdir is required"
  print_usage
  exit 1
fi

mkdir -p "$OUTDIR"

# Determine contigs file to use
if [[ -n "$CONTIGS_FILE" ]]; then
  TARGET="$CONTIGS_FILE"
else
  echo "ERROR: --contigs-file must be provided"
  print_usage
  exit 1
fi

#If the contigs file isn't present
if [[ ! -f "$TARGET" ]]; then
  echo "Contigs file not found: $TARGET"
  echo "Creating skipped.txt in $OUTDIR"
  echo "Contigs file not found: $TARGET" > "$OUTDIR/skipped.txt"
  exit 0
fi

##Naming Work
# Create output filename derived from the contigs basename:
# - take basename of TARGET (e.g., PC3486_20260323_S46.trimmed_shovill_outdir.contigs.fa)
# - if it contains ".trimmed" keep the prefix before that and append ".trimmed.mlst.tsv"
# - else fallback to basename before first dot + ".mlst.tsv"
# Create output filename derived from the contigs basename or parent dir:
fname=$(basename "$TARGET")

if [[ "$fname" == contigs* ]]; then
  # use parent dir name, but strip any ".trimmed" and following text if present
  parent=$(basename "$(dirname "$TARGET")")
  if [[ "$parent" == *".trimmed"* ]]; then
    isolate=${parent%%.trimmed*}
  else
    isolate=$parent
  fi
else
  # If filename contains ".trimmed" use text before that
  if [[ "$fname" == *".trimmed"* ]]; then
    isolate=${fname%%.trimmed*}
  else
    # fallback: use text before first dot
    isolate=${fname%%.*}
  fi
fi

outname="${isolate}_torsten.mlst.tsv"
OUTFILE="$OUTDIR/$outname"

# Save mlst command used, will also record parameters
#takes the combined output produced by the grouped block containing parameters & and pipes it into tee,
#to write and save a copy of the parameters used in Isolate_Rundate_S#_torsten_parameters.txt
PARAM_FILE="$OUTDIR/${isolate}_torsten_parameters.txt"
echo "Command to run: mlst $TARGET" > "$PARAM_FILE"
#mlst 2>&1 | tee -a "$PARAM_FILE"

##Run mlst and capture outputs, testing its exit status
#redirects outputs to OUTDIR and OUTFILE

OUTFILE="$OUTDIR/$outname"
echo "Running: mlst $TARGET"
if mlst "$TARGET" > "$OUTFILE" 2> "$OUTFILE.err"; then
  echo "mlst completed. Output: $OUTFILE"
  if [[ -s "$OUTFILE.err" ]]; then
    echo "Warnings/errors saved to: $OUTFILE.err"
  else
    rm -f "$OUTFILE.err"
  fi
else
  echo "ERROR: mlst failed. See $OUTFILE.err"
  exit 1
fi
