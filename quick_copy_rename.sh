#!/usr/bin/env bash
# quick_copy_rename.sh
# Copy and rename locus FASTA files in the specified directory.
# Usage:
#   ./copy_rename_cdiphtheriae.sh
# The script is set to operate on:
# /path/to/mlstdb/pubmlst/cdiphtheriae/test_MLST

set -euo pipefail

TARGET_DIR="/path/to/cd-MLST/mlstdb/pubmlst/cdiphtheriae/test_MLST"

declare -A files=(
  ["atpA.tfa"]="corynebacterium_atpA.tfa"
  ["dnaE.tfa"]="corynebacterium_dnaE.tfa"
  ["dnaK.tfa"]="corynebacterium_dnaK.tfa"
  ["fusA.tfa"]="corynebacterium_fusA.tfa"
  ["leuA.tfa"]="corynebacterium_leuA.tfa"
  ["odhA.tfa"]="corynebacterium_odhA.tfa"
  ["rpoB.tfa"]="corynebacterium_rpoB.tfa"
)

if [[ ! -d "$TARGET_DIR" ]]; then
  echo "Error: target directory does not exist: $TARGET_DIR" >&2
  exit 1
fi

echo "Working in: $TARGET_DIR"
cd "$TARGET_DIR"

for src in "${!files[@]}"; do
  dest="${files[$src]}"

  if [[ ! -f "$src" ]]; then
    echo "Warning: source file not found, skipping: $src" >&2
    continue
  fi

  if [[ -e "$dest" ]]; then
    echo "Warning: destination already exists, skipping: $dest" >&2
    continue
  fi

  cp -v -- "$src" "$dest"
done

echo "Done."
