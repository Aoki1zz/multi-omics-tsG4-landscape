#!/bin/bash
# narrowPeak_clean_filter_fc4.sh
# Step 1: remove ENCODE blacklist regions (bedtools subtract)
# Step 2: keep only peaks with fold enrichment > 4 (column 7)

BLACKLIST="/home/dingyw/G4P/fastq/hg38-blacklist.v2.bed"
OUTPUT_DIR="/home/dingyw/G4P/tissue_peak/breast_cancer/filtered_fc4_noblacklist_narrowPeak"

command -v bedtools &>/dev/null || { echo "Error: bedtools is not installed"; exit 1; }
[ -f "$BLACKLIST" ] || { echo "Error: blacklist file $BLACKLIST not found"; exit 1; }
mkdir -p "$OUTPUT_DIR"

shopt -s nullglob
FILES=(*.narrowPeak)
[ ${#FILES[@]} -eq 0 ] && { echo "No .narrowPeak files found in $(pwd)"; exit 1; }

for FILE in "${FILES[@]}"; do
    OUT="$OUTPUT_DIR/$FILE"
    echo "Processing: $FILE"

    # subtract blacklist, then filter fold enrichment (col 7) > 4
    bedtools subtract -a "$FILE" -b "$BLACKLIST" \
        | awk '$7 > 4' > "$OUT" \
        && echo "  Created: $OUT (input=$(wc -l < "$FILE") lines, output=$(wc -l < "$OUT") lines)" \
        || echo "  Error processing $FILE"
done
