#!/usr/bin/env bash
source "$(dirname "$0")/00_config.sh"
for M in "${MARKERS[@]}"; do
  for B in $(list_batches "$M"); do
    IN=$CLEAN/$M/$B; OUT=$QC2/$M/$B; mkdir -p "$OUT"
    conda_activate "$FASTQC_ENV"
    fastqc -t "$THREADS" -o "$OUT" "$IN"/*_paired.fastq.gz
    conda_activate "$MULTIQC_ENV"
    multiqc -f -o "$OUT" "$OUT"
  done
done
