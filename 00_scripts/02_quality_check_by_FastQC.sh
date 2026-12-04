#!/usr/bin/env bash
# FastQC + MultiQC sur les reads bruts (par marqueur et par batch)
source "$(dirname "$0")/00_config.sh"
for M in "${MARKERS[@]}"; do
  for B in $(list_batches "$M"); do
    IN=$ORG/$B/$M; OUT=$QC1/$M/$B; mkdir -p "$OUT"
    conda_activate "$FASTQC_ENV"
    fastqc -t "$THREADS" -o "$OUT" "$IN"/*.fastq.gz
    conda_activate "$MULTIQC_ENV"
    multiqc -f -o "$OUT" "$OUT"
  done
done
