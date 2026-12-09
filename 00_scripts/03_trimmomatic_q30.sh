#!/usr/bin/env bash
# Trimmomatic PE : mêmes paramètres qu'en 2023 (ILLUMINACLIP:2:30:10 LEADING:30 TRAILING:30 SLIDINGWINDOW:26:30 MINLEN:150)
# Correction par rapport à 2023 : les sorties s'appellent *_R1_001_paired.fastq.gz (plus de double ".gz.gz")
source "$(dirname "$0")/00_config.sh"
ADAPTERFILE=$OLD/99_softwares/adapters_sequences.fasta
[ -f "$SOFT/adapters_sequences.fasta" ] && ADAPTERFILE=$SOFT/adapters_sequences.fasta
conda_activate "$TRIMMOMATIC_ENV"

for M in "${MARKERS[@]}"; do
  for B in $(list_batches "$M"); do
    IN=$NOPRIMER/$M/$B; OUT=$CLEAN/$M/$B; mkdir -p "$OUT"
    for R1 in "$IN"/*_R1_001.fastq.gz; do
      R2=${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}
      b=$(basename "$R1")
      P1=$OUT/${b/_R1_001.fastq.gz/_R1_001_paired.fastq.gz};   U1=$OUT/${b/_R1_001.fastq.gz/_R1_001_unpaired.fastq.gz}
      b2=$(basename "$R2")
      P2=$OUT/${b2/_R2_001.fastq.gz/_R2_001_paired.fastq.gz};  U2=$OUT/${b2/_R2_001.fastq.gz/_R2_001_unpaired.fastq.gz}
      [ -s "$P1" ] && [ -s "$P2" ] && continue      # déjà fait
      trimmomatic PE -Xmx60G -threads "$THREADS" -phred33 "$R1" "$R2" "$P1" "$U1" "$P2" "$U2" \
        ILLUMINACLIP:"$ADAPTERFILE":2:30:10 LEADING:30 TRAILING:30 SLIDINGWINDOW:26:30 MINLEN:150
    done
  done
done
