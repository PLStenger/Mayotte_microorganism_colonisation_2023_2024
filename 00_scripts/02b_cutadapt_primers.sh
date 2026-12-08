#!/usr/bin/env bash
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
rc() { echo "$1" | rev | tr 'ACGTRYMKBDHVNacgtrymkbdhvn' 'TGCAYRKMVHDBNtgcayrkmvhdbn'; }

for M in "${MARKERS[@]}"; do
  F=${PRIMER_F[$M]}; R=${PRIMER_R[$M]}
  for B in $(list_batches "$M"); do
    IN=$ORG/$B/$M; OUT=$NOPRIMER/$M/$B; mkdir -p "$OUT"
        if [ -z "$F" ] && [ "$M" = TUFA ]; then
      for R1 in "$IN"/*_R1_001.fastq.gz; do
        R2=${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}; b=$(basename "$R1")
        [ -s "$OUT/$b" ] && continue
        [ -z "$(zcat "$R1" | head -c1)" ] && continue
        cutadapt -j "$THREADS" -a "G{20}" -A "G{20}" -O 20 -m 50 \
          -o "$OUT/$b" -p "$OUT/$(basename "$R2")" "$R1" "$R2" > "$OUT/${b%_R1_001.fastq.gz}.cutadapt.log"
      done
      continue
    fi
    if [ -z "$F" ] || [ -z "$R" ] || [[ " ${NO_CUTADAPT_BATCHES[*]} " == *" $B "* ]]; then
      echo "$M/$B : pas de retrait d'amorces (liens vers les reads d'origine)"
      for f in "$IN"/*.fastq.gz; do ln -sf "$f" "$OUT"/; done; continue
    fi
    for R1 in "$IN"/*_R1_001.fastq.gz; do
      R2=${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}; b=$(basename "$R1")
      [ -s "$OUT/$b" ] && continue
      [ -z "$(zcat "$R1" | head -c1)" ] && { echo "SKIP (vide): $R1"; continue; }
      cutadapt -j "$THREADS" -e 0.1 -O 10 -m 50 --discard-untrimmed \
        -g "^$F" -G "^$R" -a "$(rc "$R")" -A "$(rc "$F")" \
        -o "$OUT/$b" -p "$OUT/$(basename "$R2")" "$R1" "$R2" > "$OUT/${b%_R1_001.fastq.gz}.cutadapt.log"
    done
  done
done
