#!/usr/bin/env bash
# Regroupe 2023 + 2024 dans 01_raw_data_organized/<batch>/<marqueur>/ (liens symboliques, rien n'est copié)
#   batch 2023   = anciennes données (Original_reads)
#   batch 2024_A = Analysis_4833058 (fichiers *-its2 / -v34 / -v4 / -tufa)
#   batch 2024_B = Analysis_4900418 (fichiers sans suffixe)
#   batch 2024_C = Analysis_4900381 (tufA : ré-séquençage 2023 + test macroalgue)
source "$(dirname "$0")/00_config.sh"
type has &>/dev/null || has() { [[ " ${MARKERS[*]} " == *" $1 "* ]]; }
shopt -s nullglob
mkdir -p "$ORG"

# ---- 2023
for M in "${MARKERS[@]}"; do
  [ -n "${DIR2023[$M]}" ] || continue          # marqueur absent en 2023
  SRC=$OLD/01_raw_data/${DIR2023[$M]}/2_Filtered/Original_reads
  DST=$ORG/2023/$M; mkdir -p "$DST"
  for f in "$SRC"/*.fastq.gz; do ln -sf "$f" "$DST"/; done
done

# ---- 2024 run A
for M in "${MARKERS[@]}"; do
  [ -n "${SUFFIX2024[$M]}" ] || continue       # marqueur absent en 2024_A
  DST=$ORG/2024_A/$M; mkdir -p "$DST"
  for f in "$RAW"/Analysis_4833058/*-"${SUFFIX2024[$M]}"_S*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done
  if [ -z "$(ls -A "$DST")" ]; then rmdir "$DST"; echo "INFO: aucun fichier 2024_A pour $M (suffixe ${SUFFIX2024[$M]})"; fi
done

# ---- 2024 run B
if [ -z "$ANALYSIS_4900418_MARKER" ]; then
  echo "ANALYSIS_4900418_MARKER non défini dans 00_config.sh"
elif has "$ANALYSIS_4900418_MARKER"; then
  M=$ANALYSIS_4900418_MARKER; DST=$ORG/2024_B/$M; mkdir -p "$DST"
  for f in "$RAW"/Analysis_4900418/*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done
fi

# ---- 2024 run C : tufA uniquement
if has TUFA; then
  DST=$ORG/2024_C/TUFA; mkdir -p "$DST"
  for f in "$RAW"/Analysis_4900381/*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done
fi

echo "### Résumé (nb de R1 / R2 par batch et marqueur)"
for d in "$ORG"/*/*; do
  echo "$(basename "$(dirname "$d")")/$(basename "$d") : R1=$(ls "$d"/*_R1_001.fastq.gz 2>/dev/null | wc -l) R2=$(ls "$d"/*_R2_001.fastq.gz 2>/dev/null | wc -l)"
done
