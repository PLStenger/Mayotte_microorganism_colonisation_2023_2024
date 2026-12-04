#!/usr/bin/env bash
# Regroupe 2023 + 2024 dans 01_raw_data_organized/<batch>/<marqueur>/ (liens symboliques, rien n'est copié)
#   batch 2023   = anciennes données (Original_reads)
#   batch 2024_A = Analysis_4833058 (fichiers *-its2 / -v34 / -v4 / -tufa)
#   batch 2024_B = Analysis_4900418 (fichiers sans suffixe)
# Chaque batch (= run de séquençage) est débruité séparément (modèle d'erreur DADA2 propre à chaque run), puis les tables sont fusionnées.
source "$(dirname "$0")/00_config.sh"
shopt -s nullglob
mkdir -p "$ORG"

# ---- 2023
for M in "${MARKERS[@]}"; do
  SRC=$OLD/01_raw_data/${DIR2023[$M]}/2_Filtered/Original_reads
  DST=$ORG/2023/$M; mkdir -p "$DST"
  for f in "$SRC"/*.fastq.gz; do ln -sf "$f" "$DST"/; done
done

# ---- 2024 run A
for M in "${MARKERS[@]}"; do
  DST=$ORG/2024_A/$M; mkdir -p "$DST"
  for f in "$RAW"/Analysis_4833058/*-"${SUFFIX2024[$M]}"_S*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done
  [ -z "$(ls -A "$DST")" ] && rmdir "$DST" && echo "INFO: aucun fichier 2024_A pour $M (suffixe ${SUFFIX2024[$M]})"
done

# ---- 2024 run B
if [ -z "$ANALYSIS_4900418_MARKER" ]; then
  echo "================================================================"
  echo "ANALYSIS_4900418_MARKER non défini dans 00_config.sh."
  echo "Longueur de la 1ère lecture R1 de quelques fichiers (pour identifier le marqueur) :"
  for f in $(ls "$RAW"/Analysis_4900418/*_R1_001.fastq.gz | head -3); do
    echo "$(basename "$f") : $(zcat "$f" | sed -n 2p | awk '{print length($0)}') pb"
  done
  echo "Comparez avec les marqueurs (ex : grep des amorces), puis renseignez la variable et relancez."
  echo "================================================================"
else
  M=$ANALYSIS_4900418_MARKER; DST=$ORG/2024_B/$M; mkdir -p "$DST"
  for f in "$RAW"/Analysis_4900418/*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done
fi

# ---- 2024 run C : tufA uniquement
DST=$ORG/2024_C/TUFA; mkdir -p "$DST"
for f in "$RAW"/Analysis_4900381/*_R[12]_001.fastq.gz; do ln -sf "$f" "$DST"/; done

echo "### Résumé (nb de R1 / R2 par batch et marqueur)"
for d in "$ORG"/*/*; do
  echo "$(basename "$(dirname "$d")")/$(basename "$d") : R1=$(ls "$d"/*_R1_001.fastq.gz 2>/dev/null | wc -l) R2=$(ls "$d"/*_R2_001.fastq.gz 2>/dev/null | wc -l)"
done
