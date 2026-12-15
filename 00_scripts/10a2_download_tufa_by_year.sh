#!/usr/bin/env bash
# Télécharge NCBI tufA par année (puis par mois si l'année échoue), puis fusionne.
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
set -o pipefail

R="$DB/references"; cd "$R"
Y_START=2013; Y_END=2026; MAX_TRY=3
REPORT="$R/tufa_download_report.txt"; : > "$REPORT"

count_ncbi() {
  curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term=(tufA%5BALL%5D+NOT+bacteria%5BORGN%5D)+AND+($1:$2%5BPDAT%5D)&rettype=count" \
    | grep -o '<Count>[0-9]*' | grep -o '[0-9]*' | head -1
}

# dl NOM DEBUT FIN -> 0 = ok, 1 = échec, 2 = période vide
dl() {
  local name=$1 d1=$2 d2=$3 t n
  if [ -s "NCBI_TUFA_seqs_$name.qza" ] && [ -s "NCBI_TUFA_tax_$name.qza" ]; then return 0; fi
  n=$(count_ncbi "$d1" "$d2"); sleep 1
  if [ "${n:-x}" = "0" ]; then echo "   $name : 0 enregistrement, ignoré"; return 2; fi
  for t in $(seq 1 $MAX_TRY); do
    echo "   $name ($d1 -> $d2, ${n:-?} enreg.) essai $t/$MAX_TRY"
    if qiime rescript get-ncbi-data \
         --p-query "(tufA[ALL] NOT bacteria[ORGN]) AND ($d1:$d2[PDAT])" \
         --o-sequences "NCBI_TUFA_seqs_$name.qza" --o-taxonomy "NCBI_TUFA_tax_$name.qza"; then
      return 0
    fi
    sleep 60
  done
  return 1
}

for Y in $(seq $Y_START $Y_END); do
  echo "== Année $Y"
  dl "y$Y" "$Y/01/01" "$Y/12/31"; rc=$?
  if [ $rc -eq 1 ]; then
    echo "   Année $Y en échec -> découpage par mois"
    echo "Année $Y : échec, découpée par mois" >> "$REPORT"
    for M in 01 02 03 04 05 06 07 08 09 10 11 12; do
      last=$(date -d "$Y-$M-01 +1 month -1 day" +%Y/%m/%d)
      dl "y${Y}m$M" "$Y/$M/01" "$last"; rcm=$?
      if [ $rcm -eq 1 ]; then echo "MANQUANT : $Y-$M (enregistrement défectueux dans ce mois)" >> "$REPORT"; fi
    done
  fi
done

# Fusion : part1 + (fichier annuel, sinon fichiers mensuels)
SEQS=(); TAXS=()
add() { SEQS+=(--i-data "$1"); TAXS+=(--i-data "$2"); }
add NCBI_TUFA_seqs_part1.qza NCBI_TUFA_tax_part1.qza
for Y in $(seq $Y_START $Y_END); do
  if [ -s "NCBI_TUFA_seqs_y$Y.qza" ]; then
    add "NCBI_TUFA_seqs_y$Y.qza" "NCBI_TUFA_tax_y$Y.qza"
  else
    for f in NCBI_TUFA_seqs_y${Y}m*.qza; do
      [ -s "$f" ] || continue
      add "$f" "${f/seqs/tax}"
    done
  fi
done
qiime feature-table merge-seqs "${SEQS[@]}" --o-merged-data NCBI_TUFA_seqs.qza
qiime feature-table merge-taxa "${TAXS[@]}" --o-merged-data NCBI_TUFA_tax.qza
echo "== Terminé" ; cat "$REPORT"
ls -l NCBI_TUFA_seqs.qza NCBI_TUFA_tax.qza
