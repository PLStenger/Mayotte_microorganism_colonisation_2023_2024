#!/usr/bin/env bash
# 10b_qiime2_assign_taxonomy_PE.sh
# Assignation taxonomique sur RepSeq (tout), ConRepSeq (filtré contingence) et RarRepSeq (raréfié)
#   16S, 18S23, 18S24 : classify-sklearn (SILVA)
#   ITS23, ITS24      : classify-sklearn (UNITE) + classify-consensus-vsearch (NCBI)
#   TUFA              : classify-consensus-vsearch (NCBI tufA)
# Relançable : une taxonomie déjà produite n'est pas recalculée ; les étapes impossibles
# (fichier absent) sont signalées par un WARN et ignorées sans arrêter le script.

source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
R="$DB/references"

run() { "$@" || echo "WARN commande en échec (non bloquant): $*" >&2; }

# sk <classifieur> <RepSeq|ConRepSeq|RarRepSeq> <sous-dossier taxonomy/>
sk() {
  local CLS=$1 S=$2 OUTD=$3
  if [ ! -s "$CLS" ]; then echo "WARN classifieur absent ($CLS) -> taxonomy/$OUTD/taxonomy_$S ignoré" >&2; return 0; fi
  if [ ! -s "core/$S.qza" ]; then echo "WARN core/$S.qza absent -> taxonomy/$OUTD/taxonomy_$S ignoré" >&2; return 0; fi
  mkdir -p "taxonomy/$OUTD"
  if [ -s "taxonomy/$OUTD/taxonomy_$S.qza" ]; then echo "OK déjà fait : taxonomy/$OUTD/taxonomy_$S.qza"; return 0; fi
  run qiime feature-classifier classify-sklearn --i-classifier "$CLS" --i-reads "core/$S.qza" \
      --p-n-jobs "$THREADS" --o-classification "taxonomy/$OUTD/taxonomy_$S.qza"
}

# vs <ITS|TUFA> <RepSeq|ConRepSeq|RarRepSeq> <sous-dossier taxonomy/>
vs() {
  local REF=$1 S=$2 OUTD=$3
  if [ ! -s "$R/NCBI_${REF}_seqs.qza" ] || [ ! -s "$R/NCBI_${REF}_tax.qza" ]; then
    echo "WARN référence NCBI_${REF} absente (lancer 10a) -> taxonomy/$OUTD/taxonomy_$S ignoré" >&2; return 0
  fi
  if [ ! -s "core/$S.qza" ]; then echo "WARN core/$S.qza absent -> taxonomy/$OUTD/taxonomy_$S ignoré" >&2; return 0; fi
  mkdir -p "taxonomy/$OUTD"
  if [ -s "taxonomy/$OUTD/taxonomy_$S.qza" ]; then echo "OK déjà fait : taxonomy/$OUTD/taxonomy_$S.qza"; return 0; fi
  run qiime feature-classifier classify-consensus-vsearch --i-query "core/$S.qza" \
      --i-reference-reads "$R/NCBI_${REF}_seqs.qza" --i-reference-taxonomy "$R/NCBI_${REF}_tax.qza" \
      --p-perc-identity 0.77 --p-query-cov 0.3 --p-top-hits-only --p-maxaccepts 1 --p-strand both \
      --p-unassignable-label Unassigned --p-threads "$THREADS" \
      --o-classification "taxonomy/$OUTD/taxonomy_$S.qza" \
      --o-search-results "taxonomy/$OUTD/search_results_$S.qza"
}

# post <sous-dossier taxonomy/> <marqueur (métadonnées)>
post() {
  local OUTD=$1 MM=$2 SEQ TAB TX META
  META="$DB/sample-metadata_$MM.tsv"
  for P in "RepSeq Table" "ConRepSeq ConTable" "RarRepSeq RarTable"; do
    read -r SEQ TAB <<< "$P"
    TX="taxonomy/$OUTD/taxonomy_$SEQ.qza"
    if [ ! -s "$TX" ]; then echo "WARN $TX absent -> visualisations ignorées" >&2; continue; fi
    run qiime metadata tabulate --m-input-file "$TX" --o-visualization "taxonomy/$OUTD/taxonomy_$SEQ.qzv"
    if [ -s "core/$TAB.qza" ] && [ -s "$META" ]; then
      run qiime taxa barplot --i-table "core/$TAB.qza" --i-taxonomy "$TX" \
          --m-metadata-file "$META" --o-visualization "taxonomy/$OUTD/taxa-bar-plots_$SEQ.qzv"
    else
      echo "WARN core/$TAB.qza ou $META absent -> barplot $OUTD/$SEQ ignoré" >&2
    fi
    rm -rf "export/taxonomy/$OUTD/taxonomy_$SEQ" "export/taxonomy/$OUTD/taxonomy_${SEQ}_visual" "export/taxonomy/$OUTD/taxa-bar-plots_$SEQ"
    run qiime tools export --input-path "$TX" --output-path "export/taxonomy/$OUTD/taxonomy_$SEQ"
    [ -s "taxonomy/$OUTD/taxonomy_$SEQ.qzv" ] && \
      run qiime tools export --input-path "taxonomy/$OUTD/taxonomy_$SEQ.qzv" --output-path "export/taxonomy/$OUTD/taxonomy_${SEQ}_visual"
    [ -s "taxonomy/$OUTD/taxa-bar-plots_$SEQ.qzv" ] && \
      run qiime tools export --input-path "taxonomy/$OUTD/taxa-bar-plots_$SEQ.qzv" --output-path "export/taxonomy/$OUTD/taxa-bar-plots_$SEQ"
  done
}

for M in "${MARKERS[@]}"; do
  echo "=================== Marqueur $M ==================="
  cd "$QIIME/$M" || { echo "WARN dossier $QIIME/$M absent -> $M ignoré" >&2; continue; }
  mkdir -p taxonomy export/taxonomy
  case $M in
    16S)
      for S in RepSeq ConRepSeq RarRepSeq; do sk "$R/Classifier_16S.qza" $S 16S; done
      post 16S 16S ;;
    ITS23|ITS24)
      for S in RepSeq ConRepSeq RarRepSeq; do
        sk "$R/Classifier_ITS_UNITE.qza" $S ${M}_UNITE
        vs ITS $S ${M}_NCBI
      done
      post ${M}_UNITE $M
      post ${M}_NCBI $M ;;
    18S23|18S24)
      for S in RepSeq ConRepSeq RarRepSeq; do sk "$R/Classifier_$M.qza" $S $M; done
      post $M $M ;;
    TUFA)
      for S in RepSeq ConRepSeq RarRepSeq; do vs TUFA $S TUFA; done
      post TUFA TUFA ;;
  esac
done
echo "== 10b terminé"
