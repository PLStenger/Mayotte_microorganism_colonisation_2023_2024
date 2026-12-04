#!/usr/bin/env bash
# Assignation taxonomique sur RepSeq (tout), ConRepSeq (filtré contingence) et RarRepSeq (raréfié)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
R=$DB/references

sk()  { qiime feature-classifier classify-sklearn --i-classifier "$1" --i-reads core/$2.qza --p-n-jobs "$THREADS" --o-classification "taxonomy/$3/taxonomy_$2.qza"; }
vs()  { qiime feature-classifier classify-consensus-vsearch --i-query core/$2.qza --i-reference-reads "$R/NCBI_$1_seqs.qza" --i-reference-taxonomy "$R/NCBI_$1_tax.qza" \
          --p-perc-identity 0.77 --p-query-cov 0.3 --p-top-hits-only --p-maxaccepts 1 --p-strand both --p-unassignable-label Unassigned \
          --p-threads "$THREADS" --o-classification "taxonomy/$3/taxonomy_$2.qza"; }
post() {  # $1 = dossier de sortie (taxonomy/<$1>) ; $2 = marqueur (métadonnées)
  local OUTD=$1 MM=$2 SEQ TAB
  for P in "RepSeq Table" "ConRepSeq ConTable" "RarRepSeq RarTable"; do
    read -r SEQ TAB <<< "$P"
    qiime metadata tabulate --m-input-file taxonomy/$OUTD/taxonomy_$SEQ.qza --o-visualization taxonomy/$OUTD/taxonomy_$SEQ.qzv
    qiime taxa barplot --i-table core/$TAB.qza --i-taxonomy taxonomy/$OUTD/taxonomy_$SEQ.qza \
      --m-metadata-file "$DB/sample-metadata_$MM.tsv" --o-visualization taxonomy/$OUTD/taxa-bar-plots_$SEQ.qzv
    qiime tools export --input-path taxonomy/$OUTD/taxonomy_$SEQ.qza --output-path export/taxonomy/$OUTD/taxonomy_$SEQ
    qiime tools export --input-path taxonomy/$OUTD/taxonomy_$SEQ.qzv --output-path export/taxonomy/$OUTD/taxonomy_${SEQ}_visual
    qiime tools export --input-path taxonomy/$OUTD/taxa-bar-plots_$SEQ.qzv --output-path export/taxonomy/$OUTD/taxa-bar-plots_$SEQ
  done
}

for M in "${MARKERS[@]}"; do
  cd "$QIIME/$M"; mkdir -p taxonomy export/taxonomy
  case $M in
    16S) mkdir -p taxonomy/16S; for S in RepSeq ConRepSeq RarRepSeq; do sk "$R/Classifier_16S.qza" $S 16S; done; post 16S 16S ;;
    18S) mkdir -p taxonomy/18S; for S in RepSeq ConRepSeq RarRepSeq; do sk "$R/Classifier_18S.qza" $S 18S; done; post 18S 18S ;;
    ITS) mkdir -p taxonomy/ITS_UNITE taxonomy/ITS_NCBI
         for S in RepSeq ConRepSeq RarRepSeq; do sk "$R/Classifier_ITS_UNITE.qza" $S ITS_UNITE; vs ITS $S ITS_NCBI; done
         post ITS_UNITE ITS; post ITS_NCBI ITS ;;
    TUFA) mkdir -p taxonomy/TUFA; for S in RepSeq ConRepSeq RarRepSeq; do vs TUFA $S TUFA; done; post TUFA TUFA ;;
  esac
done
