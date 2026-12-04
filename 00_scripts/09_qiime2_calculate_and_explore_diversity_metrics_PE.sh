#!/usr/bin/env bash
# Métriques de diversité (mêmes métriques/tests qu'en 2023) + comparaison 2023 vs 2024 (colonne Year)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
COLS=(Acronyme Year)       # colonnes de métadonnées testées en beta-group-significance

for M in "${MARKERS[@]}"; do
  if [ "${DEPTH[$M]}" -le 0 ]; then echo "ERREUR: DEPTH[$M] non défini dans 00_config.sh (voir étape 08)"; continue; fi
  META=$DB/sample-metadata_$M.tsv
  cd "$QIIME/$M"; mkdir -p pcoa export/pcoa visual export/visual

  qiime diversity core-metrics-phylogenetic --i-phylogeny tree/rooted-tree.qza --i-table core/Table.qza \
    --p-sampling-depth "${DEPTH[$M]}" --m-metadata-file "$META" \
    --o-rarefied-table core/RarTable.qza \
    --o-observed-features-vector core/Vector-observed_asv.qza --o-shannon-vector core/Vector-shannon.qza \
    --o-evenness-vector core/Vector-evenness.qza --o-faith-pd-vector core/Vector-faith_pd.qza \
    --o-jaccard-distance-matrix core/Matrix-jaccard.qza --o-bray-curtis-distance-matrix core/Matrix-braycurtis.qza \
    --o-unweighted-unifrac-distance-matrix core/Matrix-unweighted_unifrac.qza --o-weighted-unifrac-distance-matrix core/Matrix-weighted_unifrac.qza \
    --o-jaccard-pcoa-results pcoa/PCoA-jaccard.qza --o-bray-curtis-pcoa-results pcoa/PCoA-braycurtis.qza \
    --o-unweighted-unifrac-pcoa-results pcoa/PCoA-unweighted_unifrac.qza --o-weighted-unifrac-pcoa-results pcoa/PCoA-weighted_unifrac.qza \
    --o-jaccard-emperor visual/Emperor-jaccard.qzv --o-bray-curtis-emperor visual/Emperor-braycurtis.qzv \
    --o-unweighted-unifrac-emperor visual/Emperor-unweighted_unifrac.qzv --o-weighted-unifrac-emperor visual/Emperor-weighted_unifrac.qzv

  qiime feature-table filter-seqs --i-data core/RepSeq.qza --i-table core/RarTable.qza --o-filtered-data core/RarRepSeq.qza
  qiime feature-table tabulate-seqs --i-data core/RarRepSeq.qza --o-visualization core/RarRepSeq.qzv
  qiime feature-table summarize --i-table core/RarTable.qza --m-sample-metadata-file "$META" --o-visualization core/RarTable.qzv

  # ---- alpha
  for V in faith_pd evenness shannon; do
    try qiime diversity alpha-group-significance --i-alpha-diversity core/Vector-$V.qza --m-metadata-file "$META" --o-visualization visual/AlphaSignification-$V.qzv
  done
  for MET in simpson simpson_e fisher_alpha pielou_e chao1 chao1_ci; do
    try qiime diversity alpha --i-table core/RarTable.qza --p-metric $MET --o-alpha-diversity core/Vector-$MET.qza
    try qiime diversity alpha-group-significance --i-alpha-diversity core/Vector-$MET.qza --m-metadata-file "$META" --o-visualization visual/AlphaSignification-$MET.qzv
    try qiime diversity alpha-correlation --i-alpha-diversity core/Vector-$MET.qza --m-metadata-file "$META" --p-method spearman --o-visualization visual/AlphaCorrelation-$MET.qzv
  done

  # ---- beta
  for MET in jaccard braycurtis; do
    try qiime diversity beta --i-table core/RarTable.qza --p-metric $MET --o-distance-matrix core/Matrix-$MET.qza
    try qiime diversity pcoa --i-distance-matrix core/Matrix-$MET.qza --o-pcoa pcoa/PCoA-$MET.qza
    for C in "${COLS[@]}"; do
      try qiime diversity beta-group-significance --i-distance-matrix core/Matrix-$MET.qza --m-metadata-file "$META" \
        --m-metadata-column $C --p-method permanova --p-pairwise --p-permutations 9999 --o-visualization visual/BetaSignification-$MET-$C.qzv
    done
  done
  for C in "${COLS[@]}"; do
    try qiime diversity beta-group-significance --i-distance-matrix core/Matrix-unweighted_unifrac.qza --m-metadata-file "$META" \
      --m-metadata-column $C --p-pairwise --o-visualization visual/unweighted_unifrac-$C-significance.qzv
    try qiime emperor plot --i-pcoa pcoa/PCoA-unweighted_unifrac.qza --m-metadata-file "$META" --p-custom-axes $C --o-visualization visual/Emperor-unweighted_unifrac-$C.qzv
    try qiime emperor plot --i-pcoa pcoa/PCoA-braycurtis.qza --m-metadata-file "$META" --p-custom-axes $C --o-visualization visual/Emperor-braycurtis-$C.qzv
  done

  # ---- exports
  for f in core/*.qza pcoa/*.qza; do try qiime tools export --input-path "$f" --output-path "export/$(dirname "$f")/$(basename "$f" .qza)"; done
  for f in visual/*.qzv core/RarTable.qzv core/RarRepSeq.qzv; do try qiime tools export --input-path "$f" --output-path "export/$(dirname "$f")/$(basename "$f" .qzv)"; done
done
