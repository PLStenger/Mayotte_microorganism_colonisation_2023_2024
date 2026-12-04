#!/usr/bin/env bash
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
for M in "${MARKERS[@]}"; do
  cd "$QIIME/$M"; mkdir -p tree export/tree
  qiime alignment mafft --i-sequences core/RepSeq.qza --p-n-threads "$THREADS" --o-alignment tree/aligned-RepSeq.qza
  qiime alignment mask --i-alignment tree/aligned-RepSeq.qza --o-masked-alignment tree/masked-aligned-RepSeq.qza
  qiime phylogeny fasttree --i-alignment tree/masked-aligned-RepSeq.qza --p-n-threads "$THREADS" --o-tree tree/unrooted-tree.qza
  qiime phylogeny midpoint-root --i-tree tree/unrooted-tree.qza --o-rooted-tree tree/rooted-tree.qza
  for X in unrooted-tree rooted-tree aligned-RepSeq masked-aligned-RepSeq; do
    qiime tools export --input-path tree/$X.qza --output-path export/tree/$X
  done
done   # Newick : visualisable sur https://itol.embl.de
