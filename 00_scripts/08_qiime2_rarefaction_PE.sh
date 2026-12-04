#!/usr/bin/env bash
# Courbes de raréfaction alpha ; max-depth = profondeur maximale lue automatiquement dans Table.qza
# Ensuite : choisir la profondeur (DEPTH[...]) dans 00_config.sh à partir de alpha-rarefaction.qzv
# et de export/visual/Table/sample-frequency-detail.csv (valeur assez haute pour la diversité, assez basse pour garder les échantillons)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
for M in "${MARKERS[@]}"; do
  cd "$QIIME/$M"; mkdir -p export/visual
  MAXD=$(biom summarize-table -i export/core/Table/feature-table.biom | awk '/Max:/{print int($2)}')
  echo "$M : max depth = $MAXD"
  qiime diversity alpha-rarefaction --i-table core/Table.qza --i-phylogeny tree/rooted-tree.qza \
    --p-max-depth "$MAXD" --p-min-depth 1 --m-metadata-file "$DB/sample-metadata_$M.tsv" \
    --o-visualization visual/alpha-rarefaction.qzv
  qiime tools export --input-path visual/alpha-rarefaction.qzv --output-path export/visual/alpha-rarefaction
done
