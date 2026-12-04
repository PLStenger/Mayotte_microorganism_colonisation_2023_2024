#!/usr/bin/env bash
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
for M in "${MARKERS[@]}"; do
  cd "$QIIME/$M"; mkdir -p subtables export/subtables
  cp core/RarTable.qza subtables/RarTable-all.qza
  qiime feature-table core-features --i-table subtables/RarTable-all.qza --p-min-fraction 0.1 --p-max-fraction 1.0 --p-steps 10 --o-visualization visual/CoreBiom-all.qzv
  qiime tools export --input-path subtables/RarTable-all.qza --output-path export/subtables/RarTable-all
  qiime tools export --input-path visual/CoreBiom-all.qzv --output-path export/visual/CoreBiom-all
  biom convert -i export/subtables/RarTable-all/feature-table.biom -o export/subtables/RarTable-all/table-from-biom.tsv --to-tsv
  sed '1d ; s/\#OTU ID/ASV_ID/' export/subtables/RarTable-all/table-from-biom.tsv > export/subtables/RarTable-all/ASV.tsv
done
