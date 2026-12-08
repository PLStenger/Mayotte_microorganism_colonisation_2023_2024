#!/usr/bin/env bash
# DADA2 par batch -> fusion des tables/séquences -> filtre contaminants -> filtre de contingence (>=2 échantillons)
# (en 2023 la commande dada2 était commentée : ici elle est exécutée car on part des reads bruts 2024)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"

for M in "${MARKERS[@]}"; do
  METADATA=$DB/sample-metadata_$M.tsv
  T_ARGS=(); S_ARGS=(); T_ALL=(); S_ALL=()
    for B in $(list_batches "$M"); do
    D=$QIIME/$M/$B; cd "$D"
    if [ ! -s core/Table.qza ]; then
      qiime dada2 denoise-paired --i-demultiplexed-seqs core/demux.qza \
        --p-trim-left-f 0 --p-trim-left-r 0 --p-trunc-len-f 0 --p-trunc-len-r 0 \
        --p-n-threads "$THREADS" \
        --o-table core/Table.qza --o-representative-sequences core/RepSeq.qza --o-denoising-stats core/Stats.qza
    fi
    qiime metadata tabulate --m-input-file core/Stats.qza --o-visualization visual/Stats.qzv
    qiime tools export --input-path visual/Stats.qzv --output-path export/visual/Stats
    T_ALL+=(--i-tables "$D/core/Table.qza"); S_ALL+=(--i-data "$D/core/RepSeq.qza")
    [[ " ${EXCLUDE_FROM_MAIN[*]} " == *" $B "* ]] && continue
    T_ARGS+=(--i-tables "$D/core/Table.qza"); S_ARGS+=(--i-data "$D/core/RepSeq.qza")
  done

  # ---- fusion de tous les batches (2023 + 2024)
  W=$QIIME/$M; mkdir -p "$W"/{core,visual,export/core,export/visual}; cd "$W"
  qiime feature-table merge "${T_ARGS[@]}" --o-merged-table core/Table.qza
  qiime feature-table merge-seqs "${S_ARGS[@]}" --o-merged-data core/RepSeq.qza

  # ---- filtre de contamination (séquences exactes, comme 2023)
  CF=$CONTAM/contamination_seq_$M.fasta
  [ ! -f "$CF" ] && [ -f "$OLD/99_contamination/contamination_seq_${OLDMARKER[$M]:-$M}.fasta" ] && cp "$OLD/99_contamination/contamination_seq_${OLDMARKER[$M]:-$M}.fasta" "$CF"
  if [ -f "$CF" ]; then
    qiime tools import --input-path "$CF" --output-path "$CONTAM/contamination_seq_$M.qza" --type 'FeatureData[Sequence]'
    qiime quality-control exclude-seqs --i-query-sequences core/RepSeq.qza \
      --i-reference-sequences "$CONTAM/contamination_seq_$M.qza" \
      --p-method vsearch --p-threads "$THREADS" --p-perc-identity 1.00 --p-perc-query-aligned 1.00 \
      --o-sequence-hits core/HitNegCtrl.qza --o-sequence-misses core/NegRepSeq.qza
    qiime feature-table filter-features --i-table core/Table.qza --m-metadata-file core/HitNegCtrl.qza \
      --p-exclude-ids --o-filtered-table core/NegTable.qza \
      || { echo "WARN: aucun contaminant trouvé -> NegTable = Table"; cp core/Table.qza core/NegTable.qza; cp core/RepSeq.qza core/NegRepSeq.qza; }
  else
    echo "WARN: $CF absent -> pas de filtre contaminants pour $M"
    cp core/Table.qza core/NegTable.qza; cp core/RepSeq.qza core/NegRepSeq.qza
  fi

  # ---- filtre de contingence : ASV présents dans >= 2 échantillons
  qiime feature-table filter-features --i-table core/NegTable.qza --p-min-samples 2 --p-min-frequency 0 --o-filtered-table core/ConTable.qza
  qiime feature-table filter-seqs --i-data core/NegRepSeq.qza --i-table core/ConTable.qza --o-filtered-data core/ConRepSeq.qza

  for T in Table ConTable NegTable; do
    qiime feature-table summarize --i-table core/$T.qza --m-sample-metadata-file "$METADATA" --o-visualization visual/$T.qzv
  done
  for S in RepSeq NegRepSeq; do qiime feature-table tabulate-seqs --i-data core/$S.qza --o-visualization visual/$S.qzv; done
  [ -f core/HitNegCtrl.qza ] && try qiime feature-table tabulate-seqs --i-data core/HitNegCtrl.qza --o-visualization visual/HitNegCtrl.qzv
  
  for A in Table ConTable NegTable NegRepSeq RepSeq ConRepSeq HitNegCtrl; do
    [ -f core/$A.qza ] && qiime tools export --input-path core/$A.qza --output-path export/core/$A
  done
  for V in Table ConTable NegTable RepSeq NegRepSeq HitNegCtrl; do
    [ -f visual/$V.qzv ] && qiime tools export --input-path visual/$V.qzv --output-path export/visual/$V
  done
  if [ ${#T_ALL[@]} -gt ${#T_ARGS[@]} ]; then
    W2=$QIIME/${M}_with_reseq; mkdir -p "$W2/core"; cd "$W2"
    qiime feature-table merge "${T_ALL[@]}" --o-merged-table core/Table.qza
    qiime feature-table merge-seqs "${S_ALL[@]}" --o-merged-data core/RepSeq.qza
  fi
done
