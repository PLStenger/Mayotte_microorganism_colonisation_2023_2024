#!/usr/bin/env bash
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
[ "$DEPTH_REPRO" -gt 0 ] || { echo "Définir DEPTH_REPRO (voir export/visual/Table dans TUFA_with_reseq)"; exit 1; }
META=$DB/sample-metadata_TUFA.tsv
cd "$QIIME/TUFA_with_reseq"; rm -rf compare; mkdir -p compare

qiime feature-table summarize --i-table core/Table.qza --m-sample-metadata-file "$META" --o-visualization compare/Table.qzv

# originaux appariés + reseq + test macroalgue
qiime feature-table filter-samples --i-table core/Table.qza --m-metadata-file "$META" \
  --p-where "[PairID]!='none' OR [SampleType]='algae_test'" --o-filtered-table compare/Table_pairs.qza

qiime diversity core-metrics --i-table compare/Table_pairs.qza --p-sampling-depth "$DEPTH_REPRO" \
  --m-metadata-file "$META" --output-dir compare/core-metrics

# taxonomie tufA (NCBI, comme le pipeline principal)
R=$DB/references
qiime feature-classifier classify-consensus-vsearch --i-query core/RepSeq.qza \
  --i-reference-reads "$R/NCBI_TUFA_seqs.qza" --i-reference-taxonomy "$R/NCBI_TUFA_tax.qza" \
  --p-perc-identity 0.77 --p-query-cov 0.3 --p-top-hits-only --p-maxaccepts 1 --p-strand both \
  --p-unassignable-label Unassigned --p-threads "$THREADS" --o-classification compare/taxonomy.qza
qiime taxa barplot --i-table compare/Table_pairs.qza --i-taxonomy compare/taxonomy.qza \
  --m-metadata-file "$META" --o-visualization compare/taxa-bar-plots_pairs.qzv

for X in bray_curtis_distance_matrix jaccard_distance_matrix; do
  qiime tools export --input-path compare/core-metrics/$X.qza --output-path compare/export_$X
done

python - <<'EOF'
import pandas as pd
for X in ['bray_curtis', 'jaccard']:
    d = pd.read_csv(f'compare/export_{X}_distance_matrix/distance-matrix.tsv', sep='\t', index_col=0)
    out = []
    for s in [i for i in d.index if i.endswith('_reseq')]:
        o = s[:-len('_reseq')]
        if o in d.index:
            others = d.loc[s].drop([s, o])
            out.append(dict(reseq=s, original=o, dist_pair=d.loc[s, o], median_dist_to_others=others.median(), min_dist_to_others=others.min()))
    pd.DataFrame(out).to_csv(f'compare/pair_distances_{X}.csv', index=False)
    print(X); print(pd.DataFrame(out))
EOF