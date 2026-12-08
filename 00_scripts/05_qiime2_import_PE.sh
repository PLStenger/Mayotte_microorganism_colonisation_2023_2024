#!/usr/bin/env bash
# 1) manifests (2023 : recyclés depuis l'ancien manifest pour garder les mêmes sample-id ; 2024 : déduits des noms de fichiers)
# 2) import QIIME2 par batch et par marqueur
# 3) métadonnées combinées 2023+2024 (sample-metadata_<marqueur>.tsv)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"

cat > "$DB/make_manifest.py" <<'EOF'
import sys, re, glob, os
batch, cleandir, oldmanifest, out = sys.argv[1:5]
rows = []
def cl(p):
    b = re.sub(r'(_paired)?\.fastq\.gz(\.gz)?$', '', os.path.basename(p))
    return os.path.join(cleandir, b + '_paired.fastq.gz')
if batch == '2023':
    for i, l in enumerate(open(oldmanifest)):
        p = l.rstrip('\n').split('\t')
        if len(p) < 3 or p[0].startswith('#') or p[0].lower().startswith('sample'): continue
        rows.append((p[0], cl(p[1]), cl(p[2])))
else:
    for f in sorted(glob.glob(cleandir + '/*_R1_001_paired.fastq.gz')):
        r = f.replace('_R1_001_paired', '_R2_001_paired')
        sid = re.sub(r'_S\d+(_L\d{3})?_R1_001_paired\.fastq\.gz$', '', os.path.basename(f))
        sid = re.sub(r'-(its2|v34|v4|tufa)$', '', sid, flags=re.I)
        if batch == '2024_C':
            sid = sid + ('_algaetest' if re.fullmatch(r'A\d+', sid) else '_reseq')
        rows.append((sid, f, r))
ok = [r for r in rows if os.path.getsize(r[1]) > 0 and os.path.getsize(r[2]) > 0] if all(os.path.exists(x) for r in rows for x in r[1:]) else \
     [r for r in rows if os.path.exists(r[1]) and os.path.exists(r[2]) and os.path.getsize(r[1]) > 0 and os.path.getsize(r[2]) > 0]
print(f'{batch}: {len(ok)}/{len(rows)} échantillons avec R1+R2 non vides', file=sys.stderr)
with open(out, 'w') as o:
    o.write('sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n')
    for r in ok: o.write('\t'.join(r) + '\n')
EOF

cat > "$DB/make_metadata.py" <<'EOF'
import sys, os, glob, pandas as pd
M, old_meta, db = sys.argv[1:4]
old = pd.read_csv(old_meta, sep='\t', dtype=str) if os.path.exists(old_meta) else pd.DataFrame(columns=['SampleID'])
if len(old) and str(old.iloc[0, 0]).startswith('#q2:types'): old = old.iloc[1:]
old = old.rename(columns={old.columns[0]: 'SampleID'})
old['Year'] = '2023'; old['Batch'] = '2023'
old['SeqYear'] = '2023'; old['SampleType'] = 'original'; old['PairID'] = 'none'
oldacr = old.set_index('SampleID')['Acronyme'].to_dict() if 'Acronyme' in old.columns else {}
new = []
for f in sorted(glob.glob(f'{db}/manifest_{M}_2024_*')):
    batch = os.path.basename(f).split('_', 2)[2]
    for l in list(open(f))[1:]:
        sid = l.split('\t')[0]
        base, _, tag = sid.partition('_')          # tag = '', 'reseq' ou 'algaetest'
        t = base.split('-')
        row = dict(SampleID=sid, Year='2023' if tag == 'reseq' else '2024', SeqYear='2024', Batch=batch,
                   SampleType={'': 'original', 'reseq': 'reseq_2023', 'algaetest': 'algae_test'}[tag],
                   PairID=base if tag == 'reseq' else 'none')
        if tag == 'algaetest':
            row.update(Site=base, Substrate='macroalgae', Acronyme='algaetest')
        else:
            row.update(Site=t[0], Substrate=t[1] if len(t) > 1 else '', Backup='yes' if 'backup' in t else 'no',
                       Date_code='-'.join(t[-3:]), Acronyme=f'{t[0]}-{t[1]}' if len(t) > 1 else t[0])
        if tag == 'reseq':
            if base not in old.SampleID.values: print(f'WARN: {base} introuvable dans les métadonnées 2023', file=sys.stderr)
            else: row['Acronyme'] = oldacr.get(base, row['Acronyme'])
        new.append(row)
df = pd.concat([old, pd.DataFrame(new)], ignore_index=True)
resq = df.loc[df.SampleType == 'reseq_2023', 'PairID']
df.loc[df.SampleID.isin(resq), 'PairID'] = df.SampleID        # l'original porte aussi le PairID
dup = df[df.SampleID.duplicated(keep=False)]
if len(dup): sys.exit('ERREUR: sample-id en double entre années/batches:\n' + dup.SampleID.to_string())
df.to_csv(f'{db}/sample-metadata_{M}.tsv', sep='\t', index=False)
print(M, len(df), 'échantillons dans les métadonnées', file=sys.stderr)
EOF

for M in "${MARKERS[@]}"; do
  BATCHES=$(list_batches "$M")
  [ -z "$BATCHES" ] && { echo "SKIP $M : aucun batch (relancer 01_organize_raw_data.sh)"; continue; }
  OLDM=${OLDMARKER[$M]:-$M}
  for B in $BATCHES; do
    python "$DB/make_manifest.py" "$B" "$CLEAN/$M/$B" "$OLD/98_database_files/manifest_$OLDM" "$DB/manifest_${M}_$B"
    D=$QIIME/$M/$B; mkdir -p "$D"/{core,visual,export}
    qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
      --input-path "$DB/manifest_${M}_$B" --output-path "$D/core/demux.qza" \
      --input-format PairedEndFastqManifestPhred33V2
    qiime demux summarize --i-data "$D/core/demux.qza" --o-visualization "$D/visual/demux.qzv"
    qiime tools export --input-path "$D/visual/demux.qzv" --output-path "$D/export/visual/demux"
  done
  python "$DB/make_metadata.py" "$M" "$OLD/98_database_files/sample-metadata_$OLDM.tsv" "$DB"
done
