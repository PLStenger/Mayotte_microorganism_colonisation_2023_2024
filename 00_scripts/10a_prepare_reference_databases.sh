#!/usr/bin/env bash
# 10a_prepare_reference_databases.sh
# Construit (si absents) les bases de référence et classifieurs, avec QIIME2 2025.7 :
#   16S  : SILVA $SILVA_VERSION NR99, région 341F-805R (V3-V4)      -> Classifier_16S.qza
#   18S  : SILVA $SILVA_VERSION NR99, 515F-951R (2023) / 515F-806R (2024) -> Classifier_18S23.qza / Classifier_18S24.qza
#   ITS  : UNITE (dossier $UNITE_DIR si présent, sinon téléchargement RESCRIPt) -> Classifier_ITS_UNITE.qza
#   ITS  : NCBI (vsearch)                                            -> NCBI_ITS_seqs.qza / NCBI_ITS_tax.qza
#   TUFA : NCBI (vsearch)                                            -> NCBI_TUFA_seqs.qza / NCBI_TUFA_tax.qza
# Chaque bloc est ignoré si son fichier final existe déjà (script relançable sans risque).
# Variable optionnelle : UNITE_VERSIONS="2025-02-19 2024-04-04" (dates de release UNITE essayées dans l'ordre par RESCRIPt ; 2025-02-19 = UNITE 10.0)

source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
set -eo pipefail

R="$DB/references"; mkdir -p "$R"; cd "$R"
TMPD="${TMPDIR:-/tmp}"; mkdir -p "$TMPD"
UNITE_VERSIONS="${UNITE_VERSIONS:-2025-02-19 2024-04-04}"

echo "== Dossier des références : $R"

# ---------------------------------------------------------------- SILVA (16S + 18S)
if [ ! -s silva-ssu-nr99-seqs-derep.qza ] || [ ! -s silva-ssu-nr99-tax-derep.qza ]; then
  echo "== SILVA $SILVA_VERSION : téléchargement et nettoyage"
  qiime rescript get-silva-data --p-version "$SILVA_VERSION" --p-target 'SSURef_NR99' \
    --o-silva-sequences silva-rna-seqs.qza --o-silva-taxonomy silva-tax.qza
  qiime rescript reverse-transcribe --i-rna-sequences silva-rna-seqs.qza --o-dna-sequences silva-seqs.qza
  qiime rescript cull-seqs --i-sequences silva-seqs.qza --o-clean-sequences silva-seqs-cleaned.qza
  qiime rescript filter-seqs-length-by-taxon --i-sequences silva-seqs-cleaned.qza --i-taxonomy silva-tax.qza \
    --p-labels Archaea Bacteria Eukaryota --p-min-lens 900 1200 1400 \
    --o-filtered-seqs silva-seqs-filt.qza --o-discarded-seqs silva-seqs-discard.qza
  qiime rescript dereplicate --i-sequences silva-seqs-filt.qza --i-taxa silva-tax.qza --p-mode uniq \
    --o-dereplicated-sequences silva-ssu-nr99-seqs-derep.qza --o-dereplicated-taxa silva-ssu-nr99-tax-derep.qza
fi

# 18S 2023 : 515F / 951R
if [ ! -s Classifier_18S23.qza ]; then
  echo "== Classifieur 18S23"
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer GTGCCAGCMGCCGCGGTAA --p-r-primer TTGGYRAATGCTTTCGC --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-515f-951r.qza
  qiime rescript dereplicate --i-sequences silva-515f-951r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-515f-951r-uniq.qza --o-dereplicated-taxa silva-515f-951r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-515f-951r-uniq.qza \
    --i-reference-taxonomy silva-515f-951r-tax-uniq.qza --o-classifier Classifier_18S23.qza
fi

# 18S 2024 : 515F / 806R
if [ ! -s Classifier_18S24.qza ]; then
  echo "== Classifieur 18S24"
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer GTGYCAGCMGCCGCGGTAA --p-r-primer GGACTACNVGGGTWTCTAAT --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-515f-806r.qza
  qiime rescript dereplicate --i-sequences silva-515f-806r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-515f-806r-uniq.qza --o-dereplicated-taxa silva-515f-806r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-515f-806r-uniq.qza \
    --i-reference-taxonomy silva-515f-806r-tax-uniq.qza --o-classifier Classifier_18S24.qza
fi

# 16S : V3-V4 (341F CCTACGGGNGGCWGCAG / 805R GACTACHVGGGTATCTAATCC)
if [ ! -s Classifier_16S.qza ]; then
  echo "== Classifieur 16S"
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer CCTACGGGNGGCWGCAG --p-r-primer GACTACHVGGGTATCTAATCC --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-341f-805r.qza
  qiime rescript dereplicate --i-sequences silva-341f-805r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-341f-805r-uniq.qza --o-dereplicated-taxa silva-341f-805r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-341f-805r-uniq.qza \
    --i-reference-taxonomy silva-341f-805r-tax-uniq.qza --o-classifier Classifier_16S.qza
fi

# ---------------------------------------------------------------- UNITE (ITS fungi)
if [ ! -s Classifier_ITS_UNITE.qza ]; then
  echo "== Classifieur UNITE"
  rm -f UNITE_RawSeq.qza UNITE_RawTaxo.qza UNITE_RefSeq.qza
  USED=""
  FA=$(find "${UNITE_DIR:-/nonexistent}" -type f -name 'sh_refs_qiime_ver10_dynamic_*.fasta' ! -name '*_s_*' ! -path '*developer*' 2>/dev/null | sort | tail -1 || true)
  TX=$(find "${UNITE_DIR:-/nonexistent}" -type f -name 'sh_taxonomy_qiime_ver10_dynamic_*.txt' ! -name '*_s_*' ! -path '*developer*' 2>/dev/null | sort | tail -1 || true)

  if [ -n "$FA" ] && [ -n "$TX" ]; then
    echo "   Fichiers locaux : $FA"
    awk '/^>/ {print; next} {print toupper($0)}' "$FA" > "$TMPD/unite_refs_upper.fasta"
    qiime tools import --type 'FeatureData[Sequence]' --input-path "$TMPD/unite_refs_upper.fasta" --output-path UNITE_RawSeq.qza

    UNITE_TAX_CLEAN="$TMPD/unite_taxonomy_clean.txt"
    tail -n +2 "$TX" | tr -d '\r' > "$UNITE_TAX_CLEAN"
    
    qiime tools import --type 'FeatureData[Taxonomy]' --input-format HeaderlessTSVTaxonomyFormat --input-path "$UNITE_TAX_CLEAN" --output-path UNITE_RawTaxo.qza
    USED="fichiers locaux de $UNITE_DIR"
  else
    echo "   Pas de fichiers dans \$UNITE_DIR -> téléchargement RESCRIPt (dates de release essayées : $UNITE_VERSIONS)"
    for V in $UNITE_VERSIONS; do
      rm -rf "$TMPD/uniteDB_$V"
      if qiime rescript get-unite-data --p-version "$V" --p-taxon-group fungi --p-cluster-id dynamic \
           --p-no-singletons --output-dir "$TMPD/uniteDB_$V"; then
        cp "$TMPD/uniteDB_$V/sequences.qza" UNITE_RawSeq.qza
        cp "$TMPD/uniteDB_$V/taxonomy.qza" UNITE_RawTaxo.qza
        USED="UNITE $V (RESCRIPt)"
        break
      else
        echo "   Version $V indisponible via RESCRIPt, essai suivant"
      fi
    done
  fi

  if [ ! -s UNITE_RawSeq.qza ] || [ ! -s UNITE_RawTaxo.qza ]; then
    echo "ERREUR : impossible d'obtenir UNITE (ni fichiers locaux dans $UNITE_DIR, ni téléchargement RESCRIPt)." >&2
    exit 1
  fi

  qiime taxa filter-seqs --i-sequences UNITE_RawSeq.qza --i-taxonomy UNITE_RawTaxo.qza \
    --p-exclude 'Fungi_sp,mycota_sp,mycetes_sp' --o-filtered-sequences UNITE_RefSeq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads UNITE_RefSeq.qza \
    --i-reference-taxonomy UNITE_RawTaxo.qza --o-classifier Classifier_ITS_UNITE.qza
  echo "   Classifieur UNITE entraîné avec : $USED"
fi

# ---------------------------------------------------------------- NCBI (ITS, tufA hors bactéries)
if [ ! -s NCBI_ITS_seqs.qza ] || [ ! -s NCBI_ITS_tax.qza ]; then
  echo "== NCBI ITS"
  qiime rescript get-ncbi-data \
    --p-query '(ITS[ALL] OR its[ALL] OR Its[ALL] OR ITS2[ALL] OR Its2[ALL] OR its2[ALL]) NOT bacteria[ORGN]' \
    --o-sequences NCBI_ITS_seqs.qza --o-taxonomy NCBI_ITS_tax.qza
fi
if [ ! -s NCBI_TUFA_seqs.qza ] || [ ! -s NCBI_TUFA_tax.qza ]; then
  echo "== NCBI tufA (par tranches de dates)"
  PARTS=("1900/01/01:2012/12/31" "2013/01/01:2018/12/31" "2019/01/01:2020/12/31" "2021/01/01:2022/12/31" "2023/01/01:2026/12/31")
  MERGE_SEQS=(); MERGE_TAX=(); i=0
  for P in "${PARTS[@]}"; do
    i=$((i+1))
    if [ ! -s "NCBI_TUFA_seqs_part$i.qza" ] || [ ! -s "NCBI_TUFA_tax_part$i.qza" ]; then
      echo "   Tranche $i : $P"
      qiime rescript get-ncbi-data \
        --p-query "(tufA[ALL] NOT bacteria[ORGN]) AND ($P[PDAT])" \
        --o-sequences "NCBI_TUFA_seqs_part$i.qza" --o-taxonomy "NCBI_TUFA_tax_part$i.qza"
    fi
    MERGE_SEQS+=(--i-data "NCBI_TUFA_seqs_part$i.qza")
    MERGE_TAX+=(--i-data "NCBI_TUFA_tax_part$i.qza")
  done
  qiime feature-table merge-seqs "${MERGE_SEQS[@]}" --o-merged-data NCBI_TUFA_seqs.qza
  qiime feature-table merge-taxa "${MERGE_TAX[@]}" --o-merged-data NCBI_TUFA_tax.qza
fi

echo "== Terminé. Références disponibles :"
ls -l Classifier_*.qza NCBI_*_seqs.qza NCBI_*_tax.qza
