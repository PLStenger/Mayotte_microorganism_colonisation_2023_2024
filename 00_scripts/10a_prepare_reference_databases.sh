#!/usr/bin/env bash
# Télécharge/construit les bases de référence récentes et ré-entraîne les classifieurs avec QIIME2 2025.7
# (les anciens classifieurs .qza de 2021.4 / 2024.10 ne sont PAS réutilisables : versions scikit-learn différentes)
#   16S  : SILVA $SILVA_VERSION NR99, région 341F-805R (V3-V4)
#   18S  : SILVA $SILVA_VERSION NR99 full-length (comme en 2023)
#   ITS  : UNITE 10.2 Fungi (20.11.2026) -> classifieur naive Bayes   + NCBI ITS (vsearch, comme 2023)
#   TUFA : NCBI tufA (vsearch, comme 2023)
source "$(dirname "$0")/00_config.sh"
conda_activate "$QIIME2_ENV"
R=$DB/references; mkdir -p "$R"; cd "$R"

# ---------------- SILVA (16S + 18S)
if [ ! -s silva-ssu-nr99-seqs-derep.qza ]; then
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
# 18S : full-length
if has 18S23 && [ ! -s Classifier_18S23.qza ]; then
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer GTGCCAGCMGCCGCGGTAA --p-r-primer TTGGYRAATGCTTTCGC --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-515f-951r.qza
  qiime rescript dereplicate --i-sequences silva-515f-951r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-515f-951r-uniq.qza --o-dereplicated-taxa silva-515f-951r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-515f-951r-uniq.qza \
    --i-reference-taxonomy silva-515f-951r-tax-uniq.qza --o-classifier Classifier_18S23.qza
fi
if has 18S24 && [ ! -s Classifier_18S24.qza ]; then
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer GTGYCAGCMGCCGCGGTAA --p-r-primer GGACTACNVGGGTWTCTAAT --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-515f-806r.qza
  qiime rescript dereplicate --i-sequences silva-515f-806r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-515f-806r-uniq.qza --o-dereplicated-taxa silva-515f-806r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-515f-806r-uniq.qza \
    --i-reference-taxonomy silva-515f-806r-tax-uniq.qza --o-classifier Classifier_18S24.qza
fi
# 16S : V3-V4 (341F CCTACGGGNGGCWGCAG / 805R GACTACHVGGGTATCTAATCC, amorces Microsynth)
if [ ! -s Classifier_16S.qza ]; then
  qiime feature-classifier extract-reads --i-sequences silva-ssu-nr99-seqs-derep.qza \
    --p-f-primer CCTACGGGNGGCWGCAG --p-r-primer GACTACHVGGGTATCTAATCC --p-n-jobs 4 --p-read-orientation forward \
    --o-reads silva-341f-805r.qza
  qiime rescript dereplicate --i-sequences silva-341f-805r.qza --i-taxa silva-ssu-nr99-tax-derep.qza --p-mode uniq \
    --o-dereplicated-sequences silva-341f-805r-uniq.qza --o-dereplicated-taxa silva-341f-805r-tax-uniq.qza
  qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads silva-341f-805r-uniq.qza \
    --i-reference-taxonomy silva-341f-805r-tax-uniq.qza --o-classifier Classifier_16S.qza
fi

# ---------------- UNITE 10.2 (ITS fungi) : téléchargement MANUEL
# https://unite.ut.ee/repository.php -> "UNITE QIIME release for Fungi" v10.2 (20.11.2026), DOI 10.15156/BIO/3671847
# Décompresser dans $UNITE_DIR ; on attend sh_refs_qiime_ver10_dynamic_*.fasta et sh_taxonomy_qiime_ver10_dynamic_*.txt
if [ ! -s Classifier_ITS_UNITE.qza ]; then
  FA=$(ls "$UNITE_DIR"/*refs_qiime*dynamic*.fasta 2>/dev/null | grep -v singleton | head -1)
  TX=$(ls "$UNITE_DIR"/*taxonomy_qiime*dynamic*.txt 2>/dev/null | grep -v singleton | head -1)
  if [ -z "$FA" ] || [ -z "$TX" ]; then echo "ERREUR: fichiers UNITE absents dans $UNITE_DIR (téléchargement manuel requis)"; else
    qiime tools import --type 'FeatureData[Sequence]' --input-path "$FA" --output-path UNITE_RefSeq.qza
    qiime tools import --type 'FeatureData[Taxonomy]' --input-format HeaderlessTSVTaxonomyFormat --input-path "$TX" --output-path UNITE_RefTaxo.qza
    qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads UNITE_RefSeq.qza --i-reference-taxonomy UNITE_RefTaxo.qza \
      --o-classifier Classifier_ITS_UNITE.qza
  fi
fi

# ---------------- NCBI (ITS hors bactéries ; tufA hors bactéries) : requêtes de 2023 (parenthèse ITS corrigée)
[ -s NCBI_ITS_seqs.qza ] || qiime rescript get-ncbi-data \
  --p-query '(ITS[ALL] OR its[ALL] OR Its[ALL] OR ITS2[ALL] OR Its2[ALL] OR its2[ALL]) NOT bacteria[ORGN]' \
  --o-sequences NCBI_ITS_seqs.qza --o-taxonomy NCBI_ITS_tax.qza
[ -s NCBI_TUFA_seqs.qza ] || qiime rescript get-ncbi-data \
  --p-query '(tufA[ALL] OR TufA[ALL] OR TUFA[ALL] OR tufa[ALL]) NOT bacteria[ORGN]' \
  --o-sequences NCBI_TUFA_seqs.qza --o-taxonomy NCBI_TUFA_tax.qza
