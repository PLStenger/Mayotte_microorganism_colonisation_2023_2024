#!/usr/bin/env bash
# Config commune : "source 00_config.sh" au début de chaque script
PROJECT=Mayotte_microorganism_colonisation_2023_2024
export BASE=/nvme/bio/data_fungi/$PROJECT
export OLD=/nvme/bio/data_fungi/Mayotte_microorganism_colonisation   # pipeline 2023 (lecture seule)

export RAW=$BASE/01_raw_data
export ORG=$BASE/01_raw_data_organized      # liens symboliques : <batch>/<marqueur>/
export QC1=$BASE/02_quality_check
export CLEAN=$BASE/03_cleaned_data
export QC2=$BASE/04_quality_check
export QIIME=$BASE/05_QIIME2
export DB=$BASE/98_database_files
export CONTAM=$BASE/99_contamination
export SOFT=$BASE/99_softwares
export TMPDIR=$BASE/tmp
mkdir -p "$TMPDIR" "$DB" "$CONTAM" "$SOFT"

# Environnements conda
FASTQC_ENV=fastqc
MULTIQC_ENV=multiqc
TRIMMOMATIC_ENV=trimmomatic
QIIME2_ENV=qiime2-amplicon-2025.7

THREADS=8

# Marqueurs (noms de dossiers identiques au pipeline 2023)
#   16S = V34 (341F/805R) | 18S = 18S V4 | ITS = ITS2 | TUFA = tufA
#MARKERS=(16S ITS TUFA 18S)
#MARKERS=(16S TUFA)
MARKERS=(TUFA)

has() { [[ " ${MARKERS[*]} " == *" $1 "* ]]; }

# Suffixe des fichiers 2024 de l'Analysis_4833058 pour chaque marqueur
declare -A SUFFIX2024=([16S]=v34 [ITS]=its2 [TUFA]=tufa [18S]=v4)
# Dossiers 2023 (01_raw_data/<dossier>/2_Filtered/Original_reads)
declare -A DIR2023=([16S]=V34 [ITS]=ITS2_custom [TUFA]=tufA [18S]=18SV4)

# Analysis_4900418 : fichiers SANS suffixe de marqueur (ex: ae-ba-1-24-03-24_S354_L002_R1_001.fastq.gz)
# -> C'est du TufA
ANALYSIS_4900418_MARKER="TUFA"

# Profondeurs de rarefaction : à renseigner APRES 08_qiime2_rarefaction_PE.sh (0 = non défini)
declare -A DEPTH=([16S]=0 [ITS]=0 [TUFA]=0 [18S]=0)

# Versions des bases de référence
SILVA_VERSION=138.2
UNITE_DIR=$DB/UNITE_10.2     # contenu de la release QIIME "Fungi" UNITE 10.2 (20.11.2026), à télécharger

conda_activate() { eval "$(conda shell.bash hook)"; conda activate "$1"; }
try() { "$@" || echo "WARN: commande en échec (non bloquant): $*" >&2; }
list_batches() { local d; for d in "$ORG"/*/"$1"; do [ -d "$d" ] && basename "$(dirname "$d")"; done; }

# Run C : tufA uniquement (ré-séquençage d'échantillons 2023 + test macroalgue A*)
BATCH_C=2024_C
EXCLUDE_FROM_MAIN=(2024_C)     # batches exclus des analyses principales (vide () pour tout inclure)
DEPTH_REPRO=0                  # profondeur de raréfaction pour la comparaison reseq (script 12)


export NOPRIMER=$BASE/02b_primer_removed
NO_CUTADAPT_BATCHES=()     # mettre (2023) si starts.txt montre que les amorces 2023 sont déjà retirées
# Amorces biologiques (sans adaptateurs). Vide = non confirmé
declare -A PRIMER_F=([16S]=CCTACGGGNGGCWGCAG [18S]=GTGYCAGCMGCCGCGGTAA [ITS]=GCATCGATGAAGAACGCAGC [TUFA]="")
declare -A PRIMER_R=([16S]=GACTACHVGGGTATCTAATCC [18S]="" [ITS]=TCCTCCGCTTATTGATATGC [TUFA]="")
