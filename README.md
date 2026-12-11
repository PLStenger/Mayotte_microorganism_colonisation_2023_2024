# Mayotte_microorganism_colonisation_2023_2024

### Installing pipeline :

First, open your terminal. Then, run these two command lines :

    cd -place_in_your_local_computer
    git clone https://github.com/PLStenger/Mayotte_microorganism_colonisation_2023_2024.git

### Update the pipeline in local by :

    git pull
    
### If necessary, install softwares by :   

    cd 99_softwares/
    conda install -c bioconda fastqc
    conda install -c bioconda trimmomatic
    conda install -c bioconda multiqc

For install QIIME2, please refer to http://qiime.org/install/install.html

| Step | Scripts | Remarks |
|---|---|---|
| 0 | `00_config.sh` | paths, envs conda, markers, depths |
| 1 | `01_organize_raw_data.sh` | links 2023 + 2024 |
| 2 | `02_quality_check_by_FastQC.sh` | FastQC + MultiQC raw reads |
| 2b | `02b_cutadapt_primers.sh` |cutadapt |
| 3 | `03_trimmomatic_q30.sh` | same parameters as in 2023 |
| 4 | `04_check_quality_of_cleaned_data.sh` | |
| 5 | `05_qiime2_import_PE.sh` | manifests + metadata 2023+2024 |
| 6 | `06_qiime2_denoise_PE.sh` | DADA2 by run, fusion, contaminants, contingency |
| 7 | `07_qiime2_tree_PE.sh` | |
| 8 | `08_qiime2_rarefaction_PE.sh` | then enter `DEPTH` in 00_config.sh |
| 9 | `09_qiime2_calculate_and_explore_diversity_metrics_PE.sh` | |
| 10a | `10a_prepare_reference_databases.sh` | SILVA, UNIT 10.2 (manual), NCBI |
| 10b | `10b_qiime2_assign_taxonomy_PE.sh` | |
| 11 | `11_core_biom_PE.sh` | |

Run each script with `bash script.sh 2>&1 | tee logs/script.log`.


    cd Mayotte_microorganism_colonisation_2023_2024
    for m in 16S ITS23 ITS24 18S23 18S24 TUFA; do for b in 02b_primer_removed/$m/*; do echo "== $b"; grep -h "Pairs written $b/*.cutadapt.log | head -2; done; done

or

`time nohup bash 01_organize_raw_data.sh &> 01_organize_raw_data.out`

or

`nohup bash 05_qiime2_import_PE.sh > 05_qiime2_import_PE.out 2>&1 &`

### Pour savoir ou en est le job:

    jobs                       # jobs lancés depuis ce terminal ([1] Running ...)
    ps -p 2181690              # affiche le processus s'il tourne (rien s'il est terminé)
    ps aux | grep 05_qiime2 | grep -v grep

### Exemple de lancement pour TUFA seulement:

    cd Mayotte_microorganism_colonisation_2023_2024/00_scripts
    ONLY_MARKERS="TUFA" nohup bash 02b_cutadapt_primers.sh > 02b_cutadapt_primers_TUFA.out 2>&1 &

### Pour enchaîner la suite, la variable est transmise aux scripts lancés dans le même `bash -c` :

    ONLY_MARKERS="TUFA" nohup bash -c 'bash 03_trimmomatic_q30.sh > 03_trimmomatic_q30_TUFA.out 2>&1; bash 05_qiime2_import_PE.sh > 05_qiime2_import_PE_TUFA.out 2>&1; bash 06_qiime2_denoise_PE.sh > 06_qiime2_denoise_PE_TUFA.out 2>&1' &


