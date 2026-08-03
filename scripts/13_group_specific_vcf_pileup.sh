#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8g
#SBATCH --time=06:00:00
#SBATCH --job-name=group_vcf
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk
#SBATCH --array=0-562%40

#this script calls variants separately for Petriola and Archachatina/Columna
#for each reference scaffold using bcftools
#Inputs: group BAM lists, reference genome and scaffold names
#Output: one compressed VCF per scaffold for each group
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p ../data/vcf/group_calls/petriola_raw
mkdir -p ../data/vcf/group_calls/archachatina_columna_raw

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"
REGIONS="../metadata/chr_names.txt"

PET_BAMS="../metadata/group_bam_lists/petriola_bam_list.txt"
ARCH_BAMS="../metadata/group_bam_lists/archachatina_columna_bam_list.txt"

PET_OUTDIR="../data/vcf/group_calls/petriola_raw"
ARCH_OUTDIR="../data/vcf/group_calls/archachatina_columna_raw"

#Selecting one reference sequence for each SLURM array task
REGION=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$REGIONS")

echo "Running region: $REGION"

#Calling Petriola variants
bcftools mpileup \
    --threads 8 \
    -Ou \
    -f "$REF" \
    --min-MQ 20 \
    --min-BQ 30 \
    --platforms ILLUMINA \
    --annotate FORMAT/DP,FORMAT/AD \
    --bam-list "$PET_BAMS" \
    -r "$REGION" | \
bcftools call \
    --threads 8 \
    -m \
    -v \
    -a GQ \
    -Oz \
    -o "$PET_OUTDIR/petriola.MQ20.${REGION}.vcf.gz"

bcftools index "$PET_OUTDIR/petriola.MQ20.${REGION}.vcf.gz"

#Calling Archachatina/Columna variants
bcftools mpileup \
    --threads 8 \
    -Ou \
    -f "$REF" \
    --min-MQ 20 \
    --min-BQ 30 \
    --platforms ILLUMINA \
    --annotate FORMAT/DP,FORMAT/AD \
    --bam-list "$ARCH_BAMS" \
    -r "$REGION" | \
bcftools call \
    --threads 8 \
    -m \
    -v \
    -a GQ \
    -Oz \
    -o "$ARCH_OUTDIR/archachatina_columna.MQ20.${REGION}.vcf.gz"

bcftools index "$ARCH_OUTDIR/archachatina_columna.MQ20.${REGION}.vcf.gz"

echo "Finished region: $REGION"

#Deactivating Conda Environment
conda deactivate
