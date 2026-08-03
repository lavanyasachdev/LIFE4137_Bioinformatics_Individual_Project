#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12g
#SBATCH --time=06:00:00
#SBATCH --job-name=filter_group_vcfs
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script filters the group-specific raw VCF files
#Petriola sites require at least 50% genotype completeness
#Archachatina/Columna sites require at least 90% genotype completeness
#Only biallelic SNPs passing the selected quality and depth filters are retained
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p ../data/vcf/group_calls
mkdir -p ../results/tables

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
INDIR="../data/vcf/group_calls"

PET_RAW="$INDIR/petriola.raw.vcf.gz"
ARCH_RAW="$INDIR/archachatina_columna.raw.vcf.gz"

PET_OUT="$INDIR/petriola.filtered.vcf.gz"
ARCH_OUT="$INDIR/archachatina_columna.filtered.vcf.gz"

STATS="../results/tables/group_vcf_filter_summary.tsv"

#Filtering Petriola VCF
vcftools \
    --gzvcf "$PET_RAW" \
    --remove-indels \
    --min-alleles 2 \
    --max-alleles 2 \
    --maf 0.05 \
    --max-missing 0.50 \
    --minQ 40 \
    --min-meanDP 5 \
    --max-meanDP 50 \
    --recode \
    --stdout | bgzip -c > "$PET_OUT"

bcftools index "$PET_OUT"

#Filtering Archachatina/Columna VCF
vcftools \
    --gzvcf "$ARCH_RAW" \
    --remove-indels \
    --min-alleles 2 \
    --max-alleles 2 \
    --maf 0.05 \
    --max-missing 0.90 \
    --minQ 40 \
    --min-meanDP 5 \
    --max-meanDP 50 \
    --recode \
    --stdout | bgzip -c > "$ARCH_OUT"

bcftools index "$ARCH_OUT"

#Writing filtering summary
echo -e "group\tsamples\traw_variants\tfiltered_variants" > "$STATS"

PET_SAMPLES=$(bcftools query -l "$PET_OUT" | wc -l)
PET_RAW_N=$(bcftools index -n "$PET_RAW")
PET_FILTERED_N=$(bcftools index -n "$PET_OUT")

ARCH_SAMPLES=$(bcftools query -l "$ARCH_OUT" | wc -l)
ARCH_RAW_N=$(bcftools index -n "$ARCH_RAW")
ARCH_FILTERED_N=$(bcftools index -n "$ARCH_OUT")

echo -e "Petriola\t$PET_SAMPLES\t$PET_RAW_N\t$PET_FILTERED_N" >> "$STATS"
echo -e "Archachatina_Columna\t$ARCH_SAMPLES\t$ARCH_RAW_N\t$ARCH_FILTERED_N" >> "$STATS"

echo "Filtering summary:"
cat "$STATS"

#Deactivating Conda Environment
conda deactivate
