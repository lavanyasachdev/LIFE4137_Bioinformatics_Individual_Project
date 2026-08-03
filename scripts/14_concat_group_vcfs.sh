#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
#SBATCH --time=04:00:00
#SBATCH --job-name=concat_group_vcfs
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script concatenates scaffold-specific VCF files for each group
#Inputs: scaffold VCFs created by Script 13
#Outputs: one raw Petriola VCF and one raw Archachatina/Columna VCF
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p ../data/vcf/group_calls

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
REGIONS="../metadata/chr_names.txt"

PET_DIR="../data/vcf/group_calls/petriola_raw"
ARCH_DIR="../data/vcf/group_calls/archachatina_columna_raw"

PET_LIST="../data/vcf/group_calls/petriola_vcf_list.txt"
ARCH_LIST="../data/vcf/group_calls/archachatina_columna_vcf_list.txt"

PET_OUT="../data/vcf/group_calls/petriola.raw.vcf.gz"
ARCH_OUT="../data/vcf/group_calls/archachatina_columna.raw.vcf.gz"

#Creating Petriola VCF list in reference sequence order
> "$PET_LIST"

while read REGION
do
    echo "$PET_DIR/petriola.MQ20.${REGION}.vcf.gz" >> "$PET_LIST"
done < "$REGIONS"

#Creating Archachatina/Columna VCF list in reference sequence order
> "$ARCH_LIST"

while read REGION
do
    echo "$ARCH_DIR/archachatina_columna.MQ20.${REGION}.vcf.gz" >> "$ARCH_LIST"
done < "$REGIONS"

echo "Petriola VCF count:"
wc -l "$PET_LIST"

echo "Archachatina/Columna VCF count:"
wc -l "$ARCH_LIST"

#Concatenating Petriola VCFs
bcftools concat \
    -f "$PET_LIST" \
    -Oz \
    -o "$PET_OUT"

bcftools index "$PET_OUT"

#Concatenating Archachatina/Columna VCFs
bcftools concat \
    -f "$ARCH_LIST" \
    -Oz \
    -o "$ARCH_OUT"

bcftools index "$ARCH_OUT"

echo "Petriola sample count:"
bcftools query -l "$PET_OUT" | wc -l

echo "Petriola variant count:"
bcftools index -n "$PET_OUT"

echo "Archachatina/Columna sample count:"
bcftools query -l "$ARCH_OUT" | wc -l

echo "Archachatina/Columna variant count:"
bcftools index -n "$ARCH_OUT"

#Deactivating Conda Environment
conda deactivate
