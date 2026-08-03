#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2g
#SBATCH --time=00:30:00
#SBATCH --job-name=group_bams
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script creates sample and BAM lists for group-specific variant calling
#Input: sample metadata and duplicate-removed BAM files
#Outputs: Petriola and Archachatina/Columna sample and BAM lists

#Creating output directory
mkdir -p ../metadata/group_bam_lists

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
METADATA="../metadata/sample_metadata.tsv"
BAMDIR="../data/bam"
OUTDIR="../metadata/group_bam_lists"

PET_SAMPLES="$OUTDIR/petriola_samples.txt"
ARCH_SAMPLES="$OUTDIR/archachatina_columna_samples.txt"

PET_BAMS="$OUTDIR/petriola_bam_list.txt"
ARCH_BAMS="$OUTDIR/archachatina_columna_bam_list.txt"

#Extracting Petriola samples
awk -F'\t' 'NR > 1 && $2 ~ /^Petriola_/ {print $1}' \
"$METADATA" > "$PET_SAMPLES"

#Extracting Archachatina and Columna samples
awk -F'\t' 'NR > 1 && ($2 ~ /^Archachatina_/ || $2 == "Columna_columna") {print $1}' \
"$METADATA" > "$ARCH_SAMPLES"

#Creating Petriola BAM list
> "$PET_BAMS"

while read SAMPLE
do
    BAM="$BAMDIR/${SAMPLE}.rmd.bam"

    if [ ! -s "$BAM" ]; then
        echo "Missing BAM: $BAM"
        exit 1
    fi

    echo "$BAM" >> "$PET_BAMS"
done < "$PET_SAMPLES"

#Creating Archachatina/Columna BAM list
> "$ARCH_BAMS"

while read SAMPLE
do
    BAM="$BAMDIR/${SAMPLE}.rmd.bam"

    if [ ! -s "$BAM" ]; then
        echo "Missing BAM: $BAM"
        exit 1
    fi

    echo "$BAM" >> "$ARCH_BAMS"
done < "$ARCH_SAMPLES"

echo "Petriola sample count:"
wc -l "$PET_SAMPLES"

echo "Petriola BAM count:"
wc -l "$PET_BAMS"

echo "Archachatina/Columna sample count:"
wc -l "$ARCH_SAMPLES"

echo "Archachatina/Columna BAM count:"
wc -l "$ARCH_BAMS"
