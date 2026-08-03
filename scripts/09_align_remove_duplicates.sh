#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=25g
#SBATCH --time=48:00:00
#SBATCH --job-name=align_bam
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk
#SBATCH --array=1-26

#this script aligns processed paired-end reads to the reference genome,
#sorts the alignments, removes duplicate reads, indexes the final BAM,
#and calculates mapping statistics
#Input: processed FASTQ files in ../data/trimmed/
#Output: BAM files, duplicate metrics and flagstat files in ../data/bam/
#Required conda environment: snails
#Software: BWA 0.7.19, Samtools 1.23.1 and Picard 3.4.0

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p ../data/bam

#Setting sample ID
ID="MP${SLURM_ARRAY_TASK_ID}"

#Setting input files
#UPDATE PATH BASED ON YOUR SYSTEM
FILE1="../data/trimmed/${ID}_1.trimmed.fq.gz"
FILE2="../data/trimmed/${ID}_2.trimmed.fq.gz"

#Setting reference genome
#UPDATE PATH BASED ON YOUR SYSTEM
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"

#Setting output prefix
#UPDATE PATH BASED ON YOUR SYSTEM
FILE="../data/bam/${ID}"

echo "Starting sample: $ID"
echo "Forward read: $FILE1"
echo "Reverse read: $FILE2"
echo "Start time: $(date)"

#Aligning reads with BWA-MEM, converting to BAM and sorting
bwa mem \
    -M \
    -t ${SLURM_CPUS_PER_TASK} \
    -R "@RG\tID:${ID}\tSM:${ID}\tLB:lib1\tPL:ILLUMINA" \
    "$REF" \
    "$FILE1" \
    "$FILE2" | \
samtools view -b | \
samtools sort \
    -@ ${SLURM_CPUS_PER_TASK} \
    -T "${FILE}.tmp" \
    -o "${FILE}.sort.bam"

#Removing duplicate reads
picard MarkDuplicates \
    REMOVE_DUPLICATES=true \
    ASSUME_SORTED=true \
    VALIDATION_STRINGENCY=SILENT \
    MAX_FILE_HANDLES_FOR_READ_ENDS_MAP=1000 \
    INPUT="${FILE}.sort.bam" \
    OUTPUT="${FILE}.rmd.bam" \
    METRICS_FILE="${FILE}.rmd.bam.metrics"

#Indexing the duplicate-removed BAM
samtools index -c "${FILE}.rmd.bam"

#Calculating mapping statistics
samtools flagstat "${FILE}.rmd.bam" \
    > "${FILE}.rmd.bam.flagstat"

echo "Finished sample: $ID"
echo "Finish time: $(date)"

#Deactivating Conda Environment
conda deactivate
