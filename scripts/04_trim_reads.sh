#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12g
#SBATCH --time=24:00:00
#SBATCH --job-name=trim_reads
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk
#SBATCH --array=1-26

#this script trims the paired-end reads for all 26 samples using fastp
#Input: raw paired-end FASTQ files in ../data/raw/
#Outputs: - trimmed paired-end FASTQ files in ../data/trimmed/
#         - fastp HTML and JSON reports in ../QC/fastp/
#Required conda environment: "snails"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Making the sample name from the SLURM array task number
SAMPLE="MP${SLURM_ARRAY_TASK_ID}"

#Setting input FASTQ files
#UPDATE PATH BASED ON YOUR SYSTEM
FILE1="../data/raw/${SAMPLE}_1.raw.fq.gz"
FILE2="../data/raw/${SAMPLE}_2.raw.fq.gz"

#Setting output directories
#UPDATE PATH BASED ON YOUR SYSTEM
TRIMDIR="../data/trimmed"
QCDIR="../QC/fastp"

#Creating output directories
mkdir -p "$TRIMDIR"
mkdir -p "$QCDIR"

echo "Trimming paired-end reads for $SAMPLE"
echo "Input files: $FILE1 and $FILE2"

#Running fastp
#Reads shorter than 50 bases after trimming are removed
fastp \
 --thread 4 \
 --in1 "$FILE1" \
 --in2 "$FILE2" \
 --out1 "$TRIMDIR/${SAMPLE}_1.trimmed.fq.gz" \
 --out2 "$TRIMDIR/${SAMPLE}_2.trimmed.fq.gz" \
 --length_required 50 \
 --html "$QCDIR/${SAMPLE}.html" \
 --json "$QCDIR/${SAMPLE}.json"

echo "Trimming completed for $SAMPLE"

#Deactivating Conda Environment
conda deactivate
