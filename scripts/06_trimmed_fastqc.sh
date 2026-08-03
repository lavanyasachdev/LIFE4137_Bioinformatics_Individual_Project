#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12g
#SBATCH --time=08:00:00
#SBATCH --job-name=trimmed_fastqc
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk
#SBATCH --array=0-51

#this script runs FastQC on all trimmed paired-end FASTQ files
#Inputs: ../metadata/trimmed_fastq_files.txt
#        52 trimmed FASTQ files in ../data/trimmed/
#Output: FastQC HTML and ZIP reports in ../QC/trimmed_fastqc/
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
INPUT="../metadata/trimmed_fastq_files.txt"
OUTDIR="../QC/trimmed_fastqc"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating the output directory
mkdir -p "$OUTDIR"

#Reading trimmed FASTQ filenames from the input list
mapfile -t FILES < "$INPUT"

#Selecting one FASTQ file for each array task
FILE=${FILES[$SLURM_ARRAY_TASK_ID]}

echo "Running FastQC on $FILE"
echo "Start time: $(date)"

#Running FastQC
fastqc \
 -t 4 \
 "$FILE" \
 -o "$OUTDIR"

echo "FastQC completed for $FILE"
echo "Finish time: $(date)"

#Deactivating Conda Environment
conda deactivate
