#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2g
#SBATCH --time=00:30:00
#SBATCH --job-name=trimmed_fastq_list
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script creates a sorted list of all trimmed FASTQ files
#Input: 52 trimmed FASTQ files from 26 samples in ../data/trimmed/
#Output: ../metadata/trimmed_fastq_files.txt
#The output list is used by the trimmed FastQC SLURM array

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
OUTPUT="../metadata/trimmed_fastq_files.txt"

#Creating output directory
mkdir -p ../metadata

#Writing all trimmed FASTQ file paths to the list
printf "%s\n" ../data/trimmed/*.trimmed.fq.gz | sort > "$OUTPUT"

#Printing the number of FASTQ files included
echo "Trimmed FASTQ list created"
wc -l "$OUTPUT"
