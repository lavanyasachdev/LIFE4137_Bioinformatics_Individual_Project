#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2g
#SBATCH --time=00:30:00
#SBATCH --job-name=raw_fastq_list
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script creates a sorted list of all raw FASTQ files
#Input: 52 raw FASTQ files from 26 samples in ../data/raw/
#Output: ../metadata/raw_fastq_files.txt
#The output list is used by the raw FastQC SLURM array

#Creating directories
mkdir -p ../metadata
mkdir -p ../logs/out
mkdir -p ../logs/err

#Setting the output file
OUTPUT="../metadata/raw_fastq_files.txt"

#Writing all raw FASTQ file paths to the list
#UPDATE PATH BASED ON YOUR SYSTEM
printf "%s\n" ../data/raw/*.fq.gz | sort > "$OUTPUT"

#Printing the number of FASTQ files included
echo "Raw FASTQ list created"
wc -l "$OUTPUT"
