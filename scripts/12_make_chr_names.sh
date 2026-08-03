#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2g
#SBATCH --time=00:30:00
#SBATCH --job-name=make_chr_names
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script extracts chromosome/scaffold names from the reference FASTA index
#Input: reference .fai file
#Output: ../metadata/chr_names.txt

#Creating output directory
mkdir -p ../metadata

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
FAI="../reference/GCA_009760885.1_ASM976088v1_genomic.fna.fai"
OUTPUT="../metadata/chr_names.txt"

#Extracting reference sequence names
cut -f1 "$FAI" > "$OUTPUT"

echo "Reference sequences:"
wc -l "$OUTPUT"

head "$OUTPUT"
