#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24g
#SBATCH --time=12:00:00
#SBATCH --job-name=index_reference
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script indexes the Achatina immaculata reference genome
#Input: ../reference/GCA_009760885.1_ASM976088v1_genomic.fna
#Outputs: BWA index files, Samtools FASTA index and Picard sequence dictionary
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Making reference directory
mkdir -p ../reference

#Setting the reference genome
#UPDATE PATH BASED ON YOUR SYSTEM
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"

echo "Reference genome:"
ls -lh "$REF"

echo "Indexing started: $(date)"

#Creating BWA index files
bwa index "$REF"

#Creating Samtools FASTA index
samtools faidx "$REF"

#Creating Picard sequence dictionary
picard CreateSequenceDictionary \
    R="$REF" \
    O="../reference/GCA_009760885.1_ASM976088v1_genomic.dict"

echo ""
echo "Indexing completed: $(date)"

echo ""
echo "Reference directory contents:"
ls -lh ../reference/

#Deactivating Conda Environment
conda deactivate
