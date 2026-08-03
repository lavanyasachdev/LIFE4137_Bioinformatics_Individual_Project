#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12g
#SBATCH --time=02:00:00
#SBATCH --job-name=trimmed_multiqc
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script combines the trimmed FastQC and fastp reports using MultiQC
#Inputs: FastQC reports in ../QC/trimmed_fastqc/
#        fastp reports in ../QC/fastp/
#Output: MultiQC report and supporting data in ../QC/trimmed_multiqc/
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Setting input directories
#UPDATE PATH BASED ON YOUR SYSTEM
FASTQCDIR="../QC/trimmed_fastqc"
FASTPDIR="../QC/fastp"

#Setting output directory
#UPDATE PATH BASED ON YOUR SYSTEM
OUTDIR="../QC/trimmed_multiqc"

#Creating the output directory
mkdir -p "$OUTDIR"

echo "Running MultiQC on trimmed-read quality reports"
echo "Start time: $(date)"

#Running MultiQC
multiqc \
 "$FASTQCDIR" \
 "$FASTPDIR" \
 -o "$OUTDIR" \
 -n trimmed_multiqc_report.html

echo "Trimmed MultiQC report completed"
echo "Report saved in $OUTDIR/trimmed_multiqc_report.html"
echo "Finish time: $(date)"

#Deactivating Conda Environment
conda deactivate
