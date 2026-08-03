#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12g
#SBATCH --time=12:00:00
#SBATCH --job-name=raw_multiqc
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script combines all raw FastQC reports using MultiQC
#Input: FastQC HTML and ZIP reports in ../QC/raw_fastqc/
#Output: MultiQC HTML report and supporting data in ../QC/raw_multiqc/
#Required conda environment: snails

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
INPUTDIR="../QC/raw_fastqc"
OUTDIR="../QC/raw_multiqc"

#Creating the output directory
mkdir -p "$OUTDIR"

#Running MultiQC on all raw FastQC reports
multiqc \
 "$INPUTDIR" \
 -o "$OUTDIR" \
 -n raw_multiqc_report.html

echo "Raw MultiQC report completed"
echo "Report saved in $OUTDIR/raw_multiqc_report.html"

#Deactivating Conda Environment
conda deactivate
