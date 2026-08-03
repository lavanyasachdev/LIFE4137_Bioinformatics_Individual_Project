#!/bin/bash
#SBATCH --partition=defq
#SBATCH --array=0-14%10
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --time=24:00:00
#SBATCH --job-name=rohan_final
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script runs ROHan for Archachatina and Columna samples
#Input: reference genome, BAM files and filtered group VCF
#Output: individual ROHan results
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"
BAMDIR="../data/bam"
VCF="../data/vcf/group_calls/archachatina_columna.filtered.vcf.gz"
OUTDIR="../rohan/final"

SAMPLES=(MP4 MP5 MP9 MP10 MP11 MP12 MP13 MP14 MP15 MP17 MP20 MP21 MP22 MP23 MP26)
SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID]}

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p "$OUTDIR/$SAMPLE"

#Calculating transition/transversion ratio
TSTV=$(bcftools stats "$VCF" |
awk '$1=="TSTV" {print $5; exit}')

#Running ROHan
rohan \
-t 8 \
--tstv "$TSTV" \
--rohmu 2e-5 \
--name "$SAMPLE" \
-o "$OUTDIR/$SAMPLE/$SAMPLE" \
"$REF" \
"$BAMDIR/${SAMPLE}.rmd.bam"

#Deactivating Conda Environment
conda deactivate
