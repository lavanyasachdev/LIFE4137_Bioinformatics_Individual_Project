#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=02:00:00
#SBATCH --job-name=petriola_fst
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mbxls9@nottingham.ac.uk

#this script calculates per-site FST between dextral and sinistral P. marmorea
#Input: filtered Petriola VCF and sample metadata
#Output: sample lists, per-site FST and highly differentiated SNP tables
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
VCF="../data/vcf/group_calls/petriola.filtered.vcf.gz"
METADATA="../metadata/sample_metadata.tsv"

LISTDIR="../metadata/fst"
VCFDIR="../data/vcf/fst"
OUTDIR="../results/tables/fst/petriola"

SAMPLES="$LISTDIR/petriola_marmorea.txt"
DEXTRAL="$LISTDIR/petriola_marmorea_dextral.txt"
SINISTRAL="$LISTDIR/petriola_marmorea_sinistral.txt"

FST="$OUTDIR/petriola_marmorea_dextral_vs_sinistral.weir.fst"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$LISTDIR" "$VCFDIR" "$OUTDIR"

#Creating P. marmorea sample lists
awk -F'\t' 'NR>1 && $2=="Petriola_marmorea" {print $1}' \
"$METADATA" > "$SAMPLES"

awk -F'\t' 'NR>1 && $2=="Petriola_marmorea" && $5=="dextral" {print $1}' \
"$METADATA" > "$DEXTRAL"

awk -F'\t' 'NR>1 && $2=="Petriola_marmorea" && $5=="sinistral" {print $1}' \
"$METADATA" > "$SINISTRAL"

#Keeping complete variable SNPs from the four P. marmorea samples
vcftools \
--gzvcf "$VCF" \
--keep "$SAMPLES" \
--max-missing 1 \
--mac 1 \
--recode \
--recode-INFO-all \
--out "$VCFDIR/petriola_marmorea_complete"

#Calculating per-site FST
vcftools \
--vcf "$VCFDIR/petriola_marmorea_complete.recode.vcf" \
--weir-fst-pop "$DEXTRAL" \
--weir-fst-pop "$SINISTRAL" \
--out "$OUTDIR/petriola_marmorea_dextral_vs_sinistral"

#Extracting SNPs with FST greater than or equal to 0.5
awk 'NR==1 || ($3 !~ /nan/ && $3>=0.5)' \
"$FST" > "$OUTDIR/petriola_high_fst_snps.tsv"

#Extracting SNPs fixed between the two groups
awk 'NR==1 || $3==1' \
"$FST" > "$OUTDIR/petriola_fixed_snps.tsv"

#Creating a short result summary
printf "result\tcount\n" > "$OUTDIR/petriola_fst_summary.tsv"

awk 'NR>1 && $3 !~ /nan/ {n++}
END {print "SNPs_tested\t" n+0}' \
"$FST" >> "$OUTDIR/petriola_fst_summary.tsv"

awk 'NR>1 && $3 !~ /nan/ && $3>=0.5 {n++}
END {print "FST_at_least_0.5\t" n+0}' \
"$FST" >> "$OUTDIR/petriola_fst_summary.tsv"

awk 'NR>1 && $3==1 {n++}
END {print "FST_equal_to_1\t" n+0}' \
"$FST" >> "$OUTDIR/petriola_fst_summary.tsv"

#Showing the final summary
cat "$OUTDIR/petriola_fst_summary.tsv"

#Deactivating Conda Environment
conda deactivate
