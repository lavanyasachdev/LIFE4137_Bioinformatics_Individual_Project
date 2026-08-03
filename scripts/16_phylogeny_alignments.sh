#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
#SBATCH --time=02:00:00
#SBATCH --job-name=prep_phylo
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script prepares SNP alignments for phylogenetic analysis
#Input: filtered Petriola and Archachatina/Columna VCFs from Script 15
#Output: thinned tree VCFs and PHYLIP alignments for three phylogenetic trees
#Required conda environments: snails and snails_phylo

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
GROUPDIR="../data/vcf/group_calls"
VCFDIR="../data/vcf/phylogeny"
PHYDIR="../phylogeny"
METADATA="../metadata/sample_metadata.tsv"

PET_IN="$GROUPDIR/petriola.filtered.vcf.gz"
ARCH_IN="$GROUPDIR/archachatina_columna.filtered.vcf.gz"

PET_VCF="$VCFDIR/petriola.tree.vcf.gz"
BIC_SAMPLES="$VCFDIR/bicarinata_samples.txt"
BIC_SUBSET="$VCFDIR/bicarinata.subset.vcf.gz"
BIC_VCF="$VCFDIR/bicarinata.tree.vcf.gz"
ARCH_VCF="$VCFDIR/archachatina_columna.tree.vcf.gz"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$VCFDIR"
mkdir -p "$PHYDIR"

#Preparing Petriola VCF using complete sites and one SNP every 10 kb
vcftools \
--gzvcf "$PET_IN" \
--max-missing 1.0 \
--mac 1 \
--thin 10000 \
--recode \
--stdout | bgzip -c > "$PET_VCF"

bcftools index "$PET_VCF"

#Creating A. bicarinata sample list
awk -F'\t' 'NR > 1 && $2 == "Archachatina_bicarinata" {print $1}' \
"$METADATA" > "$BIC_SAMPLES"

#Subsetting A. bicarinata samples
bcftools view \
-S "$BIC_SAMPLES" \
-Oz \
-o "$BIC_SUBSET" \
"$ARCH_IN"

bcftools index "$BIC_SUBSET"

#Preparing A. bicarinata VCF using complete sites and one SNP every 10 kb
vcftools \
--gzvcf "$BIC_SUBSET" \
--max-missing 1.0 \
--mac 1 \
--thin 10000 \
--recode \
--stdout | bgzip -c > "$BIC_VCF"

bcftools index "$BIC_VCF"

#Preparing Archachatina/Columna VCF using one SNP every 10 kb
vcftools \
--gzvcf "$ARCH_IN" \
--thin 10000 \
--recode \
--stdout | bgzip -c > "$ARCH_VCF"

bcftools index "$ARCH_VCF"

#Deactivating Conda Environment
conda deactivate


#Activating Conda Environment
conda activate snails_phylo

#Converting Petriola VCF to PHYLIP
vcf2phylip.py \
-i "$PET_VCF" \
-m 6

mv petriola.tree.min6.phy "$PHYDIR/petriola.phy"

#Converting A. bicarinata VCF to PHYLIP
vcf2phylip.py \
-i "$BIC_VCF" \
-m 11

mv bicarinata.tree.min11.phy "$PHYDIR/bicarinata.phy"

#Converting Archachatina/Columna VCF to PHYLIP
vcf2phylip.py \
-i "$ARCH_VCF" \
-m 14

mv archachatina_columna.tree.min14.phy "$PHYDIR/archachatina_columna.phy"

#Deactivating Conda Environment
conda deactivate
