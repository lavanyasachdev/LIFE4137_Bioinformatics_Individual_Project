#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8g
#SBATCH --time=04:00:00
#SBATCH --job-name=bic_island_fst
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script calculates per-site and 50 kb FST between A. bicarinata from Sao Tome and Principe
#Inputs: filtered Archachatina/Columna VCF and sample metadata
#Outputs: A. bicarinata VCF, island sample lists and FST results
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
INPUT_VCF="../data/vcf/group_calls/archachatina_columna.filtered.vcf.gz"
METADATA="../metadata/sample_metadata.tsv"

METADIR="../metadata/fst"
VCFDIR="../data/vcf/fst"
OUTDIR="../results/tables/fst/bicarinata"

SAO_TOME="$METADIR/bicarinata_sao_tome.txt"
PRINCIPE="$METADIR/bicarinata_principe.txt"
SAMPLES="$METADIR/bicarinata_samples.txt"

FST_VCF="$VCFDIR/bicarinata_island_fst.vcf.gz"
PER_SITE="$OUTDIR/bicarinata_island_per_site"
WINDOWS="$OUTDIR/bicarinata_island_50kb"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$METADIR" "$VCFDIR" "$OUTDIR"

#Creating island sample lists
awk -F'\t' '
NR>1 &&
$2=="Archachatina_bicarinata" &&
$3=="Sao_Tome" {
    print $1
}
' "$METADATA" > "$SAO_TOME"

awk -F'\t' '
NR>1 &&
$2=="Archachatina_bicarinata" &&
$3=="Principe" {
    print $1
}
' "$METADATA" > "$PRINCIPE"

cat "$SAO_TOME" "$PRINCIPE" > "$SAMPLES"

#Keeping variable SNPs with at least 90 percent genotype completeness
vcftools \
--gzvcf "$INPUT_VCF" \
--keep "$SAMPLES" \
--max-missing 0.9 \
--mac 1 \
--recode \
--stdout |
bgzip -c > "$FST_VCF"

bcftools index -f "$FST_VCF"

#Calculating per-site FST
vcftools \
--gzvcf "$FST_VCF" \
--weir-fst-pop "$SAO_TOME" \
--weir-fst-pop "$PRINCIPE" \
--out "$PER_SITE"

#Calculating FST in non-overlapping 50 kb windows
vcftools \
--gzvcf "$FST_VCF" \
--weir-fst-pop "$SAO_TOME" \
--weir-fst-pop "$PRINCIPE" \
--fst-window-size 50000 \
--fst-window-step 50000 \
--out "$WINDOWS"

#Showing sample and SNP counts
echo "Sao Tome samples:"
wc -l < "$SAO_TOME"

echo "Principe samples:"
wc -l < "$PRINCIPE"

echo "Total samples:"
wc -l < "$SAMPLES"

echo "SNPs used:"
bcftools index -n "$FST_VCF"

#Deactivating Conda Environment
conda deactivate
