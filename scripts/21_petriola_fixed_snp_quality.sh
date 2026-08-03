#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=pet_snp_quality
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script checks genotype support for fixed P. marmorea SNPs
#Inputs: fixed SNP table and filtered Petriola VCF
#Outputs: genotype, quality and supported SNP tables
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
VCF="../data/vcf/group_calls/petriola.filtered.vcf.gz"
SNPS="../results/tables/fst/petriola/petriola_fixed_snps.tsv"

OUTDIR="../results/tables/fst/petriola"
POSITIONS="$OUTDIR/petriola_fixed_snp_positions.tsv"
GENOTYPES="$OUTDIR/petriola_fixed_snp_genotypes.tsv"
QUALITY="$OUTDIR/petriola_fixed_snp_quality.tsv"
SUPPORTED="$OUTDIR/petriola_supported_fixed_snps.tsv"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p "$OUTDIR"

#Making a position list
awk 'NR>1 {print $1"\t"$2}' \
"$SNPS" > "$POSITIONS"

#Extracting genotype information
{
    printf "CHROM\tPOS\tREF\tALT\tMP2_GT\tMP2_DP\tMP2_GQ\tMP2_AD\tMP24_GT\tMP24_DP\tMP24_GQ\tMP24_AD\tMP6_GT\tMP6_DP\tMP6_GQ\tMP6_AD\tMP25_GT\tMP25_DP\tMP25_GQ\tMP25_AD\n"

    bcftools query \
    -R "$POSITIONS" \
    -s MP2,MP24,MP6,MP25 \
    -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%GQ\t%AD]\n' \
    "$VCF"

} > "$GENOTYPES"

#Summarising genotype quality and support
awk '
BEGIN {
    FS=OFS="\t"
    print "CHROM","POS","REF","ALT","MP2_GT","MP24_GT","MP6_GT","MP25_GT","MIN_DP","MIN_GQ","SEGREGATION_PATTERN","SUPPORT"
}

NR>1 {
    min_dp=$6
    if ($10<min_dp) min_dp=$10
    if ($14<min_dp) min_dp=$14
    if ($18<min_dp) min_dp=$18

    min_gq=$7
    if ($11<min_gq) min_gq=$11
    if ($15<min_gq) min_gq=$15
    if ($19<min_gq) min_gq=$19

    pattern="other"

    if (($5=="0/0" && $9=="0/0" && $13=="1/1" && $17=="1/1") || ($5=="1/1" && $9=="1/1" && $13=="0/0" && $17=="0/0")) pattern="fixed_opposite_homozygous"

    support="weak"

    if (min_dp>=3 && min_gq>=10) support="moderate"
    if (min_dp>=5 && min_gq>=20) support="strong"

    print $1,$2,$3,$4,$5,$9,$13,$17,min_dp,min_gq,pattern,support
}
' "$GENOTYPES" > "$QUALITY"

#Keeping moderate and strong supported SNPs for BLASTX
awk -F'\t' '
BEGIN {
    OFS="\t"
}

NR==1 || ($11=="fixed_opposite_homozygous" && $12!="weak") {
    print
}
' "$QUALITY" > "$SUPPORTED"

#Showing output counts
echo "All fixed SNPs:"
awk 'NR>1 {n++} END {print n+0}' "$QUALITY"

echo "Strong supported SNPs:"
awk -F'\t' 'NR>1 && $12=="strong" {n++} END {print n+0}' "$QUALITY"

echo "Moderate supported SNPs:"
awk -F'\t' 'NR>1 && $12=="moderate" {n++} END {print n+0}' "$QUALITY"

echo "Weak SNPs:"
awk -F'\t' 'NR>1 && $12=="weak" {n++} END {print n+0}' "$QUALITY"

echo "SNPs retained for BLASTX:"
awk 'NR>1 {n++} END {print n+0}' "$SUPPORTED"

#Deactivating Conda Environment
conda deactivate
