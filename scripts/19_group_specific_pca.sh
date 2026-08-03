#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12g
#SBATCH --time=02:00:00
#SBATCH --job-name=group_pca
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script runs PCA for Petriola and A. bicarinata
#Complete SNPs are retained and thinned to one SNP every 10 kb
#Inputs: filtered group VCFs and sample metadata
#Outputs: PCA results, summary tables and plots
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
PET_VCF="../data/vcf/group_calls/petriola.filtered.vcf.gz"
ARCH_VCF="../data/vcf/group_calls/archachatina_columna.filtered.vcf.gz"
METADATA="../metadata/sample_metadata.tsv"

VCFDIR="../data/vcf/pca"
METADIR="../metadata/pca"
TABLEDIR="../results/tables/pca"
FIGDIR="../results/figures/pca"

PET_COMPLETE="$VCFDIR/petriola.complete.vcf.gz"
PET_THIN="$VCFDIR/petriola.complete.thin10kb.vcf.gz"

BIC_SAMPLES="$METADIR/bicarinata_samples.txt"
BIC_VCF="$VCFDIR/bicarinata.vcf.gz"
BIC_COMPLETE="$VCFDIR/bicarinata.complete.vcf.gz"
BIC_THIN="$VCFDIR/bicarinata.complete.thin10kb.vcf.gz"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$VCFDIR"
mkdir -p "$METADIR"
mkdir -p "$TABLEDIR"
mkdir -p "$FIGDIR"

#Petriola PCA

#Keeping complete SNPs
vcftools \
--gzvcf "$PET_VCF" \
--max-missing 1 \
--recode \
--stdout |
bgzip -c > "$PET_COMPLETE"

bcftools index -f "$PET_COMPLETE"

#Thinning to one SNP every 10 kb
vcftools \
--gzvcf "$PET_COMPLETE" \
--thin 10000 \
--recode \
--stdout |
bgzip -c > "$PET_THIN"

bcftools index -f "$PET_THIN"

#Calculating allele frequencies
plink2 \
--vcf "$PET_THIN" \
--double-id \
--allow-extra-chr \
--set-missing-var-ids @:# \
--freq \
--threads 2 \
--out "$TABLEDIR/petriola_freq"

#Running PCA
plink2 \
--vcf "$PET_THIN" \
--double-id \
--allow-extra-chr \
--set-missing-var-ids @:# \
--read-freq "$TABLEDIR/petriola_freq.afreq" \
--pca 5 \
--threads 2 \
--out "$TABLEDIR/petriola_pca"

#A. bicarinata PCA

#Making the sample list
awk -F'\t' \
'NR>1 && $2=="Archachatina_bicarinata" {print $1}' \
"$METADATA" > "$BIC_SAMPLES"

#Subsetting the VCF
bcftools view \
-S "$BIC_SAMPLES" \
-Oz \
-o "$BIC_VCF" \
"$ARCH_VCF"

bcftools index -f "$BIC_VCF"

#Keeping complete variable SNPs
vcftools \
--gzvcf "$BIC_VCF" \
--max-missing 1 \
--mac 1 \
--recode \
--stdout |
bgzip -c > "$BIC_COMPLETE"

bcftools index -f "$BIC_COMPLETE"

#Thinning to one SNP every 10 kb
vcftools \
--gzvcf "$BIC_COMPLETE" \
--thin 10000 \
--recode \
--stdout |
bgzip -c > "$BIC_THIN"

bcftools index -f "$BIC_THIN"

#Calculating allele frequencies
plink2 \
--vcf "$BIC_THIN" \
--double-id \
--allow-extra-chr \
--set-missing-var-ids @:# \
--freq \
--threads 2 \
--out "$TABLEDIR/bicarinata_freq"

#Running PCA
plink2 \
--vcf "$BIC_THIN" \
--double-id \
--allow-extra-chr \
--set-missing-var-ids @:# \
--read-freq "$TABLEDIR/bicarinata_freq.afreq" \
--pca 10 \
--threads 2 \
--out "$TABLEDIR/bicarinata_pca"

#Plotting PCA results
Rscript --vanilla - "$METADATA" "$TABLEDIR" "$FIGDIR" <<'EOF'

args <- commandArgs(trailingOnly=TRUE)

library(ggplot2)
library(ggrepel)

metadata <- read.table(
  args[1],
  header=TRUE,
  sep="\t"
)

#Petriola PCA
pet <- read.table(
  file.path(args[2], "petriola_pca.eigenvec"),
  header=TRUE,
  comment.char="",
  check.names=FALSE
)

names(pet)[1:2] <- c("FID", "IID")

pet_eigen <- scan(
  file.path(args[2], "petriola_pca.eigenval"),
  quiet=TRUE
)

pet_percent <- pet_eigen / sum(pet_eigen) * 100

pet <- merge(
  pet,
  metadata,
  by.x="IID",
  by.y="sample_id"
)

write.table(
  pet,
  file.path(args[2], "petriola_pca_with_metadata.tsv"),
  sep="\t",
  row.names=FALSE,
  quote=FALSE
)

pet_plot <- ggplot(
  pet,
  aes(
    x=PC1,
    y=PC2,
    colour=species,
    shape=chirality
  )
) +
  geom_point(size=4) +
  geom_text_repel(
    aes(label=IID),
    colour="black",
    size=3
  ) +
  theme_bw() +
  labs(
    title=expression(italic("Petriola") ~ "PCA"),
    x=paste0("PC1 (", round(pet_percent[1], 1), "%)"),
    y=paste0("PC2 (", round(pet_percent[2], 1), "%)")
  )

ggsave(
  file.path(args[3], "petriola_PCA.png"),
  pet_plot,
  width=8,
  height=6,
  dpi=300
)

#A. bicarinata PCA
bic <- read.table(
  file.path(args[2], "bicarinata_pca.eigenvec"),
  header=TRUE,
  comment.char="",
  check.names=FALSE
)

names(bic)[1:2] <- c("FID", "IID")

bic_eigen <- scan(
  file.path(args[2], "bicarinata_pca.eigenval"),
  quiet=TRUE
)

bic_percent <- bic_eigen / sum(bic_eigen) * 100

bic <- merge(
  bic,
  metadata,
  by.x="IID",
  by.y="sample_id"
)

write.table(
  bic,
  file.path(args[2], "bicarinata_pca_with_metadata.tsv"),
  sep="\t",
  row.names=FALSE,
  quote=FALSE
)

bic_plot <- ggplot(
  bic,
  aes(
    x=PC1,
    y=PC2,
    colour=location
  )
) +
  geom_point(size=4) +
  geom_text_repel(
    aes(label=IID),
    colour="black",
    size=3
  ) +
  theme_bw() +
  labs(
    title=expression(italic("A. bicarinata") ~ "PCA by island"),
    x=paste0("PC1 (", round(bic_percent[1], 1), "%)"),
    y=paste0("PC2 (", round(bic_percent[2], 1), "%)")
  )

ggsave(
  file.path(args[3], "bicarinata_PCA.png"),
  bic_plot,
  width=8,
  height=6,
  dpi=300
)

#Saving PCA summary
summary <- data.frame(
  dataset=c("Petriola", "A_bicarinata"),
  sample_count=c(nrow(pet), nrow(bic)),
  PC1_percent=c(pet_percent[1], bic_percent[1]),
  PC2_percent=c(pet_percent[2], bic_percent[2])
)

write.table(
  summary,
  file.path(args[2], "pca_summary.tsv"),
  sep="\t",
  row.names=FALSE,
  quote=FALSE
)

EOF

echo "Petriola complete SNPs:"
bcftools index -n "$PET_COMPLETE"

echo "Petriola thinned SNPs:"
bcftools index -n "$PET_THIN"

echo "A. bicarinata complete SNPs:"
bcftools index -n "$BIC_COMPLETE"

echo "A. bicarinata thinned SNPs:"
bcftools index -n "$BIC_THIN"

echo "PCA summary:"
cat "$TABLEDIR/pca_summary.tsv"

#Deactivating Conda Environment
conda deactivate
