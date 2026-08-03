#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=pet_snp_plot
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script plots individual SNP FST values for P. marmorea
#Input: per-site FST, fixed SNP quality table and reference index
#Output: individual SNP plot and top 10 supported SNP table
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
FST="../results/tables/fst/petriola/petriola_marmorea_dextral_vs_sinistral.weir.fst"
QUALITY="../results/tables/fst/petriola/petriola_fixed_snp_quality.tsv"
FAI="../reference/GCA_009760885.1_ASM976088v1_genomic.fna.fai"

TOP="../results/tables/fst/petriola/petriola_top10_supported_fixed_snps.tsv"
PLOT="../results/figures/fst/petriola_individual_snp_manhattan.png"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p ../results/tables/fst/petriola
mkdir -p ../results/figures/fst

#Keeping the 10 fixed SNPs with the highest minimum GQ and DP
{
    printf "LABEL\t"
    head -n 1 "$QUALITY"

    tail -n +2 "$QUALITY" |
    sort -t$'\t' -k10,10nr -k9,9nr |
    head -n 10 |
    awk 'BEGIN {FS=OFS="\t"} {print "S" NR,$0}'
} > "$TOP"

#Plotting individual SNP FST
Rscript --vanilla - "$FST" "$FAI" "$TOP" "$PLOT" <<'EOF'

args <- commandArgs(trailingOnly=TRUE)

library(ggplot2)

fst <- read.table(
  args[1],
  header=TRUE,
  sep="\t",
  na.strings="nan"
)

colnames(fst)[3] <- "FST"
fst <- fst[is.finite(fst$FST), ]

ref <- read.table(args[2])
ref <- ref[ref$V1 %in% fst$CHROM, 1:2]
ref$OFFSET <- c(0, head(cumsum(ref$V2), -1))

fst$POSITION <- fst$POS +
  ref$OFFSET[match(fst$CHROM, ref$V1)]

top <- read.table(
  args[3],
  header=TRUE,
  sep="\t"
)

top$POSITION <- fst$POSITION[
  match(
    paste(top$CHROM, top$POS),
    paste(fst$CHROM, fst$POS)
  )
]

top$FST <- 1

plot <- ggplot(
  fst,
  aes(x=POSITION/1000000, y=FST)
) +
  geom_point(size=0.2, alpha=0.3) +
  geom_point(
    data=fst[fst$FST == 1, ],
    colour="red",
    size=0.6
  ) +
  geom_text(
    data=top,
    aes(label=LABEL),
    vjust=-0.6,
    size=3
  ) +
  labs(
    title="Per-site FST between dextral and sinistral P. marmorea",
    subtitle="Fixed SNPs are highlighted; S1–S10 have the strongest genotype support",
    x="Cumulative genomic position (Mb)",
    y="FST"
  ) +
  theme_bw()

ggsave(
  args[4],
  plot,
  width=11,
  height=5,
  dpi=300
)

EOF

#Deactivating Conda Environment
conda deactivate
