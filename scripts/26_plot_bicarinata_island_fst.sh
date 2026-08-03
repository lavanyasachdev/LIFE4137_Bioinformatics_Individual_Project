#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=bic_fst_plot
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script plots 50 kb FST between A. bicarinata islands
#Input: windowed FST results and reference index
#Output: FST plot and top five window table
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
FST="../results/tables/fst/bicarinata/bicarinata_island_50kb.windowed.weir.fst"
FAI="../reference/GCA_009760885.1_ASM976088v1_genomic.fna.fai"

TABLEDIR="../results/tables/fst/bicarinata"
FIGDIR="../results/figures/fst"

TOP="$TABLEDIR/bicarinata_top5_50kb_fst_windows.tsv"
PLOT="$FIGDIR/bicarinata_50kb_fst_manhattan.png"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$TABLEDIR" "$FIGDIR"

Rscript --vanilla - \
"$FST" \
"$FAI" \
"$TOP" \
"$PLOT" <<'EOF_R'

args <- commandArgs(trailingOnly=TRUE)

library(ggplot2)
library(ggrepel)

#Reading input files
fst <- read.table(
  args[1],
  header=TRUE,
  sep="\t"
)

ref <- read.table(
  args[2],
  header=FALSE,
  sep="\t"
)

#Keeping windows with at least 10 SNPs and finite FST
fst <- fst[
  is.finite(fst$WEIGHTED_FST) &
  fst$N_VARIANTS >= 10,
]

#Calculating cumulative genomic positions
ref <- ref[, 1:2]
colnames(ref) <- c("CHROM", "LENGTH")

ref$OFFSET <- c(
  0,
  head(cumsum(ref$LENGTH), -1)
)

fst$MIDPOINT <- (
  fst$BIN_START + fst$BIN_END
) / 2

fst$POSITION <- (
  fst$MIDPOINT +
  ref$OFFSET[match(fst$CHROM, ref$CHROM)]
)

#Selecting the five strongest windows
top <- fst[
  order(fst$WEIGHTED_FST, decreasing=TRUE),
][1:5, ]

top$LABEL <- paste0(
  top$CHROM,
  "\n",
  sprintf("%.2f", top$BIN_START / 1000000),
  "-",
  sprintf("%.2f", top$BIN_END / 1000000),
  " Mb\nFST = ",
  round(top$WEIGHTED_FST, 3)
)

write.table(
  top,
  args[3],
  sep="\t",
  row.names=FALSE,
  quote=FALSE
)

#Making the genome-wide FST plot
plot <- ggplot(
  fst,
  aes(
    x=POSITION / 1000000,
    y=WEIGHTED_FST
  )
) +
  geom_point(
    size=0.4,
    alpha=0.5
  ) +
  geom_point(
    data=top,
    size=1.8
  ) +
  geom_text_repel(
    data=top,
    aes(label=LABEL),
    size=2.8,
    box.padding=0.5,
    point.padding=0.4,
    min.segment.length=0,
    max.overlaps=Inf,
    seed=1
  ) +
  scale_y_continuous(
    expand=expansion(
      mult=c(0.05, 0.25)
    )
  ) +
  labs(
    title="Genomic differentiation between A. bicarinata islands",
    subtitle="Non-overlapping 50 kb windows containing at least 10 SNPs",
    x="Cumulative genomic position (Mb)",
    y="Weighted FST"
  ) +
  theme_bw()

ggsave(
  args[4],
  plot,
  width=11,
  height=6,
  dpi=300
)

cat("Windows retained:", nrow(fst), "\n")
cat("Maximum weighted FST:", max(fst$WEIGHTED_FST), "\n")
cat("Windows labelled:", nrow(top), "\n")

EOF_R

#Deactivating Conda Environment
conda deactivate
