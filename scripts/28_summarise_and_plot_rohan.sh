#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=rohan_summary
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script summarises the final ROHan results and plots effective coverage against theta
#Inputs: individual ROHan outputs and sample metadata
#Outputs: final ROHan summary table and coverage-versus-theta plot
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
ROHANDIR="../rohan/final"
METADATA="../metadata/sample_metadata.tsv"

TABLEDIR="../results/tables/rohan"
FIGDIR="../results/figures/rohan"

TABLE="$TABLEDIR/rohan_final_summary.tsv"
PLOT="$FIGDIR/rohan_coverage_vs_theta.png"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directories
mkdir -p "$TABLEDIR" "$FIGDIR"

#Writing table header
printf "sample_id\tspecies\tlocation\trohan_effective_coverage\ttheta_outside_roh\tn_roh\ttotal_roh_bp\troh_percent\tmean_roh_length\tlongest_roh\n" \
> "$TABLE"

#Reading metadata for the samples included in ROHan
awk -F'\t' 'NR>1 && ($2=="Archachatina_bicarinata" || $2=="Archachatina_marginata" || $2=="Columna_columna") {print $1"\t"$2"\t"$3}' \
"$METADATA" |
while IFS=$'\t' read -r SAMPLE SPECIES LOCATION
do
    SUMMARY="$ROHANDIR/$SAMPLE/$SAMPLE.summary.txt"
    RGINFO="$ROHANDIR/$SAMPLE/$SAMPLE.rginfo.gz"
    ROHFILE="$ROHANDIR/$SAMPLE/$SAMPLE.mid.hmmrohl.gz"

    EFFECTIVE_COVERAGE=$(zcat "$RGINFO" | head -n 1)

    THETA=$(grep "^Genome-wide theta outside ROH:" "$SUMMARY" |
        cut -f2 |
        awk '{print $1}')

    ROH_PERCENT=$(grep "^Segments in ROH(%)" "$SUMMARY" |
        cut -f2 |
        awk '{print $1}')

    ROH_VALUES=$(zcat "$ROHFILE" | awk '
    $1 ~ /^[0-9]+$/ {
        number++
        total+=$5

        if ($5>longest) {
            longest=$5
        }
    }

    END {
        if (number>0) {
            print number, total, total/number, longest
        } else {
            print 0, 0, 0, 0
        }
    }')

    read -r N_ROH TOTAL_ROH MEAN_ROH LONGEST_ROH <<< "$ROH_VALUES"

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.0f\t%s\n" \
        "$SAMPLE" \
        "$SPECIES" \
        "$LOCATION" \
        "$EFFECTIVE_COVERAGE" \
        "$THETA" \
        "$N_ROH" \
        "$TOTAL_ROH" \
        "$ROH_PERCENT" \
        "$MEAN_ROH" \
        "$LONGEST_ROH" \
        >> "$TABLE"

done

#Plotting ROHan effective coverage against theta
Rscript --vanilla - "$TABLE" "$PLOT" <<'EOF_R'

args <- commandArgs(trailingOnly=TRUE)

library(ggplot2)
library(ggrepel)

rohan <- read.table(
  args[1],
  header=TRUE,
  sep="\t"
)

plot <- ggplot(
  rohan,
  aes(
    x=rohan_effective_coverage,
    y=theta_outside_roh
  )
) +
  geom_point(size=2) +
  geom_text_repel(
    aes(label=sample_id),
    size=3,
    box.padding=0.4,
    point.padding=0.3,
    min.segment.length=0,
    max.overlaps=Inf,
    seed=1
  ) +
  labs(
    title="ROHan effective coverage and heterozygosity",
    x="ROHan effective coverage",
    y="Theta outside ROH"
  ) +
  theme_bw()

ggsave(
  args[2],
  plot,
  width=8,
  height=5,
  dpi=300
)

EOF_R

echo "Samples summarised:"
awk 'END {print NR-1}' "$TABLE"

echo "Samples with detected ROH:"
awk -F'\t' 'NR>1 && $6>0 {print $1, $6, $7}' "$TABLE"

echo "ROHan plot:"
ls -lh "$PLOT"

#Deactivating Conda Environment
conda deactivate
