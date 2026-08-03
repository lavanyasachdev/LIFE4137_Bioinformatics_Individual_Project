#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=pet_final_candidates
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script keeps BLASTX hits spanning each SNP and makes the final candidate table
#Inputs: supported SNP table, SNP regions and raw BLASTX results
#Outputs: overlapping BLASTX hits, best hit per SNP and final candidate table
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
SNPS="../results/tables/fst/petriola/petriola_supported_fixed_snps.tsv"
REGIONS="../results/tables/fst/petriola/blast/petriola_supported_snp_regions.tsv"
BLAST="../results/tables/fst/petriola/blast/petriola_supported_snps_blastx.tsv"

OUTDIR="../results/tables/fst/petriola/blast"
OVERLAP="$OUTDIR/petriola_snp_overlapping_blastx.tsv"
BEST="$OUTDIR/petriola_best_overlapping_blastx.tsv"
FINAL="../results/tables/fst/petriola/petriola_final_candidate_snps.tsv"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails

#Creating output directory
mkdir -p "$OUTDIR"

#Keeping BLASTX alignments that span the SNP position
{
    printf "SNP_ID\tSNP_QUERY_POSITION\tSWISSPROT_ID\tANNOTATION\tPIDENT\tALIGNMENT_LENGTH\tQSTART\tQEND\tEVALUE\tBITSCORE\tQFRAME\n"

    awk '
    BEGIN {
        FS=OFS="\t"
    }

    NR==FNR {
        snp_position[$5]=$2-$3+1
        next
    }

    {
        start=$6
        end=$7

        if (start>end) {
            temp=start
            start=end
            end=temp
        }

        if (snp_position[$1]>=start && snp_position[$1]<=end) {
            print $1,snp_position[$1],$2,$3,$4,$5,$6,$7,$8,$9,$10
        }
    }
    ' "$REGIONS" "$BLAST"

} > "$OVERLAP"

#Keeping the highest-scoring overlapping hit for each SNP
{
    head -n 1 "$OVERLAP"

    tail -n +2 "$OVERLAP" |
    sort -t$'\t' -k1,1 -k10,10gr |
    awk -F'\t' '!seen[$1]++'

} > "$BEST"

#Combining supported SNPs with their best overlapping BLASTX hit
Rscript --vanilla - "$SNPS" "$BEST" "$FINAL" <<'EOF_R'

args <- commandArgs(trailingOnly=TRUE)

snps <- read.table(
  args[1],
  header=TRUE,
  sep="\t"
)

blast <- read.table(
  args[2],
  header=TRUE,
  sep="\t",
  quote="",
  comment.char=""
)

snps$SNP_ID <- paste(
  snps$CHROM,
  snps$POS,
  sep="_"
)

final <- merge(
  snps,
  blast,
  by="SNP_ID"
)

final$SUPPORT_ORDER <- ifelse(
  final$SUPPORT=="strong",
  2,
  1
)

final <- final[
  order(
    -final$SUPPORT_ORDER,
    -final$MIN_GQ,
    -final$MIN_DP,
    -final$BITSCORE
  ),
]

final$SUPPORT_ORDER <- NULL

write.table(
  final,
  args[3],
  sep="\t",
  row.names=FALSE,
  quote=FALSE
)

cat("Final candidates:", nrow(final), "\n")
cat("Strong candidates:", sum(final$SUPPORT=="strong"), "\n")
cat("Moderate candidates:", sum(final$SUPPORT=="moderate"), "\n")

EOF_R

echo "Supported SNPs:"
awk 'END {print NR-1}' "$SNPS"

echo "Overlapping BLASTX alignments:"
awk 'END {print NR-1}' "$OVERLAP"

echo "SNPs with an overlapping BLASTX hit:"
awk 'END {print NR-1}' "$BEST"

#Deactivating Conda Environment
conda deactivate
