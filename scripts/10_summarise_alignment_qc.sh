#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=01:00:00
#SBATCH --job-name=alignment_qc
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script combines mapping statistics, duplicate metrics and sample metadata
#Inputs: flagstat files, Picard duplicate metrics and sample metadata
#Outputs: alignment QC summary and sample mapping summary

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
METADATA="../metadata/sample_metadata.tsv"
BAMDIR="../data/bam"
OUTDIR="../results/tables"

QCOUT="$OUTDIR/alignment_qc_summary.tsv"
MAPOUT="$OUTDIR/sample_mapping_summary.tsv"

#Creating output directory
mkdir -p "$OUTDIR"

#Writing table header
printf "sample_id\tspecies\tlocation\tfamily\tchirality\ttotal_reads\tmapped_reads\tmapped_percent\tproperly_paired_reads\tproperly_paired_percent\tpercent_duplication\testimated_library_size\n" \
> "$QCOUT"

#Reading each sample from the metadata table
tail -n +2 "$METADATA" |
while IFS=$'\t' read -r SAMPLE SPECIES LOCATION FAMILY CHIRALITY LATITUDE LONGITUDE NOTES
do

    FLAGSTAT="$BAMDIR/${SAMPLE}.rmd.bam.flagstat"
    METRICS="$BAMDIR/${SAMPLE}.rmd.bam.metrics"

    #Extracting mapping statistics
    TOTAL=$(grep "in total" "$FLAGSTAT" | awk '{print $1}')
    MAPPED=$(grep -m 1 " mapped (" "$FLAGSTAT" | awk '{print $1}')
    MAPPED_PERCENT=$(grep -m 1 " mapped (" "$FLAGSTAT" |
        cut -d '(' -f2 | cut -d '%' -f1)

    PROPERLY_PAIRED=$(grep "properly paired" "$FLAGSTAT" | awk '{print $1}')
    PROPERLY_PAIRED_PERCENT=$(grep "properly paired" "$FLAGSTAT" |
        cut -d '(' -f2 | cut -d '%' -f1)

    #Extracting Picard duplicate metrics
    METRIC_LINE=$(grep -A 1 "^LIBRARY" "$METRICS" | tail -n 1)

    PERCENT_DUPLICATION=$(echo "$METRIC_LINE" | awk '{print $9}')
    LIBRARY_SIZE=$(echo "$METRIC_LINE" | awk '{print $10}')

    #Writing one row per sample
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$SAMPLE" "$SPECIES" "$LOCATION" "$FAMILY" "$CHIRALITY" \
        "$TOTAL" "$MAPPED" "$MAPPED_PERCENT" \
        "$PROPERLY_PAIRED" "$PROPERLY_PAIRED_PERCENT" \
        "$PERCENT_DUPLICATION" "$LIBRARY_SIZE" \
        >> "$QCOUT"

done

#Creating the shorter sample mapping table
cut -f1-8 "$QCOUT" > "$MAPOUT"

echo "Alignment QC summary:"
wc -l "$QCOUT"

echo "Sample mapping summary:"
wc -l "$MAPOUT"
