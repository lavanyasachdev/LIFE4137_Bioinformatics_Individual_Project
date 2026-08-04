#!/bin/bash
#SBATCH --partition=defq
#SBATCH --array=0-1%2
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64g
#SBATCH --time=24:00:00
#SBATCH --job-name=angsd_diversity
#SBATCH --output=../logs/out/slurm-%x-%A_%a.out
#SBATCH --error=../logs/err/slurm-%x-%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script estimates population genetic diversity for A. bicarinata
#Input: duplicate-removed BAM files and reference genome
#Output: folded SFS, per-site theta estimates and diversity summaries
#Required conda environment: snails_phylo

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"
BAMDIR="../data/bam"
OUTDIR="../angsd/island_diversity"

#Selecting island and samples
case "${SLURM_ARRAY_TASK_ID}" in
    0)
        ISLAND="sao_tome"
        SAMPLES=(MP11 MP12 MP20 MP21 MP23 MP26)
        ;;
    1)
        ISLAND="principe"
        SAMPLES=(MP13 MP14 MP15 MP17 MP22)
        ;;
    *)
        echo "ERROR: Unexpected array task ID: ${SLURM_ARRAY_TASK_ID}"
        exit 1
        ;;
esac

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails_phylo

#Creating output directory
mkdir -p "$OUTDIR/$ISLAND"

BAMLIST="$OUTDIR/$ISLAND/${ISLAND}_bamlist.txt"
PREFIX="$OUTDIR/$ISLAND/$ISLAND"

echo "Island: $ISLAND"
echo "Samples: ${SAMPLES[*]}"
echo "Output prefix: $PREFIX"

#Creating BAM list
> "$BAMLIST"

for SAMPLE in "${SAMPLES[@]}"
do
    BAM="$BAMDIR/${SAMPLE}.rmd.bam"

    if [ ! -f "$BAM" ]
    then
        echo "ERROR: Missing BAM file: $BAM"
        exit 1
    fi

    if [ ! -f "${BAM}.csi" ] && [ ! -f "${BAM}.bai" ]
    then
        echo "ERROR: Missing BAM index for: $BAM"
        exit 1
    fi

    echo "$BAM" >> "$BAMLIST"
done

echo "BAM list created:"
cat "$BAMLIST"

#Estimating site allele-frequency likelihoods
angsd \
-bam "$BAMLIST" \
-ref "$REF" \
-anc "$REF" \
-GL 1 \
-doSaf 1 \
-minMapQ 30 \
-minQ 30 \
-P 16 \
-out "$PREFIX"

#Estimating the folded site-frequency spectrum
realSFS \
"$PREFIX.saf.idx" \
-P 16 \
-fold 1 \
> "$PREFIX.sfs"

#Calculating per-site theta estimates
realSFS saf2theta \
"$PREFIX.saf.idx" \
-sfs "$PREFIX.sfs" \
-fold 1 \
-outname "$PREFIX"

#Summarising diversity by scaffold
thetaStat do_stat \
"$PREFIX.thetas.idx" \
-outnames "$PREFIX.scaffolds"

#Calculating diversity in 50 kb windows with a 10 kb step
thetaStat do_stat \
"$PREFIX.thetas.idx" \
-win 50000 \
-step 10000 \
-outnames "$PREFIX.50kb"

echo "ANGSD diversity analysis completed successfully for $ISLAND"

#Deactivating Conda Environment
conda deactivate
