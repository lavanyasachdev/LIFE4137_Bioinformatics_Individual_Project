#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16g
#SBATCH --time=04:00:00
#SBATCH --job-name=pet_snp_blast
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script runs BLASTX for supported fixed P. marmorea SNPs
#Input: supported SNP table and reference genome
#Output: SNP regions, extracted sequences and BLASTX alignments
#Required conda environment: snails

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
SNPS="../results/tables/fst/petriola/petriola_supported_fixed_snps.tsv"
REF="../reference/GCA_009760885.1_ASM976088v1_genomic.fna"
DATABASE="/share/snailomics/blast/swissprot/swissprot_db"

OUTDIR="../results/tables/fst/petriola/blast"
REGIONS="$OUTDIR/petriola_supported_snp_regions.tsv"
FASTA="$OUTDIR/petriola_supported_snp_sequences.fa"
BLAST="$OUTDIR/petriola_supported_snps_blastx.tsv"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails
module load blast-uoneasy/2.14.1-gompi-2023a

#Creating output directory
mkdir -p "$OUTDIR"

#Making regions 1 kb either side of each SNP
awk '
BEGIN {
    FS=OFS="\t"
}

NR==FNR {
    contig_length[$1]=$2
    next
}

FNR>1 {
    start=$2-1000
    end=$2+1000

    if (start<1) start=1
    if (end>contig_length[$1]) end=contig_length[$1]

    print $1,$2,start,end,$1"_"$2
}
' "${REF}.fai" "$SNPS" > "$REGIONS"

#Extracting candidate sequences
> "$FASTA"

while IFS=$'\t' read -r CHROM POS START END ID
do
    samtools faidx \
    "$REF" \
    "${CHROM}:${START}-${END}" |
    sed "1s/.*/>${ID}/" \
    >> "$FASTA"

done < "$REGIONS"

#Running BLASTX against Swiss-Prot
blastx \
-query "$FASTA" \
-db "$DATABASE" \
-evalue 1e-5 \
-max_target_seqs 10 \
-num_threads "$SLURM_CPUS_PER_TASK" \
-seg yes \
-outfmt "6 qseqid sseqid stitle pident length qstart qend evalue bitscore qframe" \
> "$BLAST"

#Showing output counts
echo "Supported SNP regions:"
wc -l < "$REGIONS"

echo "Extracted sequences:"
grep -c "^>" "$FASTA"

echo "BLASTX alignments:"
wc -l < "$BLAST"

#Deactivating Conda Environment
conda deactivate
