#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8g
#SBATCH --time=00:30:00
#SBATCH --job-name=run_phylo
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script runs phylogenetic analysis for Petriola, A. bicarinata,
#and Archachatina/Columna using IQ-TREE
#Input: PHYLIP alignments from Script 16
#Output: variable-site alignments and maximum-likelihood trees with branch support
#Required conda environment: snails_phylo

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
PHYDIR="../phylogeny"

PET_PHY="$PHYDIR/petriola.phy"
BIC_PHY="$PHYDIR/bicarinata.phy"
ARCH_PHY="$PHYDIR/archachatina_columna.phy"

PET_VAR="$PHYDIR/petriola.variable.phy"
BIC_VAR="$PHYDIR/bicarinata.variable.phy"
ARCH_VAR="$PHYDIR/archachatina_columna.variable.phy"

PET_CHECK="$PHYDIR/petriola_check"
BIC_CHECK="$PHYDIR/bicarinata_check"
ARCH_CHECK="$PHYDIR/archachatina_columna_check"

PET_TREE="$PHYDIR/petriola_MFP_ASC_bootstrap"
BIC_TREE="$PHYDIR/bicarinata_MFP_ASC_bootstrap"
ARCH_TREE="$PHYDIR/archachatina_columna_MFP_ASC_bootstrap"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails_phylo

#Creating output directory
mkdir -p "$PHYDIR"

#Checking site patterns in the Petriola alignment
iqtree \
-s "$PET_PHY" \
-st DNA \
-m JC \
-n 0 \
-alninfo \
-T 1 \
--prefix "$PET_CHECK" \
-redo

#Checking site patterns in the A. bicarinata alignment
iqtree \
-s "$BIC_PHY" \
-st DNA \
-m JC \
-n 0 \
-alninfo \
-T 1 \
--prefix "$BIC_CHECK" \
-redo

#Checking site patterns in the Archachatina/Columna alignment
iqtree \
-s "$ARCH_PHY" \
-st DNA \
-m JC \
-n 0 \
-alninfo \
-T 1 \
--prefix "$ARCH_CHECK" \
-redo

#Creating alignments containing only variable sites
python - \
"$PET_PHY" "$PET_CHECK.alninfo" "$PET_VAR" \
"$BIC_PHY" "$BIC_CHECK.alninfo" "$BIC_VAR" \
"$ARCH_PHY" "$ARCH_CHECK.alninfo" "$ARCH_VAR" << 'EOF'

import sys

def variable_sites(alignment, alninfo, output):

    classes = {}

    with open(alninfo) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2 and parts[0].isdigit():
                classes[int(parts[0])] = parts[1]

    with open(alignment) as f:
        f.readline()
        sequences = [line.split() for line in f if line.strip()]

    keep = [i - 1 for i, x in classes.items() if x in ("I", "U")]

    with open(output, "w") as f:
        f.write(f"{len(sequences)} {len(keep)}\n")

        for name, sequence in sequences:
            sequence = "".join(sequence[i] for i in keep)
            f.write(f"{name} {sequence}\n")


args = sys.argv[1:]

for i in range(0, len(args), 3):
    variable_sites(
        args[i],
        args[i + 1],
        args[i + 2]
    )

EOF

#Running Petriola phylogeny
iqtree \
-s "$PET_VAR" \
-st DNA \
-m MFP+ASC \
-alrt 1000 \
-B 1000 \
-bnni \
-seed 12345 \
-T 8 \
--prefix "$PET_TREE" \
-redo

#Running A. bicarinata phylogeny
iqtree \
-s "$BIC_VAR" \
-st DNA \
-m MFP+ASC \
-alrt 1000 \
-B 1000 \
-bnni \
-seed 12345 \
-T 8 \
--prefix "$BIC_TREE" \
-redo

#Running Archachatina/Columna phylogeny
iqtree \
-s "$ARCH_VAR" \
-st DNA \
-m MFP+ASC \
-alrt 1000 \
-B 1000 \
-bnni \
-seed 12345 \
-T 8 \
--prefix "$ARCH_TREE" \
-redo

#Deactivating Conda Environment
conda deactivate
