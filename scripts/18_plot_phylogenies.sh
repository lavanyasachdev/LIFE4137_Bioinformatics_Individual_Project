#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=00:30:00
#SBATCH --job-name=plot_phylo
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script roots and plots the final phylogenetic trees
#Input: IQ-TREE tree files and sample metadata
#Output: rooted trees and final PNG/PDF figures
#Required conda environment: snails_phylo

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
PHYDIR="../phylogeny"
OUTDIR="../results/trees"
METADATA="../metadata/sample_metadata.tsv"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails_phylo

#Creating output directory
mkdir -p "$OUTDIR"

Rscript - "$PHYDIR" "$OUTDIR" "$METADATA" << 'EOF'

library(ape)
library(phangorn)

args <- commandArgs(trailingOnly = TRUE)

phydir <- args[1]
outdir <- args[2]
metadata <- read.table(args[3], header=TRUE, sep="\t", stringsAsFactors=FALSE)


#Petriola
pet <- read.tree(file.path(phydir, "petriola_MFP_ASC_bootstrap.treefile"))
pet <- root(pet, outgroup=c("MP8","MP16"), resolve.root=TRUE, edgelabel=TRUE)
pet <- ladderize(pet)

write.tree(pet, file.path(phydir, "petriola_MFP_ASC_bootstrap.rooted.treefile"))

x <- metadata[match(pet$tip.label, metadata$sample_id), ]
cols <- ifelse(x$chirality=="dextral", "red", "blue")
support <- which(grepl("/", pet$node.label, fixed=TRUE))

pet$tip.label <- paste(
    x$sample_id,
    gsub("_"," ",x$species),
    gsub("_"," ",x$location),
    x$chirality,
    sep=" | "
)

png(file.path(outdir, "petriola_tree.png"), 4200, 2800, res=300)
par(mar=c(2,2,4,12))
plot(pet, tip.color=cols, cex=0.75)
nodelabels(pet$node.label[support],
           node=length(pet$tip.label)+support,
           frame="none", cex=0.6)
title("Petriola SNP phylogeny")
legend("topright", c("dextral","sinistral"),
       text.col=c("red","blue"), bty="n")
dev.off()

pdf(file.path(outdir, "petriola_tree.pdf"), 14, 9)
par(mar=c(2,2,4,12))
plot(pet, tip.color=cols, cex=0.75)
nodelabels(pet$node.label[support],
           node=length(pet$tip.label)+support,
           frame="none", cex=0.6)
title("Petriola SNP phylogeny")
legend("topright", c("dextral","sinistral"),
       text.col=c("red","blue"), bty="n")
dev.off()


#A. bicarinata
bic <- read.tree(file.path(phydir, "bicarinata_MFP_ASC_bootstrap.treefile"))
bic <- midpoint(bic, node.labels="support")
bic <- ladderize(bic)

write.tree(bic, file.path(phydir, "bicarinata_MFP_ASC_bootstrap.midpoint_rooted.treefile"))

x <- metadata[match(bic$tip.label, metadata$sample_id), ]
cols <- ifelse(grepl("Prin", x$location, ignore.case=TRUE),
               "darkorange", "steelblue")
support <- which(grepl("/", bic$node.label, fixed=TRUE))

bic$tip.label <- paste(
    x$sample_id,
    gsub("_"," ",x$species),
    gsub("_"," ",x$location),
    x$chirality,
    sep=" | "
)

png(file.path(outdir, "bicarinata_tree.png"), 4200, 3000, res=300)
par(mar=c(2,2,4,12))
plot(bic, tip.color=cols, cex=0.65)
nodelabels(bic$node.label[support],
           node=length(bic$tip.label)+support,
           frame="none", cex=0.55)
title("A. bicarinata SNP phylogeny")
legend("topleft", c("Sao Tome","Principe"),
       text.col=c("steelblue","darkorange"), bty="n")
dev.off()

pdf(file.path(outdir, "bicarinata_tree.pdf"), 14, 10)
par(mar=c(2,2,4,12))
plot(bic, tip.color=cols, cex=0.65)
nodelabels(bic$node.label[support],
           node=length(bic$tip.label)+support,
           frame="none", cex=0.55)
title("A. bicarinata SNP phylogeny")
legend("topleft", c("Sao Tome","Principe"),
       text.col=c("steelblue","darkorange"), bty="n")
dev.off()


#Archachatina and Columna
arch <- read.tree(file.path(phydir, "archachatina_columna_MFP_ASC_bootstrap.treefile"))
arch <- midpoint(arch, node.labels="support")
arch <- ladderize(arch)

write.tree(arch, file.path(phydir, "archachatina_columna_MFP_ASC_bootstrap.midpoint_rooted.treefile"))

x <- metadata[match(arch$tip.label, metadata$sample_id), ]

cols <- ifelse(
    x$species=="Archachatina_bicarinata", "steelblue",
    ifelse(x$species=="Archachatina_marginata", "darkorange", "forestgreen")
)

support <- which(grepl("/", arch$node.label, fixed=TRUE))

arch$tip.label <- paste(
    x$sample_id,
    gsub("_"," ",x$species),
    gsub("_"," ",x$location),
    x$chirality,
    sep=" | "
)

png(file.path(outdir, "archachatina_columna_tree.png"), 4200, 3400, res=300)
par(mar=c(2,2,4,12))
plot(arch, use.edge.length=FALSE, tip.color=cols, cex=0.6)
nodelabels(arch$node.label[support],
           node=length(arch$tip.label)+support,
           frame="none", cex=0.5)
title("Archachatina and Columna SNP phylogeny")
legend("topleft",
       c("A. bicarinata","A. marginata","Columna columna"),
       text.col=c("steelblue","darkorange","forestgreen"),
       bty="n")
dev.off()

pdf(file.path(outdir, "archachatina_columna_tree.pdf"), 14, 11)
par(mar=c(2,2,4,12))
plot(arch, use.edge.length=FALSE, tip.color=cols, cex=0.6)
nodelabels(arch$node.label[support],
           node=length(arch$tip.label)+support,
           frame="none", cex=0.5)
title("Archachatina and Columna SNP phylogeny")
legend("topleft",
       c("A. bicarinata","A. marginata","Columna columna"),
       text.col=c("steelblue","darkorange","forestgreen"),
       bty="n")
dev.off()

EOF

#Deactivating Conda Environment
conda deactivate
