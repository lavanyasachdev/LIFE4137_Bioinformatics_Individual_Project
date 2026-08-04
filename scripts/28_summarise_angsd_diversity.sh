#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8g
#SBATCH --time=01:00:00
#SBATCH --job-name=angsd_summary
#SBATCH --output=../logs/out/slurm-%x-%j.out
#SBATCH --error=../logs/err/slurm-%x-%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=username@nottingham.ac.uk

#this script summarises ANGSD diversity estimates for A. bicarinata
#Input: ANGSD scaffold and 50 kb thetaStat outputs
#Output: island-level diversity summary and window-level diversity table
#Required conda environment: snails_phylo

#Setting directories
#UPDATE PATH BASED ON YOUR SYSTEM
INPUTDIR="../angsd/island_diversity"
OUTDIR="../results/tables/angsd"

#Activating Conda Environment
source $HOME/.bash_profile
conda activate snails_phylo

mkdir -p "$OUTDIR"

Rscript - "$INPUTDIR" "$OUTDIR" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)

input_dir <- args[1]
output_dir <- args[2]

populations <- data.frame(
    population = c("São Tomé", "Príncipe"),
    folder = c("sao_tome", "principe"),
    sample_count = c(6, 5),
    stringsAsFactors = FALSE
)

summary_results <- list()
window_results <- list()

for (i in seq_len(nrow(populations))) {

    population <- populations$population[i]
    folder <- populations$folder[i]
    sample_count <- populations$sample_count[i]

    scaffold_file <- file.path(
        input_dir,
        folder,
        paste0(folder, ".scaffolds.pestPG")
    )

    window_file <- file.path(
        input_dir,
        folder,
        paste0(folder, ".50kb.pestPG")
    )

    if (!file.exists(scaffold_file)) {
        stop(paste("Missing scaffold file:", scaffold_file))
    }

    if (!file.exists(window_file)) {
        stop(paste("Missing window file:", window_file))
    }

    scaffolds <- read.delim(
        scaffold_file,
        header = TRUE,
        check.names = FALSE,
        comment.char = ""
    )

    windows <- read.delim(
        window_file,
        header = TRUE,
        check.names = FALSE,
        comment.char = ""
    )

    required_columns <- c(
        "Chr", "WinCenter", "tW", "tP", "Tajima", "nSites"
    )

    if (!all(required_columns %in% colnames(scaffolds))) {
        stop(paste("Unexpected columns in:", scaffold_file))
    }

    if (!all(required_columns %in% colnames(windows))) {
        stop(paste("Unexpected columns in:", window_file))
    }

    scaffolds <- scaffolds[
        is.finite(scaffolds$tW) &
        is.finite(scaffolds$tP) &
        is.finite(scaffolds$nSites) &
        scaffolds$nSites > 0,
    ]

    windows <- windows[
        is.finite(windows$tW) &
        is.finite(windows$tP) &
        is.finite(windows$Tajima) &
        is.finite(windows$nSites) &
        windows$nSites > 0,
    ]

    total_sites <- sum(scaffolds$nSites)
    total_theta_w <- sum(scaffolds$tW)
    total_theta_pi <- sum(scaffolds$tP)

    theta_w_per_site <- total_theta_w / total_sites
    theta_pi_per_site <- total_theta_pi / total_sites

    windows$population <- population
    windows$thetaW_per_site <- windows$tW / windows$nSites
    windows$pi_per_site <- windows$tP / windows$nSites

    summary_results[[i]] <- data.frame(
        Population = population,
        Samples = sample_count,
        Scaffolds = nrow(scaffolds),
        Effective_sites = total_sites,
        ThetaW_per_site = theta_w_per_site,
        Pi_per_site = theta_pi_per_site,
        Windows_50kb = nrow(windows),
        Median_window_TajimaD = median(windows$Tajima),
        TajimaD_Q1 = unname(quantile(windows$Tajima, 0.25)),
        TajimaD_Q3 = unname(quantile(windows$Tajima, 0.75)),
        stringsAsFactors = FALSE
    )

    window_results[[i]] <- windows[
        ,
        c(
            "population",
            "Chr",
            "WinCenter",
            "tW",
            "tP",
            "Tajima",
            "nSites",
            "thetaW_per_site",
            "pi_per_site"
        )
    ]
}

summary_table <- do.call(rbind, summary_results)
window_table <- do.call(rbind, window_results)

write.table(
    summary_table,
    file.path(output_dir, "angsd_island_diversity_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    window_table,
    file.path(output_dir, "angsd_50kb_window_diversity.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(summary_table)
RSCRIPT

if [ $? -ne 0 ]
then
    echo "ERROR: ANGSD summary failed"
    exit 1
fi

echo "ANGSD diversity summary completed successfully"

#Deactivating Conda Environment
conda deactivate
