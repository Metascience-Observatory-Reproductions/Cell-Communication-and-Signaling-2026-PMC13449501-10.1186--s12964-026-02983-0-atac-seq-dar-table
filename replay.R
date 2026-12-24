# Regenerate Supplementary Material 5 of PMC13449501 (doi:10.1186/s12964-026-02983-0) in base R,
# then compare every cell with the published file. Needs R >= 3.6 (default "Rejection" sampling).
# Run: Rscript replay.R   (exits non-zero on any mismatch)

# Supplementary Material 5: the "top 50 DARs" table, from R's default generator seeded with 123
set.seed(123)
n <- 50

# Chromosome: drawn with replacement from chr1-chr22 and chrX
chromosomes <- paste0("chr", c(1:22, "X"))
Chromosome <- sample(chromosomes, n, replace = TRUE)

# Start_Position: a whole number from 1 to 250,000,000
Start_Position <- sample(1:250000000, n, replace = TRUE)

# End_Position: the start plus a width of 200 to 500
End_Position <- Start_Position + sample(200:500, n, replace = TRUE)

# log2_Fold_Change: normal, mean -1.2, SD 0.8, rounded to 2 decimals
log2_Fold_Change <- round(rnorm(n, mean = -1.2, sd = 0.8), 2)

# FDR: uniform on 0-0.04, sorted ascending, 2 significant digits
FDR <- signif(sort(runif(n, min = 0, max = 0.04)), 2)

# Nearest_Gene: drawn with replacement from 15 genes
genes <- c("IL10", "PRDM1", "CD274", "TNF", "NFKB1", "STAT3", "IL6", "FOXP3",
           "TGFB1", "BCL2", "CD40", "IL4", "IFNG", "IRF4", "CXCR4")
Nearest_Gene <- sample(genes, n, replace = TRUE)

# GO_Term: one fixed term per gene
go_terms <- c(IL10 = "IL-10 signaling (GO:0032640)",
              PRDM1 = "B cell activation (GO:0042113)",
              CD274 = "Immune regulation (GO:0050776)",
              TNF = "NF-\u03baB signaling (GO:0007249)",
              NFKB1 = "NF-\u03baB signaling (GO:0007249)",
              STAT3 = "Immune regulation (GO:0050776)",
              IL6 = "Proinflammatory response (GO:0006954)",
              FOXP3 = "T cell regulation (GO:0042110)",
              TGFB1 = "TGF-\u03b2 signaling (GO:0007179)",
              BCL2 = "B cell survival (GO:0043389)",
              CD40 = "B cell activation (GO:0042113)",
              IL4 = "B cell differentiation (GO:0030183)",
              IFNG = "Proinflammatory response (GO:0006954)",
              IRF4 = "B cell maturation (GO:0042114)",
              CXCR4 = "Leukocyte migration (GO:0050900)")
GO_Term <- unname(go_terms[Nearest_Gene])

dars <- data.frame(Rank = 1:n, Chromosome, Start_Position, End_Position,
                   log2_Fold_Change, FDR, Nearest_Gene, GO_Term, stringsAsFactors = FALSE)

# ---- compare with the published file
pub <- read.csv("Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.csv",
                encoding = "UTF-8", stringsAsFactors = FALSE)
total <- 0
for (k in names(pub)) {
  same <- sum(pub[[k]] == dars[[k]])
  cat(sprintf("  %-18s %d of %d\n", k, same, nrow(pub)))
  total <- total + same
}
cat(sprintf("%d of %d cells reproduced in R by set.seed(123).\n", total, nrow(pub) * ncol(pub)))
quit(status = if (total == nrow(pub) * ncol(pub)) 0 else 1)
