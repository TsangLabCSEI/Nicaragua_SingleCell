library(ggplot2)
library(ggpubr)

# proteomics_heritability.pdf: pVES (Nicaragua) vs twin-based heritability (Drouard 2025),
# with the h2 >= 0.7 "highly heritable" cut-off and the pVES floor from pves_floor.R
# (pooled 95th percentile of null-simulated pVES).
# Moved out of nulisa_proteomics.R: pves_floor.R depends on that script's outputs,
# so reading the floor there would create a cycle in the Snakemake DAG.

renorm          <- readRDS(snakemake@input[["renorm"]])    # proteomics_variance_partition_renorm.rds
dfm             <- readRDS(snakemake@input[["dfm"]])       # proteomics_dfm.rds
prot_herit_data <- read.csv(snakemake@input[["prot_herit"]])
floors          <- read.csv(snakemake@input[["floors"]])   # pves_floors.csv
pves_floor <- floors$ves_p95[floors$feature == "pooled"]
stopifnot(length(pves_floor) == 1)

# protein -> UniProt -> heritability, as in nulisa_proteomics.R
prot_herit_data <- prot_herit_data[!duplicated(prot_herit_data$UniProt.ID), ]
rownames(prot_herit_data) <- prot_herit_data$UniProt.ID
uniprot_map <- dfm[c("Target", "UniProtID.x")]
uniprot_map <- uniprot_map[!duplicated(uniprot_map), ]
rownames(uniprot_map) <- uniprot_map$Target

stopifnot("renorm rownames are not protein targets" = all(rownames(renorm) %in% dfm$Target))
df_varp <- data.frame(gene = rownames(renorm), Subject = renorm$Subject)
df_varp$uniprot      <- uniprot_map[df_varp$gene, "UniProtID.x"]
df_varp$heritability <- prot_herit_data[df_varp$uniprot, ]$Twin.based.h2

HERIT_CUT <- 0.7
ggplot(df_varp, aes(x = Subject, y = heritability)) +
	geom_point() +
	geom_smooth(method = "lm") +
	geom_hline(yintercept = HERIT_CUT, linetype = "dashed", color = "red", linewidth = 1) +
	geom_vline(xintercept = pves_floor, linetype = "dashed", color = "red", linewidth = 1) +
	annotate("text", x = Inf, y = HERIT_CUT, label = "highly heritable",
	         hjust = 1.05, vjust = -0.5, color = "red", size = 3) +
	annotate("text", x = pves_floor, y = -Inf, label = sprintf("pVES floor %.3f", pves_floor),
	         angle = 90, hjust = -0.1, vjust = -0.5, color = "red", size = 3) +
	stat_cor(method = "spearman") +
	theme_bw()
ggsave(snakemake@output[[1]], width = 4, height = 4)
