library(data.table)
library(ggplot2)

# Load data
gwas <- fread("D:/Colocalization/BACH2/BACH2_gwas.tsv")
eqtl <- fread("D:/Colocalization/BACH2/BACH2_cd8_naive_eqtl.tsv")

# Keep only BACH2 eQTLs
eqtl <- eqtl[gene_id == "ENSG00000112182"]  # BACH2 Ensembl ID

# Add -log10(p)
gwas[, logp := -log10(p_value)]
eqtl[, logp := -log10(pvalue)]

gwas_plot <- gwas[, .(
  position = base_pair_location,
  logp = logp,
  Dataset = "GWAS (T1D)"
)]

eqtl_plot <- eqtl[, .(
  position = position,
  logp = logp,
  Dataset = "eQTL (BACH2, naive CD8+)"
)]

plot_data <- rbind(gwas_plot, eqtl_plot)
lead_snp <- gwas[which.min(p_value)]
lead_pos <- lead_snp$base_pair_location
lead_rsid <- lead_snp$rsid


print(
  ggplot(plot_data, aes(x = position, y = logp, color = Dataset)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = lead_pos, linetype = "dashed", color = "blue") +
  annotate(
    "text",
    x = lead_pos,
    y = max(plot_data$logp, na.rm = TRUE),
    label = lead_rsid,
    angle = 90,
    vjust = -1,
    size = 3,
    color = "blue"
  ) +
    labs(
      x = "Genomic position (hg38)",
      y = expression(-log[10](p)),
      title = "Regional association at the BACH2 locus",
      subtitle = "T1D GWAS and naive CD8+ T-cell eQTLs"
    ) +
  scale_color_manual(values = c(
    "GWAS (T1D)" = "black",
    "eQTL (BACH2, naive CD8+)" = "red"
  )) +
  theme_bw() +
  theme(legend.position = "top",
  plot.title = element_text(face = "bold")
))

print(lead_rsid)



