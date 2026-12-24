library(data.table)
library(ggplot2)

# Load data
gwas <- fread("D:/Colocalization/PTPN22/PTPN22_gwas.tsv")
eqtl <- fread("D:/Colocalization/PTPN22/PTPN22_NK_naive_eqtl.tsv")

# Keep only PTPN22 eQTLs
eqtl <- eqtl[gene_id == "ENSG00000134242"]  #Ensembl ID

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
  Dataset = "eQTL (PTPN22, Conventional NK cells)"
)]

plot_data <- rbind(gwas_plot, eqtl_plot)
lead_snp <- gwas[which.min(p_value)]
lead_pos <- lead_snp$base_pair_location
lead_rsid <- lead_snp$rsid
print(lead_snp[, .(rsid, p_value, base_pair_location)])

# Lead eQTL SNP

eqtl_lead <- eqtl[which.min(pvalue)]
eqtl_pos <- eqtl_lead$position
eqtl_rsid <- eqtl_lead$rsid

print(
  ggplot(plot_data,
         aes(x = position, y = logp, color = Dataset)) +
    
    geom_point(alpha = 0.6, size = 1) +
    
    # GWAS lead SNP
    
    geom_vline(
      xintercept = lead_pos,
      linetype = "dashed",
      color = "black"
    ) +
    
    # eQTL lead SNP
    
    geom_vline(
      xintercept = eqtl_pos,
      linetype = "dashed",
      color = "red"
    ) +
    
    # GWAS label
    
    annotate(
      "text",
      x = lead_pos,
      y = max(plot_data$logp, na.rm = TRUE),
      label = lead_rsid,
      angle = 90,
      vjust = -1,
      size = 3,
      color = "black"
    ) +
    
    # eQTL label
    
    annotate(
      "text",
      x = eqtl_pos,
      y = max(plot_data$logp, na.rm = TRUE) * 0.85,
      label = eqtl_rsid,
      angle = 90,
      vjust = -1,
      size = 3,
      color = "red"
    ) +
    
    labs(
      x = "Genomic position (hg38)",
      y = expression(-log[10](p)),
      title = "Regional association at the PTPN22 locus",
      subtitle = "T1D GWAS and Conventional NK cells eQTLs"
    ) +
    
    scale_color_manual(values = c(
      "GWAS (T1D)" = "black",
      "eQTL (PTPN22, Conventional NK cells)" = "red"
    )) +
    
    theme_bw() +
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )
)

cat("\nGWAS lead SNP:\n")
print(lead_snp[, .(rsid, base_pair_location, p_value)])

cat("\neQTL lead SNP:\n")
print(eqtl_lead[, .(rsid, position, pvalue, beta)])



