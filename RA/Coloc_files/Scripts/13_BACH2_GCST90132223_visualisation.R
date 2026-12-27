
library(data.table)
library(ggplot2)

# Project directory
base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

# GWAS data (GCST90132223)
gwas <- fread(file.path(
  base_dir,
  "data/gwas_filtered/BACH2_GWAS_GCST90132223.tsv"
))

# Convert GWAS p-values to numeric
gwas[, p_value := as.numeric(p_value)]

# Use GRCh38 coordinates
gwas_plot <- gwas[, .(
  snp = variant_id,
  position = base_pair_location_grch38,
  logp = -log10(p_value),
  Dataset = "GWAS (RA, European)"
)]

# Function to create plot for each cell type
plot_bach2 <- function(dataset, cell_type) {
  
  cat("\nProcessing:", dataset, "-", cell_type, "\n")
  
  # Read gene-specific eQTL file
  eqtl <- fread(file.path(
    base_dir,
    "data/gene_filtered",
    paste0("BACH2_", dataset, ".tsv")
  ))
  
  # Keep BACH2 only
  eqtl <- eqtl[
    gene_id == "ENSG00000112182"
  ]
  
  stopifnot(nrow(eqtl) > 0)
  
  # Convert p-values
  eqtl[, pvalue := as.numeric(pvalue)]
  
  # eQTL plot data
  eqtl_plot <- eqtl[, .(
    snp = rsid,
    position = position,
    logp = -log10(pvalue),
    Dataset = paste0("eQTL (BACH2, ", cell_type, ")")
  )]
  
  # Combine GWAS and eQTL
  plot_data <- rbindlist(
    list(gwas_plot, eqtl_plot)
  )
  
  # GWAS lead SNP
  lead_snp <- gwas[which.min(p_value)]
  
  lead_pos <- lead_snp$base_pair_location_grch38
  lead_rsid <- lead_snp$variant_id
  
  # eQTL lead SNP
  eqtl_lead <- eqtl[which.min(pvalue)]
  
  eqtl_pos <- eqtl_lead$position
  eqtl_rsid <- eqtl_lead$rsid
  
  # Read top 10 coloc SNPs saved from the analysis
  top_file <- file.path(
    base_dir,
    "results/top_snps",
    paste0(
      "BACH2_GCST90132223_",
      dataset,
      "_top_snps.tsv"
    )
  )
  
  top_snps <- fread(top_file)
  
  # Top colocalisation SNP
  top_coloc <- top_snps[
    which.max(SNP.PP.H4)
  ]
  
  coloc_rsid <- top_coloc$snp
  
  # Find its genomic position
  coloc_variant <- eqtl[
    rsid == coloc_rsid
  ]
  
  stopifnot(nrow(coloc_variant) > 0)
  
  coloc_pos <- coloc_variant$position[1]
  
  # Print SNP information
  cat("\nGWAS lead SNP:\n")
  print(lead_snp[, .(
    variant_id,
    base_pair_location_grch38,
    p_value
  )])
  
  cat("\neQTL lead SNP:\n")
  print(eqtl_lead[, .(
    rsid,
    position,
    pvalue,
    beta
  )])
  
  cat("\nTop coloc SNP:\n")
  print(top_coloc)
  
  # Plot
  p <- ggplot(
    plot_data,
    aes(
      x = position,
      y = logp,
      color = Dataset
    )
  ) +
    
    geom_point(
      alpha = 0.6,
      size = 1
    ) +
    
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
    
    # Top coloc SNP
    geom_vline(
      xintercept = coloc_pos,
      linetype = "dashed",
      color = "blue"
    ) +
    
    # GWAS label
    annotate(
      "text",
      x = lead_pos,
      y = max(plot_data$logp, na.rm = TRUE),
      label = lead_rsid,
      angle = 90,
      vjust = -0.5,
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
      vjust = -0.5,
      size = 3,
      color = "red"
    ) +
    
    # Coloc label
    annotate(
      "text",
      x = coloc_pos,
      y = max(plot_data$logp, na.rm = TRUE) * 0.70,
      label = coloc_rsid,
      angle = 90,
      vjust = -0.5,
      size = 3,
      color = "blue"
    ) +
    
    labs(
      x = "Genomic position (GRCh38)",
      y = expression(-log[10](p)),
      title = "Regional association at the BACH2 locus",
      subtitle = paste(
        "GCST90132223 RA GWAS and",
        cell_type,
        "BACH2 eQTL"
      ),
      color = "Dataset"
    ) +
    
    scale_color_manual(values = c(
      "GWAS (RA, European)" = "black",
      setNames(
        "red",
        paste0("eQTL (BACH2, ", cell_type, ")")
      )
    )) +
    
    theme_bw() +
    
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )
  
  print(p)
  
  # Save plot
  output_file <- file.path(
    base_dir,
    "results",
    paste0(
      "BACH2_GCST90132223_",
      dataset,
      "_regional_plot.png"
    )
  )
  
  ggsave(
    output_file,
    plot = p,
    width = 12,
    height = 7,
    dpi = 300
  )
  
  cat("\nPlot saved:", output_file, "\n")
}

# Generate CD4 plot
plot_bach2(
  "QTD000479",
  "naive CD4+ T cells"
)

# Generate CD8 plot
plot_bach2(
  "QTD000489",
  "naive CD8+ T cells"
)
