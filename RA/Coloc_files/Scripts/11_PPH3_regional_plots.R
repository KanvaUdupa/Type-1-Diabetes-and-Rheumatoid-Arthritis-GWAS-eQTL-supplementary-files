
library(data.table)
library(ggplot2)

# Project directory
base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

# Output directory
plot_dir <- file.path(base_dir, "results/PPH3_plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Five PP.H3 results
plot_jobs <- data.table(
  gene = c("CD40", "CD40", "PTPN22", "STAT4", "TNFAIP3"),
  
  gene_id = c(
    "ENSG00000101017",
    "ENSG00000101017",
    "ENSG00000134242",
    "ENSG00000138378",
    "ENSG00000118503"
  ),
  
  dataset = c(
    "QTD000081",
    "QTD000084",
    "QTD000084",
    "QTD000084",
    "QTD000620"
  ),
  
  cell_type = c(
    "Naive monocytes",
    "LPS-stimulated monocytes",
    "LPS-stimulated monocytes",
    "LPS-stimulated monocytes",
    "General NK cells"
  )
)

# Store lead SNP information
lead_results <- list()

# Plotting function
plot_pph3 <- function(gene, gene_id, dataset, cell_type) {
  
  cat("\n====================================\n")
  cat("Gene:", gene, "\n")
  cat("Dataset:", dataset, "\n")
  cat("Cell type:", cell_type, "\n")
  cat("====================================\n")
  
  # Input files
  gwas_file <- file.path(
    base_dir,
    "data/gwas_filtered",
    paste0(gene, "_GWAS.tsv")
  )
  
  eqtl_file <- file.path(
    base_dir,
    "data/gene_filtered",
    paste0(gene, "_", dataset, ".tsv")
  )
  
  # Check files
  if (!file.exists(gwas_file)) {
    stop("GWAS file not found: ", gwas_file)
  }
  
  if (!file.exists(eqtl_file)) {
    stop("eQTL file not found: ", eqtl_file)
  }
  
  # Read data
  gwas <- fread(gwas_file)
  eqtl <- fread(eqtl_file)
  
  # Check required columns
  required_gwas <- c(
    "variant_id",
    "base_pair_location_grch38",
    "p_value"
  )
  
  required_eqtl <- c(
    "rsid",
    "position",
    "pvalue",
    "gene_id"
  )
  
  stopifnot(all(required_gwas %in% names(gwas)))
  stopifnot(all(required_eqtl %in% names(eqtl)))
  
  # Keep target gene eQTLs
  eqtl <- eqtl[
    eqtl[["gene_id"]] == gene_id
  ]
  
  if (nrow(eqtl) == 0) {
    stop("No gene-specific eQTL records for ", gene, " ", dataset)
  }
  
  # Convert p-values to numeric
  gwas[, p_value := as.numeric(p_value)]
  eqtl[, pvalue := as.numeric(pvalue)]
  
  # Remove invalid records
  gwas <- gwas[
    !is.na(p_value) & p_value > 0 &
      !is.na(base_pair_location_grch38)
  ]
  
  eqtl <- eqtl[
    !is.na(pvalue) & pvalue > 0 &
      !is.na(position)
  ]
  
  # Calculate -log10(p)
  gwas[, logp := -log10(p_value)]
  eqtl[, logp := -log10(pvalue)]
  
  # Prepare plotting data
  gwas_plot <- gwas[, .(
    position = base_pair_location_grch38,
    logp = logp,
    Dataset = "GWAS (RA)"
  )]
  
  eqtl_plot <- eqtl[, .(
    position = position,
    logp = logp,
    Dataset = paste0("eQTL (", gene, ", ", cell_type, ")")
  )]
  
  plot_data <- rbindlist(
    list(gwas_plot, eqtl_plot)
  )
  
  # GWAS lead SNP
  lead_snp <- gwas[which.min(p_value)]
  
  lead_pos <- lead_snp$base_pair_location_grch38[1]
  lead_rsid <- lead_snp$variant_id[1]
  
  # eQTL lead SNP
  eqtl_lead <- eqtl[which.min(pvalue)]
  
  eqtl_pos <- eqtl_lead$position[1]
  eqtl_rsid <- eqtl_lead$rsid[1]
  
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
  
  # Save lead information
  lead_results[[paste(gene, dataset, sep = "_")]] <<-
    data.table(
      gene = gene,
      dataset = dataset,
      cell_type = cell_type,
      GWAS_lead_SNP = lead_rsid,
      GWAS_position = lead_pos,
      eQTL_lead_SNP = eqtl_rsid,
      eQTL_position = eqtl_pos
    )
  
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
    
    # GWAS label
    annotate(
      "text",
      x = lead_pos,
      y = max(plot_data$logp) * 0.98,
      label = lead_rsid,
      angle = 90,
      vjust = -0.4,
      size = 3,
      color = "black"
    ) +
    
    # eQTL label
    annotate(
      "text",
      x = eqtl_pos,
      y = max(plot_data$logp) * 0.82,
      label = eqtl_rsid,
      angle = 90,
      vjust = -0.4,
      size = 3,
      color = "red"
    ) +
    
    labs(
      x = "Genomic position (GRCh38)",
      y = expression(-log[10](p)),
      title = paste("Regional association at the", gene, "locus"),
      subtitle = paste(
        "RA GWAS and",
        cell_type,
        gene,
        "eQTL"
      )
    ) +
    
    scale_color_manual(
      values = setNames(
        c("black", "red"),
        c(
          "GWAS (RA)",
          paste0("eQTL (", gene, ", ", cell_type, ")")
        )
      )
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )
  
  print(p)
  
  # Save plot
  output_file <- file.path(
    plot_dir,
    paste0(gene, "_", dataset, "_PPH3_plot.png")
  )
  
  ggsave(
    output_file,
    plot = p,
    width = 12,
    height = 8,
    dpi = 300
  )
  
  cat("\nPlot saved:", output_file, "\n")
}

# Generate all five plots
for (i in seq_len(nrow(plot_jobs))) {
  
  plot_pph3(
    gene = plot_jobs$gene[i],
    gene_id = plot_jobs$gene_id[i],
    dataset = plot_jobs$dataset[i],
    cell_type = plot_jobs$cell_type[i]
  )
}

# Combine lead SNP information
lead_table <- rbindlist(lead_results)

print(lead_table)

# Save lead SNP summary
fwrite(
  lead_table,
  file.path(plot_dir, "PPH3_lead_SNP_summary.tsv"),
  sep = "\t"
)

cat("\nALL FIVE PPH3 PLOTS COMPLETED\n")
