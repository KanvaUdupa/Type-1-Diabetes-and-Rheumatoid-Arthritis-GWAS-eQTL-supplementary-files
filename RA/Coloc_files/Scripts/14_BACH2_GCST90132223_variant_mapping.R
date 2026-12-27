
library(data.table)

base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

# Original GWAS file
gwas <- fread(file.path(
  base_dir,
  "data/gwas_filtered/BACH2_GWAS_GCST90132223.tsv"
))

# Rename GWAS columns
setnames(
  gwas,
  old = c("variant_id", "standard_error"),
  new = c("snp", "se")
)


# Function for variant mapping
inspect_variant <- function(dataset) {
  
  cat("\n====================================\n")
  cat("DATASET:", dataset, "\n")
  cat("====================================\n")
  
  # Read original eQTL file
  eqtl <- fread(file.path(
    base_dir,
    "data/gene_filtered",
    paste0("BACH2_", dataset, ".tsv")
  ))
  
  # Filter BACH2
  eqtl <- eqtl[
    gene_id == "ENSG00000112182"
  ]
  
  setnames(eqtl, "rsid", "snp")
  
  # Read top 10 COLOC SNPs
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
  
  # Identify top COLOC SNP
  top_coloc <- top_snps[
    which.max(SNP.PP.H4)
  ]
  
  coloc_snp <- top_coloc$snp[1]
  
  cat("\nTOP COLOC SNP:\n")
  print(top_coloc)
  
  # --------------------------------
  # METHOD 1: Original GWAS
  # --------------------------------
  
  cat("\nGWAS VARIANT DETAILS:\n")
  
  gwas_variant <- gwas[
    snp == coloc_snp
  ]
  
  print(
    gwas_variant[, .(
      snp,
      effect_allele,
      other_allele,
      beta,
      se,
      p_value,
      base_pair_location_grch38
    )]
  )
  
  # --------------------------------
  # METHOD 1: Original eQTL
  # --------------------------------
  
  cat("\neQTL VARIANT DETAILS:\n")
  
  eqtl_variant <- eqtl[
    snp == coloc_snp
  ]
  
  print(
    eqtl_variant[, .(
      snp,
      ref,
      alt,
      beta,
      se,
      pvalue,
      maf
    )]
  )
  
  # --------------------------------
  # METHOD 2: Reconstruct merged data
  # --------------------------------
  
  merged_check <- merge(
    gwas,
    eqtl,
    by = "snp"
  )
  
  # Apply same allele flipping as COLOC script
  flip <- merged_check$effect_allele != merged_check$alt
  
  merged_check[, beta_y_aligned := beta.y]
  
  merged_check[
    flip,
    beta_y_aligned := -beta_y_aligned
  ]
  
  # Remove duplicates, as in original script
  merged_check <- merged_check[
    !duplicated(snp)
  ]
  
  cat("\nMERGED VARIANT DETAILS:\n")
  
  print(
    merged_check[
      snp == coloc_snp,
      .(
        snp,
        effect_allele,
        other_allele,
        ref,
        alt,
        beta.x,
        beta.y,
        beta_y_aligned,
        se.x,
        se.y,
        flip
      )
    ]
  )
  
  cat("\nTOP SNP PP.H4:\n")
  print(top_coloc$SNP.PP.H4)
  
}

# CD4 variant mapping
inspect_variant("QTD000479")

# CD8 variant mapping
inspect_variant("QTD000489")


# Inspect only the top coloc SNP
inspect_clean_variant <- function(dataset) {
  
  cat("\n==========", dataset, "==========\n")
  
  eqtl <- fread(file.path(
    base_dir,
    "data/gene_filtered",
    paste0("BACH2_", dataset, ".tsv")
  ))
  
  eqtl <- eqtl[
    gene_id == "ENSG00000112182"
  ]
  
  setnames(eqtl, "rsid", "snp")
  
  # Top coloc SNP
  top_file <- file.path(
    base_dir,
    "results/top_snps",
    paste0(
      "BACH2_GCST90132223_",
      dataset,
      "_top_snps.tsv"
    )
  )
  
  top <- fread(top_file)[
    which.max(SNP.PP.H4)
  ]
  
  target <- top$snp[1]
  
  # All original eQTL records for this SNP
  eqtl_target <- eqtl[snp == target]
  
  cat("\nNumber of matching eQTL records:",
      nrow(eqtl_target), "\n")
  
  # Check unique allele combinations
  cat("\nUnique allele combinations:\n")
  
  print(
    unique(
      eqtl_target[, .(snp, ref, alt)]
    )
  )
  
  # Check unique beta and p-value combinations
  cat("\nUnique eQTL association records:\n")
  
  print(
    unique(
      eqtl_target[, .(
        snp, ref, alt, beta, se, pvalue, maf
      )]
    )
  )
  
  # Reconstruct merged data
  merged_check <- merge(
    gwas,
    eqtl,
    by = "snp"
  )
  
  # Apply mentor's allele-flipping rule
  merged_check[, flip_flag :=
                 effect_allele != alt
  ]
  
  merged_check[, beta_y_aligned := beta.y]
  
  merged_check[
    flip_flag == TRUE,
    beta_y_aligned := -beta.y
  ]
  
  # Same duplicate removal procedure as original COLOC
  merged_check <- merged_check[
    !duplicated(snp)
  ]
  
  cat("\nFinal unique merged variant:\n")
  
  print(
    merged_check[
      snp == target,
      .(
        snp,
        effect_allele,
        other_allele,
        ref,
        alt,
        beta.x,
        beta.y,
        beta_y_aligned,
        se.x,
        se.y,
        flip_flag
      )
    ]
  )
}

inspect_clean_variant("QTD000479")
inspect_clean_variant("QTD000489")

