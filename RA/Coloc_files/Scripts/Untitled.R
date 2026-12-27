library(data.table)

base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

datasets <- c("QTD000479", "QTD000489")

for (dataset in datasets) {
  
  cat("\n==========", dataset, "==========\n")
  
  file <- file.path(
    base_dir,
    "results/top_snps",
    paste0(
      "BACH2_GCST90132223_",
      dataset,
      "_top_snps.tsv"
    )
  )
  
  top10 <- fread(file)
  
  # Filter SNPs with PP.H4 above 35%
  significant <- top10[
    SNP.PP.H4 > 0.35
  ]
  
  significant[, contribution_percent :=
                SNP.PP.H4 * 100]
  
  print(
    significant[, .(
      rsid = snp,
      SNP.PP.H4,
      contribution_percent
    )]
  )
  
  cat("Number of SNPs above 35%:",
      nrow(significant), "\n")
}