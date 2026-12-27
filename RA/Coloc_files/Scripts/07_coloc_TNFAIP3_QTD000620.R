
library(coloc)
library(data.table)

# Load GWAS and eQTL data
base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

gwas <- fread(file.path(base_dir, "data/gwas_filtered/TNFAIP3_GWAS.tsv"))

eqtl <- fread(file.path(base_dir, "data/gene_filtered/TNFAIP3_QTD000620.tsv"))

# Rename columns
setnames(gwas,
         old = c("variant_id", "standard_error"),
         new = c("snp", "se"))

setnames(eqtl, "rsid", "snp")

# Filter for TNFAIP3 gene
eqtl <- eqtl[gene_id == "ENSG00000118503"]

stopifnot(nrow(eqtl) > 10)

# Merge GWAS and eQTL data
merged <- merge(gwas, eqtl, by = "snp")

cat("Merged SNPs:", nrow(merged), "\n")

stopifnot(nrow(merged) > 10)

# Allele flipping
flip <- merged$effect_allele != merged$alt
merged$beta.y[flip] <- -merged$beta.y[flip]

# Remove duplicate SNPs
merged <- merged[!duplicated(snp)]

# Case proportion
s <- 0.1871

# Colocalization analysis
res <- coloc.abf(
  dataset1 = list(
    beta = merged$beta.x,
    varbeta = merged$se.x^2,
    snp = merged$snp,
    type = "cc",
    s = s
  ),
  dataset2 = list(
    beta = merged$beta.y,
    varbeta = merged$se.y^2,
    snp = merged$snp,
    MAF = merged$maf,
    type = "quant",
    N = 981
  )
)

# Display colocalization summary
print(res$summary)

# Display top 10 SNPs ranked by SNP.PP.H4
head(
  res$results[
    order(-res$results$SNP.PP.H4),
    c("snp", "SNP.PP.H4")
  ],
  10
)

# Save colocalization summary
fwrite(
  as.data.table(as.list(res$summary)),
  file.path(base_dir, "results/coloc_summaries/TNFAIP3_QTD000620_summary.tsv"),
  sep = "\t"
)

# Save all SNPs ranked by SNP.PP.H4
top_snps <- res$results[
  order(-res$results$SNP.PP.H4),
  c("snp", "SNP.PP.H4")
]

fwrite(
  top_snps,
  file.path(base_dir, "results/top_snps/TNFAIP3_QTD000620_top_snps.tsv"),
  sep = "\t"
)

