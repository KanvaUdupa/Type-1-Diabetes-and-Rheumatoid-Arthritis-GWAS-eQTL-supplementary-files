
library(coloc)
library(data.table)

# Load GWAS and eQTL data
base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

gwas <- fread(
  file.path(base_dir, "data/gwas_filtered/BACH2_GWAS.tsv")
)

eqtl <- fread(
  file.path(base_dir, "data/gene_filtered/BACH2_QTD000489.tsv")
)

# Rename columns
setnames(
  gwas,
  old = c("variant_id", "standard_error"),
  new = c("snp", "se")
)

setnames(eqtl, "rsid", "snp")

# Filter for BACH2 gene
eqtl <- eqtl[gene_id == "ENSG00000112182"]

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
    N = 89
  )
)

# Display summary
print(res$summary)

# Display top 10 SNPs
head(
  res$results[
    order(-res$results$SNP.PP.H4),
    c("snp", "SNP.PP.H4")
  ],
  10
)

# Save summary
fwrite(
  as.data.table(as.list(res$summary)),
  file.path(
    base_dir,
    "results/coloc_summaries/BACH2_QTD000489_summary.tsv"
  ),
  sep = "\t"
)

# Save all SNPs ranked by SNP.PP.H4
top_snps <- res$results[
  order(-res$results$SNP.PP.H4),
  c("snp", "SNP.PP.H4")
]

fwrite(
  top_snps,
  file.path(
    base_dir,
    "results/top_snps/BACH2_QTD000489_top_snps.tsv"
  ),
  sep = "\t"
)

