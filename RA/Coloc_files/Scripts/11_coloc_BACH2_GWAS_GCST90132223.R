library(coloc)
library(data.table)

# Read files
base_dir <- "/Users/aarti/biotech_ml_projects/RA_coloc/knva.cc"

gwas <- fread(file.path(
  base_dir,
  "data/gwas_filtered/BACH2_GWAS_GCST90132223.tsv"
))

eqtl <- fread(file.path(
  base_dir,
  "data/gene_filtered/BACH2_QTD000479.tsv"
))

# Rename columns
setnames(gwas,
         old = c("variant_id", "standard_error"),
         new = c("snp", "se"))

setnames(eqtl, "rsid", "snp")

# Filter target gene
eqtl <- eqtl[gene_id == "ENSG00000112182"]

stopifnot(nrow(eqtl) > 10)

# Merge
merged <- merge(gwas, eqtl, by = "snp")

cat("Merged SNPs:", nrow(merged), "\n")

stopifnot(nrow(merged) > 10)

# Allele flipping
flip <- merged$effect_allele != merged$alt
merged$beta.y[flip] <- -merged$beta.y[flip]

# Remove duplicate SNPs
merged <- merged[!duplicated(snp)]

# Study parameters
s <- 0.23
N_eqtl <- 88

# Colocalization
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
    N = N_eqtl
  )
)

# Results
print(res$summary)

head(
  res$results[order(-res$results$SNP.PP.H4),
              c("snp", "SNP.PP.H4")],
  10
)

# Save results
fwrite(
  as.data.table(as.list(res$summary)),
  file.path(
    base_dir,
    "results/coloc_summaries/BACH2_GCST90132223_QTD000479_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  head(res$results[order(-res$results$SNP.PP.H4),
                   c("snp", "SNP.PP.H4")], 10),
  file.path(
    base_dir,
    "results/top_snps/BACH2_GCST90132223_QTD000479_top_snps.tsv"
  ),
  sep = "\t"
)
