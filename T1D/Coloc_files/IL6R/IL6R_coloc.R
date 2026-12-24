library(coloc)
library(data.table)

### -------------------------------
### 1. Load data
### -------------------------------

gwas <- fread("D:/Colocalization/IL6R/IL6R_gwas.tsv")
eqtl <- fread("D:/Colocalization/IL6R/IL6R_cd4_act_eqtl.tsv")
print(nrow(eqtl))
### -------------------------------
### 2. Rename GWAS columns
### -------------------------------

setnames(
  gwas,
  old = c("variant_id",
          "standard_error",
          "effect_allele_frequency",
          "p_value"),
  new = c("snp",
          "se",
          "maf",
          "pvalue")
)

### -------------------------------
### 3. Rename eQTL SNP column
### -------------------------------

setnames(eqtl, "rsid", "snp")

### -------------------------------
### 4. Filter eQTLs to Gene only
### Ensembl ID
### -------------------------------

eqtl <- eqtl[gene_id == "ENSG00000160712"]

# Sanity check: Gene should be present
stopifnot(nrow(eqtl) > 10)

### -------------------------------
### 5. Merge GWAS and eQTL by SNP
### -------------------------------

merged <- merge(gwas, eqtl, by = "snp")

# Sanity check: overlapping variants
stopifnot(nrow(merged) > 10)

### -------------------------------
### 6. Allele harmonization
### GWAS effect_allele vs eQTL alt
### -------------------------------

flip <- merged$effect_allele != merged$alt
merged$beta.y[flip] <- -merged$beta.y[flip]

### -------------------------------
### 7. Remove duplicated SNPs
### -------------------------------

merged <- merged[!duplicated(snp)]

### -------------------------------
### 8. Case proportion (T1D)
### -------------------------------

s <- 15573 / (15573 + 158408)

### -------------------------------
### 9. Run coloc
### -------------------------------

res <- coloc.abf(
  dataset1 = list(
    beta    = merged$beta.x,
    varbeta = merged$se.x^2,
    snp     = merged$snp,
    MAF     = merged$maf.x,
    type    = "cc",
    s       = s
  ),
  dataset2 = list(
    beta    = merged$beta.y,
    varbeta = merged$se.y^2,
    snp     = merged$snp,
    MAF     = merged$maf.y,
    type    = "quant",
    N       = 89
  )
)

### -------------------------------
### 10. Output coloc summary
### -------------------------------

print(res$summary)