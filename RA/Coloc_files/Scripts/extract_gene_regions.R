
library(data.table)

# Load locus reference
loci <- fread("knva.cc/data/RA_locus_reference.tsv")

# Define directories
raw_dir <- "knva.cc/data/raw"
output_dir <- "knva.cc/data/filtered"

# Find all nine original datasets
files <- list.files(
  raw_dir,
  pattern = "\\.cc\\.tsv\\.gz$",
  full.names = TRUE
)

stopifnot(length(files) == 9)

# Initialize summary
extraction_summary <- data.table()

# Process each dataset
for (file in files) {

  dataset <- sub("\\.cc\\.tsv\\.gz$", "", basename(file))

  for (i in seq_len(nrow(loci))) {

    gene <- loci$gene[i]
    chr <- loci$chromosome[i]
    start <- loci$start_position[i]
    end <- loci$end_position[i]

    output_file <- file.path(
      output_dir,
      paste0(gene, "_", dataset, ".tsv")
    )

    # Read only the required genomic region
    dt <- fread(
      cmd = paste("zcat", shQuote(file)),
      sep = "\t",
      header = TRUE
    )[
      chromosome == chr &
      position >= start &
      position <= end
    ]

    # Save regional data, retaining all columns
    fwrite(dt, output_file, sep = "\t")

    extraction_summary <- rbind(
      extraction_summary,
      data.table(
        gene = gene,
        dataset = dataset,
        chromosome = chr,
        start = start,
        end = end,
        rows = nrow(dt),
        output_file = output_file
      )
    )

    cat(
      "Completed:", gene,
      "|", dataset,
      "| Rows:", nrow(dt), "\n"
    )

    rm(dt)
    gc(verbose = FALSE)
  }
}

# Save extraction summary
fwrite(
  extraction_summary,
  "knva.cc/results/comparison_tables/extraction_summary.tsv",
  sep = "\t"
)

print(extraction_summary)

