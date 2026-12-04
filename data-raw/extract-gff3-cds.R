# From the repository root: Rscript data-raw/extract-gff3-cds.R OUTPUT.tsv
# Extract the five teaching columns, keeping the GFF3 product spelling.
# The supplied examples/gene_track.tsv omits "%2C" in one product label.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply a path for the extracted CDS table.")
if (file.exists(args[[1L]])) stop("Choose a new output file.")

library(dplyr)
library(readr)
library(stringr)

gff_columns <- c(
  "accver", "source", "type", "start", "end", "score", "strand", "phase", "attributes"
)
gff_files <- list.files("examples/gff3", pattern = "\\.gff3$", full.names = TRUE)
if (!length(gff_files)) stop("No examples/gff3 input files were found.")

gff_rows <- lapply(gff_files, function(path) {
  read_tsv(path, col_names = gff_columns, comment = "#", show_col_types = FALSE)
}) |>
  bind_rows()

gene_track <- gff_rows |>
  filter(type == "CDS") |>
  mutate(anno = str_extract(attributes, "(?<=product=)[^;]+")) |>
  select(accver, start, end, strand, anno)

write_tsv(gene_track, args[[1L]])
