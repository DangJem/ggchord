library(ggchord)
library(ggplot2)
library(dplyr)

fragment <- c(CDS = "ATGAGCGAATCCAAGGCCGTCTCC")
source <- data.frame(accver = "CDS", source_accver = "OQ646790.1", start = 11006, strand = "+")
cells <- as_ggchord_alignment(fragment, alphabet = "DNA", source_data = source)
letters <- ggplot(cells, aes(alignment_column, accver, label = symbol)) +
  geom_residue_text(line_width = 12)
registered <- register_ggchord_alignment(letters, cells)
snapshot <- measure_ggchord_layout(registered, width = 7, height = 4, device = "pdf")

query <- data.frame(source_accver = "OQ646790.1", source_position = 11018)
hit <- map_ggchord_position(snapshot, query)
map_ggchord_position(snapshot, query, instance = hit$instance_id) |>
  select(source_accver, source_position, instance_id, pos, status)
