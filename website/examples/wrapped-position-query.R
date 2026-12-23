library(ggchord)
library(dplyr)

fragment <- c(CDS = "ATGAGCGAATCCAAGGCCGTCTCC")
source <- data.frame(row_id = "CDS", seq_id = "OQ646790.1", start = 11006, strand = "+")
alignment <- as_ggchord_alignment(fragment, alphabet = "DNA", source_data = source)
letters <- ggchord(
  alignment_cells(alignment),
  aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
      letter = letter, alphabet = alphabet, alignment_id = alignment_id)
) +
  geom_grid(representation = "text") +
  layout_grid(columns_per_line = 12) +
  coord_grid()
# @step wrapped plot letters
snapshot <- measure_ggchord_layout(letters, width = 7, height = 4, device = "pdf")

query <- data.frame(source_seq_id = "OQ646790.1", source_position = 11018)
hit <- map_ggchord_position(snapshot, query)
# @step instance data hit[c("source_position", "instance_id", "pos")]
map_ggchord_position(snapshot, query, instance = hit$instance_id) |>
  select(source_seq_id, source_position, instance_id, pos, status)
