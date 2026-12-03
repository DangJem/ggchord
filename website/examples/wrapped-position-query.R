library(ggplot2)
library(ggchord)
library(dplyr)

bases <- flagship_fusion_example$base_cells
letters <- ggplot(bases, aes(alignment_column, accver, label = symbol)) +
  geom_residue_text(line_width = 20)
registered <- register_ggchord_alignment(letters, bases)
size <- measure_ggchord_layout(registered, width = 7, height = 4, device = "pdf")
query <- bases |>
  filter(alignment_column == 22) |>
  select(source_accver, source_position)
hit <- map_ggchord_position(size, query)
map_ggchord_position(size, query, instance = hit$instance_id) |>
  select(source_accver, source_position, instance_id, pos, status)
