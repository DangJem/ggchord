library(ggplot2)
library(ggchord)
library(dplyr)

cells <- flagship_fusion_example$base_cells |>
  slice_head(n = 24)
alignment <- ggplot(cells, aes(alignment_column, accver, label = symbol)) +
  geom_residue(aes(fill = symbol)) +
  scale_fill_residue("DNA") +
  coord_fixed() +
  theme_void()
alignment <- register_ggchord_alignment(alignment, cells)
region <- cells |>
  filter(between(alignment_column, 9, 16)) |>
  summarise(accver = first(source_accver), start = min(source_position),
            end = max(source_position))

fusion_magnify_auto(alignment, region, level = "residue",
                    layout = layout_fusion_grid(ncol = 1, gap = 5))
