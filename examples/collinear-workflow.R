# Synthetic intervals for a native ggplot2-style collinearity workflow.
library(ggchord)
library(ggplot2)
library(dplyr)

workflow_sequences <- tibble(
  seq_id = c("A", "B", "C"), length = c(1000, 800, 1200)
)
workflow_links <- tibble(
  seq_id = c("A", "A", "B"), seq_id2 = c("B", "C", "C"),
  start = c(100, 100, 200), end = c(300, 300, 400),
  start2 = c(200, 100, 300), end2 = c(400, 300, 500),
  strand = "+", strand2 = c("-", "+", "-")
)
workflow_features <- tibble(
  feature_id = c("A_target", "B_target", "C_target"),
  seq_id = c("A", "B", "C"), start = c(100, 200, 300),
  end = c(300, 400, 500), strand = c("+", "-", "+"),
  type = "CDS", label = c("target A", "target B", "target C")
)

# Compare adjacent rows; all three source comparisons remain in workflow_links.
adjacent_links <- workflow_links |>
  filter(!(seq_id == "A" & seq_id2 == "C"))
anchors <- workflow_features |>
  select(seq_id, start, end)

workflow_base <- ggchord(workflow_sequences, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = adjacent_links, alpha = 0.25
  ) +
  geom_seq() +
  geom_seq_label(aes(label = seq_id)) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = workflow_features, id = "genes"
  ) +
  geom_gene_label(
    aes(label = label), layer = "genes",
    label_layout = label_layout_repel()
  ) +
  coord_collinear()

workflow_aligned <- workflow_base +
  coord_collinear(anchor = anchors, align = "center")

# Draw windows against the original reference and label their source coordinates.
windows <- tibble(
  instance_id = c("A_window", "B_window", "C_window"),
  seq_id = c("A", "B", "C"),
  start = c(50, 150, 250), end = c(600, 650, 900)
)
workflow_source_axis <- workflow_base +
  layout_sequences(windows = windows) +
  geom_seq_break() +
  scale_seq_continuous(coordinates = "source")

# Place the mark at a source position; query its display location at export size.
mark <- tibble(seq_id = "A", pos = 400)
workflow_source_axis <- workflow_source_axis +
  geom_site(aes(seq_id = seq_id, pos = pos), data = mark, shape = "circle", colour = "#CC6677", size = 2)
workflow_mark <- map_ggchord_position(
  workflow_source_axis, transmute(mark, source_seq_id = seq_id, source_position = pos),
  width = 9, height = 6, device = "png"
)

if (interactive()) print(workflow_aligned)
# ggsave("focused-clusters.png", workflow_source_axis, width = 9, height = 6)
