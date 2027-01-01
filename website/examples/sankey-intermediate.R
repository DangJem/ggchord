library(ggchord)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1", "OQ646790.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% keep, (end - start + 1) >= 1200)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85)

bank_labels <- lapply(c("left", "right"), function(col) {
  rows <- seqs |> mutate(instance_id = paste(col, seq_id, sep = ":"))
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = seq_id),
    data = rows, anchor = "start",
    hjust = if (col == "left") 1 else 0,
    label_layout = label_layout_fixed(
      orientation = "horizontal", offset_along = -1.5,
      side = if (col == "left") "negative" else "positive", offset = 2.5
    )
  )
})

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, id = "hits", avoid = "smooth", alpha = 0.52
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  bank_labels +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_seq_continuous(labels = scales::label_comma()) +
  layout_sequences(gap = 16) +
  coord_sankey(column_gap = 60, fit = "labels", clip = "off")
