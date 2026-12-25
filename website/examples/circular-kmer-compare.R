library(ggchord)
library(ggplot2)
library(dplyr)

meta <- data.frame(
  seq_id = c("pcDNA3.1(+)", "pBluescript II SK(+)", "pUC19"),
  ring_group = c("Outer", "Middle", "Inner"),
  stringsAsFactors = FALSE
)
ring_seqs <- bind_rows(lapply(seq_len(nrow(meta)), function(i) {
  ref <- flagship_circular_example$references[[meta$seq_id[i]]]
  data.frame(
    seq_id = meta$seq_id[i],
    length = ref$seq_data$length[1],
    sequence = ref$source_sequence$sequence[1],
    ring_group = meta$ring_group[i],
    stringsAsFactors = FALSE
  )
}))
q <- filter(ring_seqs, seq_id == "pUC19")
s <- filter(ring_seqs, seq_id == "pBluescript II SK(+)")
hits <- find_kmer_matches(q, s, k = 19L, strand = "both") |>
  filter(direction == "+") |>
  mutate(diag = pos - pos2) |>
  group_by(diag_bin = round(diag / 20)) |>
  filter(n() >= 80) |>
  summarise(
    seq_id = "pUC19", start = min(pos), end = max(pos) + 18L,
    seq_id2 = "pBluescript II SK(+)", start2 = min(pos2), end2 = max(pos2) + 18L,
    strand = "+", strand2 = "+", n_kmers = n(), .groups = "drop"
  )

ggchord(ring_seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "ring_group", order = c("Outer", "Middle", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.00) +
  layout_ring(id = "Middle", radius = 0.66) +
  layout_ring(id = "Inner", radius = 0.34) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = n_kmers),
    data = hits, route = "radial", crossing = "error", alpha = 0.55
  ) +
  geom_seq(linewidth = 1.4, colour = "grey30") +
  scale_fill_viridis_c(name = "19-mer hits") +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", fit = "labels") +
  theme_ggchord_plasmid()
