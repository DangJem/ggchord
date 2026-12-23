# @section source
library(ggchord)
library(ggplot2)
library(dplyr)

ring_seqs <- genome_comparison_example$sequences |>
  select(seq_id, length, seq_unit, sequence) |>
  mutate(
    ring_group = ifelse(
      seq_id %in% c("MT108731.1", "MT118296.1"),
      "Outer", "Inner"
    )
  )

ring_genes <- genome_comparison_example$genes |>
  filter(seq_id %in% ring_seqs$seq_id)

outer_ids <- c("MT108731.1", "MT118296.1")
inner_ids <- c("OQ646790.1", "OR222515.1")

# Retain cross-ring BLASTN alignments connecting outer and inner concentric rings
ring_links <- genome_comparison_example$links |>
  filter(
    (seq_id %in% outer_ids & seq_id2 %in% inner_ids) |
      (seq_id %in% inner_ids & seq_id2 %in% outer_ids)
  )

compute_gc_windows <- function(seq_df, step = 1200L) {
  rows <- lapply(seq_len(nrow(seq_df)), function(i) {
    chars <- strsplit(toupper(seq_df$sequence[i]), "", fixed = TRUE)[[1L]]
    n <- length(chars)
    starts <- seq.int(1L, n, by = step)
    ends <- pmin(starts + step - 1L, n)
    gc <- vapply(seq_along(starts), function(j) {
      w <- chars[starts[j]:ends[j]]
      100 * mean(w %in% c("G", "C"))
    }, numeric(1))
    data.frame(
      seq_id = seq_df$seq_id[i],
      pos = floor((starts + ends) / 2),
      gc_pct = gc,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

gc_signal <- compute_gc_windows(ring_seqs, step = 1200L)
outer_labels <- ring_seqs |> filter(ring_group == "Outer")
inner_labels <- ring_seqs |> filter(ring_group == "Inner")
# @step source data ring_seqs[, c("seq_id", "length", "ring_group")]

# @section plot
ring_overview <- ggchord(
  ring_seqs,
  aes(seq_id = seq_id, length = length)
) +
  layout_sequences(
    group_by = seq_groups(by = "ring_group", order = c("Outer", "Inner"))
  ) +
  layout_ring(id = "Outer", radius = 1.0, gap = 4) +
  layout_ring(id = "Inner", radius = 0.56) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = ring_links,
    route = "radial", crossing = "allow",
    alpha = 0.62, colour = NA, id = "ribbons"
  ) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "ribbons") +
  geom_seq(shape = "band", thickness = 1.4, fill = "#3D484D", colour = NA) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = ring_genes,
    shape = shape_spec("arrow_flush", head_length = 1.1),
    thickness = 1.6,
    position = position_offset(1.6),
    id = "genes"
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  layout_track("gc", side = "outside", thickness = 4.5, gap = 3.0) +
  geom_track_area(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_signal, track = "gc", position = "identity", baseline = 40,
    fill = "#2A6B78", colour = "#1E515C", alpha = 0.35, linewidth = 0.35,
    inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous("GC%", limits = c(40, 75), breaks = c(45, 60, 75)),
    tracks = "gc", by = "ring"
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = seq_id),
    data = outer_labels,
    size = 3.0, fontface = "bold",
    label_layout = label_fixed(offset = 10, orientation = "tangent")
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = seq_id),
    data = inner_labels,
    size = 2.9, fontface = "bold",
    label_layout = label_fixed(side = "negative", offset = 4.5, orientation = "tangent")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_circular(
    rings = "groups",
    angular_gap = 12,
    fit = "labels",
    clip = "off"
  ) +
  theme_ggchord_minimal() +
  theme(
    axis.line = element_blank(),
    legend.position = "right",
    plot.margin = margin(8, 10, 8, 10)
  )

ring_overview
