library(ggchord)
library(ggplot2)
library(dplyr)

# Group radiating spokes into two clades and attach a per-spoke GC% area track
spoke_seqs <- genome_comparison_example$sequences |>
  select(seq_id, length, sequence) |>
  mutate(clade = ifelse(seq_id %in% c("MT108731.1", "MT118296.1"), "Group 1", "Group 2"))

gc_bins <- bind_rows(lapply(seq_len(nrow(spoke_seqs)), function(i) {
  chars <- strsplit(toupper(spoke_seqs$sequence[i]), "", fixed = TRUE)[[1L]]
  starts <- seq.int(1L, length(chars), by = 1500L)
  ends <- pmin(starts + 1499L, length(chars))
  gc <- vapply(seq_along(starts), function(j) {
    100 * mean(chars[starts[j]:ends[j]] %in% c("G", "C"))
  }, numeric(1))
  data.frame(
    seq_id = spoke_seqs$seq_id[i],
    pos = floor((starts + ends) / 2),
    gc_pct = gc,
    stringsAsFactors = FALSE
  )
}))

ggchord(spoke_seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2"))) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = genome_comparison_example$links,
    curvature = 0.45, avoid = "smooth", alpha = 0.45, colour = NA
  ) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq_arrow(aes(colour = clade), linewidth = 1.25) +
  scale_colour_manual(
    name = "Clade",
    values = c("Group 1" = "#B84738", "Group 2" = "#236B78")
  ) +
  layout_track("gc", side = "positive", thickness = 5.5, gap = 1.8) +
  geom_track_area(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_bins, track = "gc", position = "identity", baseline = 45,
    fill = "#2C7A7B", colour = "#1D5659", alpha = 0.35, linewidth = 0.35,
    inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("GC%", limits = c(40, 72), breaks = c(45, 65)), tracks = "gc") +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "end", size = 2.9, fontface = "bold",
    label_layout = label_fixed(orientation = "horizontal", offset_along = 2.2, offset = 0)
  ) +
  scale_seq_continuous(guide = "none") +
  coord_spokes(
    start_angle = 35, inner_radius = 0.28,
    curvature = 0.20, group_gap = 26,
    fit = "labels", clip = "off"
  ) +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
