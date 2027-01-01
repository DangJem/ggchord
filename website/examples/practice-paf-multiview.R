# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

paf_path <- system.file("extdata", "tutorial", "emales-pair.paf", package = "ggchord")
links <- read_paf(paf_path)

# Extract exact reference lengths recorded in the PAF header/import report
seqs <- attr(links, "ggchord_import")$sequences

# Separate query and subject aligned spans so coverage tracks sit cleanly outside the ribbon channel
q_spans <- as.data.frame(links) |> transmute(seq_id = seq_id, start = start, end = end)
s_spans <- as.data.frame(links) |> transmute(seq_id = seq_id2, start = start2, end = end2)
# @step inputs data as.data.frame(links)[, c("seq_id", "start", "end", "seq_id2", "start2", "end2", "strand2", "identity_pct")]

# @section panels
p_dot <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, colour = identity_pct
    ),
    data = links, linewidth = 1.1, inherit.aes = FALSE
  ) +
  scale_colour_identity_pct(
    name = "Identity (%)",
    guide = guide_colorbar(barwidth = unit(72, "mm"), barheight = unit(3.0, "mm"))
  ) +
  layout_dotplot(x_order = seqs$seq_id[1], y_order = seqs$seq_id[2]) +
  coord_dotplot(ratio = 1) +
  labs(title = "PAF alignment dot plot") +
  theme_ggchord_publication()

p_syn <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = identity_pct
    ),
    data = links, alpha = 0.65, colour = "#334155", linewidth = 0.2, inherit.aes = FALSE
  ) +
  scale_fill_identity_pct(name = "Identity (%)", guide = "none") +
  geom_seq(colour = "#1E293B", linewidth = 0.7) +
  layout_track("cov_top", side = "positive", thickness = 9, gap = 2.5) +
  geom_track_col(
    aes(seq_id = seq_id, start = start, end = end, y = after_stat(coverage)),
    data = q_spans, stat = "coverage", binwidth = 500L, empty_domain = "drop", track = "cov_top",
    fill = "#0F766E", colour = NA, alpha = 0.78, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Coverage", breaks = c(0, 0.5, 1), limits = c(0, 1.05)),
    tracks = "cov_top"
  ) +
  layout_track("cov_bot", side = "negative", thickness = 9, gap = 2.5) +
  geom_track_col(
    aes(seq_id = seq_id, start = start, end = end, y = after_stat(coverage)),
    data = s_spans, stat = "coverage", binwidth = 500L, empty_domain = "drop", track = "cov_bot",
    fill = "#0F766E", colour = NA, alpha = 0.78, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Coverage", breaks = c(0, 0.5, 1), limits = c(0, 1.05)),
    tracks = "cov_bot"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, size = 3.0, fontface = "bold"
  ) +
  layout_sequences(order = seqs$seq_id, gap = 22) +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  labs(title = "Collinear synteny + 500-bp coverage track") +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 22))

# @section complete
ggchord_fusion(
  list(dotplot = p_dot, synteny = p_syn),
  layout = layout_fusion_grid(ncol = 2, widths = c(1, 1.25), gap = 6),
  guides = "collect"
)
