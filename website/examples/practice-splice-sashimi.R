# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Controlled RNA-seq alternative exon-skipping teaching dataset (R3 design study; ggsashimi style)
seqs <- data.frame(
  seq_id = c("Control", "SRSF1_KD"),
  length = c(12000L, 12000L),
  domain_type = "cell",
  stringsAsFactors = FALSE
)

exons_template <- data.frame(
  exon = c("Exon 1", "Exon 2", "Exon 3 (cassette)", "Exon 4", "Exon 5"),
  start = c(600L, 2800L, 5400L, 8100L, 10400L),
  end = c(1500L, 3500L, 6200L, 8900L, 11400L),
  exon_type = c("Constitutive", "Constitutive", "Cassette exon", "Constitutive", "Constitutive"),
  stringsAsFactors = FALSE
)

exons <- bind_rows(
  exons_template |> mutate(seq_id = "Control", strand = "+"),
  exons_template |> mutate(seq_id = "SRSF1_KD", strand = "+")
)

# Build smooth exon-enriched read coverage profiles (cassette exon 3 drops sharply in SRSF1_KD)
make_cov <- function(sample_id, exon3_scale) {
  pos <- seq(100L, 11900L, by = 100L)
  depth <- rep(2.0, length(pos))
  heights <- c(88, 84, 82 * exon3_scale, 86, 92)
  for (i in seq_len(nrow(exons_template))) {
    in_ex <- pos >= exons_template$start[i] & pos <= exons_template$end[i]
    mid <- (exons_template$start[i] + exons_template$end[i]) / 2
    half <- (exons_template$end[i] - exons_template$start[i]) / 2
    shape <- pmax(0.25, 1 - 0.35 * ((pos[in_ex] - mid) / half)^2)
    depth[in_ex] <- heights[i] * shape
  }
  data.frame(seq_id = sample_id, pos = as.integer(pos), depth = depth, stringsAsFactors = FALSE)
}

cov_df <- bind_rows(
  make_cov("Control", 1.00),
  make_cov("SRSF1_KD", 0.22)
)

# Splice junction arcs: canonical inclusions above (side = "positive"), exon-skipping below ("negative")
junc_inc <- data.frame(
  seq_id = c(rep("Control", 4), rep("SRSF1_KD", 4)),
  seq_id2 = c(rep("Control", 4), rep("SRSF1_KD", 4)),
  pos = rep(c(1500L, 3500L, 6200L, 8900L), 2),
  pos2 = rep(c(2800L, 5400L, 8100L, 10400L), 2),
  reads = c(74L, 68L, 71L, 76L, 72L, 16L, 14L, 75L),
  stringsAsFactors = FALSE
)

junc_skip <- data.frame(
  seq_id = c("Control", "SRSF1_KD"),
  seq_id2 = c("Control", "SRSF1_KD"),
  pos = c(3500L, 3500L),
  pos2 = c(8100L, 8100L),
  reads = c(9L, 62L),
  stringsAsFactors = FALSE
)
# @step inputs data bind_rows(junc_inc |> mutate(event = "Inclusion"), junc_skip |> mutate(event = "Skipping"))

# @section plot
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq(colour = "#64748B", linewidth = 0.5) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = exon_type),
    data = exons,
    shape = "block", colour = "#1E293B", linewidth = 0.25, thickness = 3.2,
    position = position_offset(0), inherit.aes = FALSE
  ) +
  scale_fill_manual(
    name = "Exon class",
    values = c("Constitutive" = "#334155", "Cassette exon" = "#D97706")
  ) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, linewidth = reads),
    data = junc_inc,
    side = "positive", arc_scale = "sqrt", curvature = 0.42,
    colour = "#0F766E", alpha = 0.85, inherit.aes = FALSE
  ) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, linewidth = reads),
    data = junc_skip,
    side = "negative", arc_scale = "sqrt", curvature = 0.46,
    colour = "#DC2626", alpha = 0.88, inherit.aes = FALSE
  ) +
  scale_linewidth_continuous(name = "Junction reads", range = c(0.4, 2.2), limits = c(0, 80)) +
  layout_track("cov", side = "positive", thickness = 14, gap = 8.5) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = depth),
    data = cov_df, track = "cov",
    fill = "#2563EB", colour = "#1D4ED8", alpha = 0.28, linewidth = 0.35, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Read depth", breaks = c(0, 50, 100), limits = c(0, 105)),
    tracks = "cov"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, size = 3.2, fontface = "bold"
  ) +
  layout_sequences(order = c("Control", "SRSF1_KD"), gap = 28) +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  labs(
    title = "Alternative cassette exon skipping with directional splice arcs (R3 design study)",
    subtitle = "Teal upper arcs: canonical inclusion junctions · red lower arcs: exon-skipping junction · blue track: RNA-seq coverage"
  ) +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 22))
