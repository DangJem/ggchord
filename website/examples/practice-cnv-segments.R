# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Controlled simulated CNV + BAF teaching dataset (R3 design study; CNVkit / CNVpytor style)
set.seed(2026)

seqs <- data.frame(
  seq_id = c("Chr1", "Chr7", "Chr17"),
  length = c(120000000L, 100000000L, 80000000L),
  domain_type = "cell",
  stringsAsFactors = FALSE
)

segments_df <- data.frame(
  seq_id = c(
    "Chr1", "Chr1", "Chr1",
    "Chr7", "Chr7", "Chr7",
    "Chr17", "Chr17", "Chr17"
  ),
  start = c(
    1L, 45000001L, 78000001L,
    1L, 32000001L, 58000001L,
    1L, 18000001L, 48000001L
  ),
  end = c(
    45000000L, 78000000L, 120000000L,
    32000000L, 58000000L, 100000000L,
    18000000L, 48000000L, 80000000L
  ),
  log2_ratio = c(
    0.02, 0.56, -0.01,
    -0.03, 1.18, 0.01,
    0.00, -0.94, 0.03
  ),
  state = c(
    "Neutral", "Single gain", "Neutral",
    "Neutral", "Focal amplification", "Neutral",
    "Neutral", "Hemizygous deletion", "Neutral"
  ),
  stringsAsFactors = FALSE
)

# Generate 1 Mb bin-level log2 copy ratios and heterozygous B-allele frequencies
make_bins <- function(row_i) {
  r <- segments_df[row_i, ]
  pos <- seq(r$start + 500000L, r$end - 500000L, by = 1000000L)
  n <- length(pos)
  log2_bin <- rnorm(n, mean = r$log2_ratio, sd = 0.14)
  baf_bin <- if (r$state == "Hemizygous deletion") {
    ifelse(runif(n) < 0.5, rnorm(n, 0.14, 0.04), rnorm(n, 0.86, 0.04))
  } else if (r$state == "Focal amplification") {
    ifelse(runif(n) < 0.5, rnorm(n, 0.24, 0.05), rnorm(n, 0.76, 0.05))
  } else if (r$state == "Single gain") {
    ifelse(runif(n) < 0.5, rnorm(n, 0.34, 0.04), rnorm(n, 0.66, 0.04))
  } else {
    rnorm(n, 0.50, 0.05)
  }
  data.frame(
    seq_id = r$seq_id,
    pos = as.integer(pos),
    log2_bin = pmax(-1.8, pmin(1.8, log2_bin)),
    baf = pmax(0.01, pmin(0.99, baf_bin)),
    state = r$state,
    stringsAsFactors = FALSE
  )
}

bins <- bind_rows(lapply(seq_len(nrow(segments_df)), make_bins))

# Neutral diploid reference envelope (+/- 0.25 log2) and zero-baseline segments
neutral_band <- bind_rows(lapply(seq_len(nrow(seqs)), function(i) {
  data.frame(
    seq_id = seqs$seq_id[i],
    pos = seq(1L, seqs$length[i], length.out = 25L),
    ymin = -0.25,
    ymax = 0.25,
    stringsAsFactors = FALSE
  )
}))

baseline_seg <- data.frame(
  seq_id = seqs$seq_id,
  start = 1L,
  end = seqs$length,
  y = 0,
  stringsAsFactors = FALSE
)

altered_labels <- segments_df |>
  filter(state != "Neutral") |>
  mutate(
    pos = as.integer((start + end) %/% 2L),
    y_lab = ifelse(log2_ratio > 0, log2_ratio + 0.34, log2_ratio - 0.36),
    tag = sprintf("%s (%+.2f)", state, log2_ratio)
  )

loh_boxes <- segments_df |>
  filter(state != "Neutral") |>
  mutate(ymin = 0.02, ymax = 0.98)
# @step inputs data segments_df[segments_df$state != "Neutral", ]

# @section plot
state_pal <- c(
  "Neutral" = "#94A3B8",
  "Single gain" = "#D97706",
  "Focal amplification" = "#DC2626",
  "Hemizygous deletion" = "#2563EB"
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", fill = "#E2E8F0", colour = "#475569", linewidth = 0.3, thickness = 2.6) +
  layout_track("cn", side = "positive", thickness = 24, gap = 3.0) +
  geom_track_ribbon(
    aes(seq_id = seq_id, pos = pos, ymin = ymin, ymax = ymax),
    data = neutral_band, track = "cn",
    fill = "#CBD5E1", colour = NA, alpha = 0.38, inherit.aes = FALSE
  ) +
  geom_track_segment(
    aes(seq_id = seq_id, start = start, end = end, y = y),
    data = baseline_seg, track = "cn",
    colour = "#64748B", linetype = "dashed", linewidth = 0.32, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = pos, y = log2_bin, colour = state),
    data = bins, track = "cn", id = "cn_pts",
    size = 0.85, alpha = 0.58, inherit.aes = FALSE
  ) +
  geom_track_segment(
    aes(seq_id = seq_id, start = start, end = end, y = log2_ratio),
    data = segments_df, track = "cn",
    colour = "#0F172A", linewidth = 1.05, inherit.aes = FALSE
  ) +
  geom_track_text(
    aes(seq_id = seq_id, pos = pos, y = y_lab, label = tag),
    data = altered_labels, track = "cn",
    colour = "#0F172A", size = 2.8, fontface = "bold", inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "log2 ratio", breaks = c(-1, 0, 1), limits = c(-1.7, 1.85)),
    tracks = "cn"
  ) +
  scale_for(
    scale_colour_manual(name = "Copy-number state", values = state_pal),
    layers = "cn_pts"
  ) +
  layout_track("baf", side = "negative", thickness = 15, gap = 3.0) +
  geom_track_rect(
    aes(seq_id = seq_id, start = start, end = end, ymin = ymin, ymax = ymax, fill = state),
    data = loh_boxes, track = "baf", id = "baf_box",
    colour = NA, alpha = 0.14, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = pos, y = baf, colour = state),
    data = bins, track = "baf", id = "baf_pts",
    size = 0.75, alpha = 0.65, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "BAF", breaks = c(0, 0.5, 1), limits = c(0, 1)),
    tracks = "baf"
  ) +
  scale_for(
    scale_fill_manual(values = state_pal, guide = "none"),
    layers = "baf_box"
  ) +
  scale_for(
    scale_colour_manual(values = state_pal, guide = "none"),
    layers = "baf_pts"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, size = 3.1, fontface = "bold"
  ) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(order = seqs$seq_id, gap = 16) +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  labs(
    title = "Copy-number log2 ratio segments and B-allele frequency tracks (R3 design study)",
    subtitle = "Combining geom_track_ribbon(), geom_track_segment(), geom_track_rect(), geom_track_point(), and geom_track_text()"
  ) +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 20))
