# @section source
library(ggchord)
library(ggplot2)
library(dplyr)

# Three concentric circular plasmids tracing bacterial-to-mammalian vector evolution
plasmid_meta <- data.frame(
  seq_id = c("pcDNA3.1(+)", "pBluescript II SK(+)", "pUC19"),
  ring_group = c("Outer", "Middle", "Inner"),
  stringsAsFactors = FALSE
)

ring_seqs <- bind_rows(lapply(seq_len(nrow(plasmid_meta)), function(i) {
  nm <- plasmid_meta$seq_id[i]
  ref <- flagship_circular_example$references[[nm]]
  data.frame(
    seq_id = nm,
    length = ref$seq_data$length[1],
    sequence = ref$source_sequence$sequence[1],
    ring_group = plasmid_meta$ring_group[i],
    stringsAsFactors = FALSE
  )
}))

classify_feature <- function(label, type) {
  case_when(
    type == "rep_origin" ~ "Replication origin",
    grepl("AmpR|NeoR|KanR", label) & type == "CDS" ~ "Selection marker",
    type %in% c("promoter", "enhancer", "polyA_signal") ~ "Promoter / regulatory",
    type == "CDS" ~ "Reporter / coding",
    TRUE ~ "Cloning site (MCS)"
  )
}

ring_features <- bind_rows(lapply(plasmid_meta$seq_id, function(nm) {
  ft <- flagship_circular_example$references[[nm]]$features
  ft |>
    filter(
      type != "primer_bind", type != "RBS",
      label != "SV40 ori",
      label != "AmpR promoter",
      !(seq_id != "pcDNA3.1(+)" & label == "MCS"),
      (end - start + 1) >= 55
    ) |>
    mutate(
      feature_class = classify_feature(label, type),
      feature_id = paste(seq_id, label, start, end, sep = "/")
    ) |>
    select(seq_id, start, end, strand, label, type, feature_class, feature_id)
}))

# Detect conserved functional cassettes between adjacent rings via exact 19-mer runs
extract_cassette_links <- function(seq_df, feat_df, pairs_df, k = 19L) {
  out <- list()
  for (i in seq_len(nrow(pairs_df))) {
    q_id <- pairs_df$q[i]
    s_id <- pairs_df$s[i]
    cassette <- pairs_df$cassette[i]
    q_row <- seq_df[seq_df$seq_id == q_id, , drop = FALSE]
    s_row <- seq_df[seq_df$seq_id == s_id, , drop = FALSE]
    qf <- feat_df |> filter(seq_id == q_id, label == cassette) |> slice(1)
    hits <- find_kmer_matches(q_row, s_row, k = k, strand = "both") |>
      filter(pos >= qf$start, pos + k - 1L <= qf$end)
    if (nrow(hits) < 60L) next
    dom_dir <- names(sort(table(hits$direction), decreasing = TRUE))[1L]
    hits <- hits |> filter(direction == dom_dir)
    hits$diag <- if (dom_dir == "+") hits$pos - hits$pos2 else hits$pos + hits$pos2
    dom_diag <- as.numeric(names(sort(table(hits$diag), decreasing = TRUE))[1L])
    hits <- hits |> filter(abs(diag - dom_diag) <= 15)
    out[[length(out) + 1L]] <- data.frame(
      seq_id = q_id, start = min(hits$pos), end = max(hits$pos) + k - 1L,
      seq_id2 = s_id, start2 = min(hits$pos2), end2 = max(hits$pos2) + k - 1L,
      strand = "+", strand2 = dom_dir, cassette = cassette,
      orientation = ifelse(dom_dir == "+", "Forward synteny", "Inverted cassette (f1 ori)"),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(out)
}

cassette_pairs <- data.frame(
  q = c("pUC19", "pUC19", "pUC19", "pBluescript II SK(+)", "pBluescript II SK(+)", "pBluescript II SK(+)"),
  s = c("pBluescript II SK(+)", "pBluescript II SK(+)", "pBluescript II SK(+)", "pcDNA3.1(+)", "pcDNA3.1(+)", "pcDNA3.1(+)"),
  cassette = c("lacZα", "ori", "AmpR", "f1 ori", "ori", "AmpR"),
  stringsAsFactors = FALSE
)
ring_links <- extract_cassette_links(ring_seqs, ring_features, cassette_pairs, k = 19L)

compute_gc <- function(seq_row, win = 300L, step = 30L) {
  chars <- strsplit(toupper(seq_row$sequence[1]), "", fixed = TRUE)[[1L]]
  n <- length(chars)
  starts <- seq.int(1L, n - win + 1L, by = step)
  gc <- vapply(starts, function(s) {
    100 * mean(chars[s:(s + win - 1L)] %in% c("G", "C"))
  }, numeric(1))
  data.frame(
    seq_id = seq_row$seq_id[1],
    pos = starts + floor(win / 2),
    gc_pct = gc,
    stringsAsFactors = FALSE
  )
}
gc_outer <- compute_gc(filter(ring_seqs, seq_id == "pcDNA3.1(+)"))
# @step source data ring_links[, c("seq_id", "cassette", "seq_id2", "orientation")]

# @section plot
outer_side_features <- ring_features |>
  filter(!(seq_id == "pBluescript II SK(+)" & label == "lacZα"))
inner_side_features <- ring_features |>
  filter(seq_id == "pBluescript II SK(+)" & label == "lacZα")

outer_labels <- outer_side_features |>
  filter(seq_id == "pcDNA3.1(+)") |>
  mutate(
    short_label = case_when(
      label == "CMV enhancer" ~ "CMV enh.",
      label == "CMV promoter" ~ "CMV prom.",
      label == "bGH poly(A) signal" ~ "bGH pA",
      label == "SV40 promoter" ~ "SV40 prom.",
      label == "SV40 poly(A) signal" ~ "SV40 pA",
      label == "NeoR/KanR" ~ "NeoR / KanR",
      TRUE ~ label
    )
  )

ring_headers <- data.frame(
  x = c(0, 0, 0, 0.25),
  y = c(0.99, 0.65, 0.38, 0.08),
  label = c("pcDNA3.1(+)\n5.4 kb", "pBluescript II\n3.0 kb", "pUC19\n2.7 kb", "lacZα"),
  colour = c("#1E3C47", "#35555E", "#526C73", "#5E568F"),
  size = c(2.85, 2.8, 2.75, 2.7),
  stringsAsFactors = FALSE
)

feature_palette <- c(
  "Replication origin" = "#D99B2B",
  "Selection marker" = "#C24E3E",
  "Promoter / regulatory" = "#2B8075",
  "Reporter / coding" = "#5E568F",
  "Cloning site (MCS)" = "#4A7FA3"
)

ribbon_palette <- c(
  "Forward synteny" = "#D8C5A0",
  "Inverted cassette (f1 ori)" = "#3A8EA3"
)

ring_links_main <- ring_links |> filter(cassette != "lacZα")
ring_links_lac <- ring_links |> filter(cassette == "lacZα")

# @section rings
ring_overview <- ggchord(ring_seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(
    group_by = seq_groups(by = "ring_group", order = c("Outer", "Middle", "Inner"))
  ) +
  layout_ring(id = "Outer", radius = 1.00, angular_gap = 42, start_angle = -21) +
  layout_ring(id = "Middle", radius = 0.65, angular_gap = 58, start_angle = -29) +
  layout_ring(id = "Inner", radius = 0.38, angular_gap = 86, start_angle = -43) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = orientation
    ),
    data = ring_links_main,
    route = "radial", curvature = 0.04,
    position = position_offset_ends(offset = 4.6, offset2 = -2.2),
    alpha = 0.56, colour = NA,
    id = "ribbons_main"
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = orientation
    ),
    data = ring_links_lac,
    route = "radial", curvature = 0.04,
    position = position_offset_ends(offset = 4.6, offset2 = -4.6),
    alpha = 0.56, colour = NA,
    id = "ribbons_lac"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Conserved cassette",
      values = ribbon_palette,
      guide = guide_legend(order = 2, nrow = 1)
    ),
    layers = c("ribbons_main", "ribbons_lac")
  ) +
  geom_seq(shape = "band", thickness = 1.15, fill = "#C5D0D3", colour = NA) +
  geom_feature(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      feature_id = feature_id, fill = feature_class
    ),
    data = outer_side_features,
    shape = shape_spec("arrow_flush", head_length = 1.6),
    thickness = 2.3, colour = "#FFFCF5", linewidth = 0.25,
    position = position_lanes(side = "outside", clearance = 0.2),
    id = "features"
  ) +
  geom_feature(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      feature_id = feature_id, fill = feature_class
    ),
    data = inner_side_features,
    shape = shape_spec("arrow_flush", head_length = 1.6),
    thickness = 2.3, colour = "#FFFCF5", linewidth = 0.25,
    position = position_lanes(side = "inside", clearance = 0.2),
    id = "features_inner"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Functional element",
      values = feature_palette,
      guide = guide_legend(order = 1, nrow = 1)
    ),
    layers = c("features", "features_inner")
  ) +
# @section tracks-labels
  layout_track("gc", side = "outside", order = 2, thickness = 6.0, gap = 4.8, rings = "Outer") +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc_pct),
    data = gc_outer, track = "gc", position = "identity", baseline = 50,
    fill = "#2B7A78", colour = "#1F585B", alpha = 0.28, linewidth = 0.45,
    inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous("GC%", limits = c(32, 72), breaks = c(38, 64)),
    tracks = "gc"
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = short_label),
    data = outer_labels, layer = "features",
    size = 3.0, fontface = "bold", colour = "#223438",
    leader = "elbow", segment_colour = "#839295", segment_linewidth = 0.25,
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 13.0, padding = 2.0, fit = "none"
    )
  ) +
  geom_text(
    aes(x = x, y = y, label = label),
    data = ring_headers,
    colour = ring_headers$colour,
    size = ring_headers$size, fontface = "bold", lineheight = 1.05,
    inherit.aes = FALSE
  ) +
  geom_seq_label_circle_center(
    aes(label = "Plasmid Lineage\n3 Concentric Rings"),
    data = filter(ring_seqs, seq_id == "pUC19"),
    size = 2.7, fontface = "bold", colour = "#344A50", lineheight = 1.2
  ) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", start_angle = 0, fit = "labels", clip = "off") +
  labs(
    title = "Concentric plasmid evolution: pUC19 → pBluescript II → pcDNA3.1(+)",
    subtitle = "Shared AmpR and ori cassettes align radially; f1 ori inverts between phagemid and mammalian expression vector"
  ) +
  theme_ggchord_publication(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1.5, "mm"),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 9.5, hjust = 0.5, colour = "#506466"),
    plot.margin = margin(8, 12, 6, 12)
  )

ring_overview
