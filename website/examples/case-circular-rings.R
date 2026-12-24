# @section source
library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

# Assign six bundled circular plasmids to three concentric evolutionary tiers
plasmid_meta <- data.frame(
  seq_id = c(
    "pET-28a(+)", "pETDuet-1", "pcDNA3.1(+)",
    "pBR322", "pBluescript II SK(+)",
    "pUC19"
  ),
  ring_group = c(
    "Expression", "Expression", "Expression",
    "Cloning", "Cloning",
    "Founder"
  ),
  display_label = c(
    "pET-28a(+) · 5.4 kb", "pETDuet-1 · 5.4 kb", "pcDNA3.1(+) · 5.4 kb",
    "pBR322 · 4.4 kb", "pBluescript II · 3.0 kb",
    "pUC19 · 2.7 kb"
  ),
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
    display_label = plasmid_meta$display_label[i],
    stringsAsFactors = FALSE
  )
}))

classify_feature <- function(label, type) {
  case_when(
    type == "rep_origin" ~ "Replication origin",
    grepl("AmpR|KanR|NeoR|TcR", label) ~ "Selection marker",
    type %in% c("promoter", "enhancer", "terminator", "polyA_signal") ~ "Promoter / regulatory",
    type == "CDS" ~ "Coding / repressor ORF",
    TRUE ~ "MCS / binding site"
  )
}

ring_features <- bind_rows(lapply(plasmid_meta$seq_id, function(nm) {
  ft <- flagship_circular_example$references[[nm]]$features
  ft |>
    filter(!(seq_id == "pETDuet-1" & start == 1 & end == 5420)) |>
    filter(type != "primer_bind", type != "RBS", (end - start + 1) >= 40) |>
    mutate(
      feature_class = classify_feature(label, type),
      feature_id = paste(seq_id, label, start, end, sep = "/")
    ) |>
    select(seq_id, start, end, strand, label, type, feature_class, feature_id)
}))

# Detect shared functional cassettes between adjacent rings via exact 19-mer runs
extract_shared_cassettes <- function(seq_df, feat_df, pair_df, k = 19L) {
  out <- list()
  for (i in seq_len(nrow(pair_df))) {
    q_id <- pair_df$q[i]
    s_id <- pair_df$s[i]
    q_row <- seq_df[seq_df$seq_id == q_id, , drop = FALSE]
    s_row <- seq_df[seq_df$seq_id == s_id, , drop = FALSE]
    hits <- find_kmer_matches(q_row, s_row, k = k, strand = "both")
    if (!nrow(hits)) next
    q_feats <- feat_df |>
      filter(seq_id == q_id, label %in% c("AmpR", "ori", "f1 ori", "rop"))
    for (j in seq_len(nrow(q_feats))) {
      qf <- q_feats[j, , drop = FALSE]
      sub <- hits |> filter(pos >= qf$start, pos + k - 1L <= qf$end)
      if (nrow(sub) < 100L) next
      dom_dir <- names(sort(table(sub$direction), decreasing = TRUE))[1L]
      sub <- sub |> filter(direction == dom_dir)
      sub$diag <- if (dom_dir == "+") sub$pos - sub$pos2 else sub$pos + sub$pos2
      dom_diag <- as.numeric(names(sort(table(sub$diag), decreasing = TRUE))[1L])
      sub <- sub |> filter(abs(diag - dom_diag) <= 15)
      if (nrow(sub) < 100L) next
      out[[length(out) + 1L]] <- data.frame(
        seq_id = q_id, start = min(sub$pos), end = max(sub$pos) + k - 1L,
        seq_id2 = s_id, start2 = min(sub$pos2), end2 = max(sub$pos2) + k - 1L,
        strand = "+", strand2 = dom_dir, cassette = qf$label,
        orientation = ifelse(dom_dir == "+", "Forward synteny", "Inverted cassette"),
        stringsAsFactors = FALSE
      )
    }
  }
  bind_rows(out)
}

adj_pairs <- data.frame(
  q = c("pUC19", "pUC19", "pBR322", "pBR322", "pBluescript II SK(+)", "pBluescript II SK(+)"),
  s = c("pBR322", "pBluescript II SK(+)", "pET-28a(+)", "pETDuet-1", "pETDuet-1", "pcDNA3.1(+)"),
  stringsAsFactors = FALSE
)
ring_links <- extract_shared_cassettes(ring_seqs, ring_features, adj_pairs, k = 19L)

compute_gc <- function(seq_df, win = 180L, step = 45L) {
  bind_rows(lapply(seq_len(nrow(seq_df)), function(i) {
    chars <- strsplit(toupper(seq_df$sequence[i]), "", fixed = TRUE)[[1L]]
    n <- length(chars)
    starts <- seq.int(1L, n - win + 1L, by = step)
    gc <- vapply(starts, function(s) {
      w <- chars[s:(s + win - 1L)]
      100 * mean(w %in% c("G", "C"))
    }, numeric(1))
    data.frame(
      seq_id = seq_df$seq_id[i],
      pos = starts + floor(win / 2),
      gc_pct = gc,
      stringsAsFactors = FALSE
    )
  }))
}
gc_outer <- compute_gc(filter(ring_seqs, ring_group == "Expression"))
# @step source data ring_links[, c("seq_id", "cassette", "seq_id2", "orientation")]

# @section plot
landmarks <- ring_features |>
  filter(
    label %in% c(
      "AmpR", "KanR", "TcR", "NeoR/KanR", "ori", "f1 ori",
      "lacI", "lacZα", "rop", "CMV enhancer", "MCS", "MCS-1"
    )
  ) |>
  group_by(seq_id, label) |>
  slice_max(end - start, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(
    short_label = case_when(
      label == "CMV enhancer" ~ "CMV",
      label == "NeoR/KanR" ~ "NeoR",
      label == "MCS-1" ~ "MCS",
      TRUE ~ label
    )
  )

outer_landmarks <- landmarks |> filter(seq_id %in% c("pET-28a(+)", "pETDuet-1", "pcDNA3.1(+)"))
mid_landmarks <- landmarks |> filter(seq_id %in% c("pBR322", "pBluescript II SK(+)"))
inner_landmarks <- landmarks |> filter(seq_id == "pUC19")

feature_palette <- c(
  "Replication origin" = "#E2A93B",
  "Selection marker" = "#C84B3B",
  "Promoter / regulatory" = "#29867A",
  "Coding / repressor ORF" = "#554D85",
  "MCS / binding site" = "#5B87AC"
)
ribbon_palette <- c(
  "Forward synteny" = "#D89E32",
  "Inverted cassette" = "#23748C"
)
ring_palette <- c(
  "pET-28a(+)" = "#2D4B5A",
  "pETDuet-1" = "#356579",
  "pcDNA3.1(+)" = "#417787",
  "pBR322" = "#8C5828",
  "pBluescript II SK(+)" = "#A66E38",
  "pUC19" = "#A74535"
)

theta <- seq(0, 2 * pi, length.out = 180)
center_disc <- data.frame(x = 0.332 * cos(theta), y = 0.332 * sin(theta))

ring_overview <- ggchord(
  ring_seqs,
  aes(seq_id = seq_id, length = length)
) +
  layout_sequences(
    group_by = seq_groups(by = "ring_group", order = c("Expression", "Cloning", "Founder")),
    orientation = c("pBluescript II SK(+)" = -1, "pET-28a(+)" = -1)
  ) +
  layout_ring(id = "Expression", radius = 1.00, angular_gap = 12, start_angle = 110) +
  layout_ring(id = "Cloning", radius = 0.64, angular_gap = 18, start_angle = 95) +
  layout_ring(id = "Founder", radius = 0.34, angular_gap = 0, start_angle = 140) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = orientation
    ),
    data = ring_links,
    route = "radial", curvature = 0.12,
    alpha = 0.44, colour = "#3B4A4F", linewidth = 0.16,
    id = "ribbons"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Shared cassette",
      values = ribbon_palette,
      guide = guide_legend(order = 2, nrow = 1)
    ),
    layers = "ribbons"
  ) +
  geom_polygon(
    aes(x = x, y = y), data = center_disc,
    fill = "#FFFCF5", colour = NA, inherit.aes = FALSE
  ) +
  geom_seq(aes(fill = seq_id), shape = "band", thickness = 2.0, colour = NA, id = "backbones") +
  scale_for(scale_fill_manual(values = ring_palette, guide = "none"), layers = "backbones") +
  geom_feature(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      feature_id = feature_id, fill = feature_class
    ),
    data = ring_features,
    shape = shape_spec("arrow_flush", head_length = 1.6),
    thickness = 2.6, colour = "#2C3538", linewidth = 0.2,
    position = position_lanes(side = "outside", clearance = 0.35),
    id = "features"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Plasmid element",
      values = feature_palette,
      guide = guide_legend(order = 1, nrow = 2)
    ),
    layers = "features"
  ) +
  layout_track("gc", side = "outside", order = 2, thickness = 8.2, gap = 7.5, rings = "Expression") +
  geom_track_area(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_outer, track = "gc", position = "identity", baseline = 50,
    fill = "#2B7A78", colour = "#1F585B", alpha = 0.34, linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous("GC%", limits = c(32, 72), breaks = c(38, 66)),
    tracks = "gc"
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = short_label),
    data = outer_landmarks, layer = "features",
    size = 2.85, fontface = "bold", colour = "#223438",
    leader = "elbow", segment_colour = "#6B7472", segment_linewidth = 0.22,
    label_layout = label_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 14.0, padding = 1.8, fit = "none"
    )
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = short_label),
    data = bind_rows(mid_landmarks, inner_landmarks), layer = "features",
    size = 2.55, fontface = "bold", colour = "#223438",
    label_layout = label_fixed(side = "positive", offset = 2.6, orientation = "tangent")
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = display_label),
    data = filter(ring_seqs, ring_group == "Expression"),
    size = 3.05, fontface = "bold", colour = "#1F353D",
    label_layout = label_fixed(side = "negative", offset = 3.6, orientation = "tangent")
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = display_label),
    data = filter(ring_seqs, ring_group == "Cloning"),
    size = 2.85, fontface = "bold", colour = "#6B421C",
    label_layout = label_fixed(side = "negative", offset = 3.4, orientation = "tangent")
  ) +
  geom_seq_label_circle_center(
    aes(label = "Three-ring\nplasmid lineage\npUC19 → Cloning → Expression"),
    data = filter(ring_seqs, seq_id == "pUC19"),
    size = 2.7, fontface = "bold", colour = "#2C3E44", lineheight = 1.22
  ) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", start_angle = 90, fit = "labels", clip = "off") +
  labs(
    title = "Three-ring plasmid engineering lineage",
    subtitle = "Outer: expression vectors + GC% track · Middle: classic cloning backbones · Inner: pUC19 founder"
  ) +
  theme_ggchord_publication(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(2, "mm"),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 9.5, hjust = 0.5, colour = "#506466"),
    plot.margin = margin(10, 14, 8, 14)
  )

ring_overview
