# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load sunflower Helianthus annuus vs H. petiolaris genetic linkage maps (cM)
map_path <- system.file(
  "extdata", "practice", "syntr_sunflower_maps.tsv.gz",
  package = "ggchord"
)
len_path <- system.file(
  "extdata", "practice", "syntr_sunflower_lengths.tsv",
  package = "ggchord"
)

markers_raw <- read.delim(map_path, stringsAsFactors = FALSE)
ann_lengths <- read.delim(len_path, stringsAsFactors = FALSE)

# Build continuous cM reference sequences (0-based real coordinates)
ann_order <- c("Ann08", "Ann09", "Ann12", "Ann15", "Ann16", "Ann17")
pet_order <- c("Pet8", "Pet9", "Pet12_16", "Pet15", "Pet16_17", "Pet17")

pet_lengths <- markers_raw |>
  group_by(seq_id = map2_chr) |>
  summarise(length = max(map2_pos), .groups = "drop")

seqs_all <- bind_rows(
  ann_lengths |>
    transmute(seq_id = map1_chr, length = map1_max_chr_lengths, species = "H. annuus"),
  pet_lengths |>
    mutate(species = "H. petiolaris")
) |>
  mutate(domain_type = "point", topology = "linear") |>
  as_ggchord_seq()

links_all <- markers_raw |>
  transmute(
    seq_id = map1_chr,
    pos = map1_pos,
    seq_id2 = map2_chr,
    pos2 = map2_pos,
    source_lg = factor(map1_chr, levels = ann_order)
  )
# @step inputs data head(links_all, 6)

# @section plot

lg_palette <- c(
  Ann08 = "#4C78A8",
  Ann09 = "#54A24B",
  Ann12 = "#E45756",
  Ann15 = "#B279A2",
  Ann16 = "#F58518",
  Ann17 = "#009E73"
)

# Panel A: 6 x 6 genetic linkage dotplot in native cM
p_dot <- ggchord(seqs_all) +
  geom_dotplot_point(
    aes(
      seq_id = seq_id, pos = pos,
      seq_id2 = seq_id2, pos2 = pos2,
      colour = source_lg
    ),
    data = links_all,
    size = 1.25,
    alpha = 0.78
  ) +
  scale_colour_manual(name = "H. annuus LG", values = lg_palette) +
  layout_dotplot(
    x_order = ann_order,
    y_order = pet_order,
    x_gap = 6,
    y_gap = 6
  ) +
  coord_dotplot(ratio = 1) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.x.top = element_text(size = 7.5, angle = 38, hjust = 0, vjust = 0),
    axis.text.x.bottom = element_text(size = 7.2, angle = 35, hjust = 1),
    axis.text.y.left = element_text(size = 7.5),
    axis.text.y.right = element_text(size = 7.2),
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 8.5, colour = "grey35"),
    plot.margin = margin(8, 12, 8, 8)
  ) +
  labs(
    title = "A. All 6 x 6 linkage groups (native cM)",
    subtitle = "Diagonals trace collinearity and Ann12/16/17 translocations"
  )

# Panel B: Collinear comparison of the three-chromosome translocation triad
triad_ann <- c("Ann12", "Ann16", "Ann17")
triad_pet <- c("Pet12_16", "Pet16_17", "Pet17")

seqs_triad <- seqs_all |>
  filter(seq_id %in% c(triad_ann, triad_pet)) |>
  mutate(
    group_row = ifelse(species == "H. annuus", "H. annuus", "H. petiolaris"),
    bar_label = sprintf("%s\n(%.1f cM)", seq_id, length)
  ) |>
  as_ggchord_seq()

links_triad <- links_all |>
  filter(seq_id %in% triad_ann, seq_id2 %in% triad_pet)

# Marker site ticks along both maps
sites_triad <- bind_rows(
  links_triad |> transmute(seq_id = seq_id, pos = pos),
  links_triad |> transmute(seq_id = seq_id2, pos = pos2)
) |>
  distinct()

triad_palette <- c(
  Ann12 = "#E45756", Ann16 = "#F58518", Ann17 = "#009E73",
  Pet12_16 = "#334155", Pet16_17 = "#475569", Pet17 = "#64748B"
)

p_col <- ggchord(seqs_triad) +
  geom_seq(
    aes(fill = seq_id),
    shape = "band",
    thickness = 3.0,
    colour = "#1E293B",
    linewidth = 0.3,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = triad_palette) +
  geom_site(
    aes(seq_id = seq_id, pos = pos),
    data = sites_triad,
    shape = "tick",
    size = 1.8,
    colour = "#0F172A",
    alpha = 0.55
  ) +
  geom_link_line(
    aes(
      seq_id = seq_id, pos = pos,
      seq_id2 = seq_id2, pos2 = pos2,
      colour = source_lg
    ),
    data = links_triad,
    curvature = 0.5,
    linewidth = 0.42,
    alpha = 0.55
  ) +
  scale_colour_manual(name = "H. annuus LG", values = lg_palette) +
  geom_seq_label(
    aes(label = bar_label),
    data = seqs_triad |> filter(species == "H. annuus"),
    label_layout = label_layout_fixed(side = "positive", offset = 7.2),
    size = 2.9,
    fontface = "bold"
  ) +
  geom_seq_label(
    aes(label = bar_label),
    data = seqs_triad |> filter(species == "H. petiolaris"),
    label_layout = label_layout_fixed(side = "negative", offset = 7.6),
    size = 2.9,
    fontface = "bold"
  ) +
  layout_sequences(
    order = c(triad_ann, triad_pet),
    group_by = seq_groups("group_row", order = c("H. annuus", "H. petiolaris")),
    gap = 36
  ) +
  scale_seq_continuous(guide = "none") +
  coord_collinear(axis = "x", align = "center", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 8.5, colour = "grey35")
  ) +
  labs(
    title = "B. Ann12 / Ann16 / Ann17 translocation triad (cM)",
    subtitle = "Reciprocal rearrangements into Pet12_16, Pet16_17 and Pet17"
  )

p <- ggchord_fusion(
  list(dot = p_dot, col = p_col),
  layout = layout_fusion_grid(ncol = 2, widths = c(1.0, 1.35), gap = 6),
  guides = "collect"
)
p
