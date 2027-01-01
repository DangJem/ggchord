# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

karyo_path <- system.file(
  "extdata", "practice", "rideogram_ternary_karyotype.tsv.gz",
  package = "ggchord"
)
synteny_path <- system.file(
  "extdata", "practice", "rideogram_ternary_synteny.tsv.gz",
  package = "ggchord"
)

karyo_raw <- read.delim(karyo_path, stringsAsFactors = FALSE)
synteny_raw <- read.delim(synteny_path, stringsAsFactors = FALSE)

# Map species-local indices to unique reference IDs across all three angiosperms
species_lookup <- function(sp, idx) {
  sub <- karyo_raw[karyo_raw$species == sp, , drop = FALSE]
  sub$seq_id[idx]
}

# RIdeogram stores Species_1 coordinates in Start_2/End_2 and Species_2 in Start_1/End_1
pair_species <- list(
  "1" = c("Amborella", "Grape"),
  "2" = c("Amborella", "Liriodendron"),
  "3" = c("Grape", "Liriodendron")
)

links_all <- bind_rows(lapply(c("1", "2", "3"), function(tp) {
  sub <- synteny_raw |> filter(type == as.integer(tp))
  sp <- pair_species[[tp]]
  tibble::tibble(
    seq_id = species_lookup(sp[1], sub$Species_1),
    start = pmin(sub$Start_2, sub$End_2),
    end = pmax(sub$Start_2, sub$End_2),
    strand = ifelse(sub$Start_2 <= sub$End_2, "+", "-"),
    seq_id2 = species_lookup(sp[2], sub$Species_2),
    start2 = pmin(sub$Start_1, sub$End_1),
    end2 = pmax(sub$Start_1, sub$End_1),
    strand2 = ifelse(sub$Start_1 <= sub$End_1, "+", "-"),
    highlight = ifelse(sub$fill == "e41a1c", "Ancestral cluster", "Background"),
    pair_type = paste(sp[1], sp[2], sep = " - ")
  )
}))

# Keep chromosomes and scaffolds that participate in displayed synteny blocks
active_ids <- unique(c(links_all$seq_id, links_all$seq_id2))
seqs <- karyo_raw |>
  filter(seq_id %in% active_ids) |>
  mutate(
    length = End,
    species = factor(species, levels = c("Amborella", "Grape", "Liriodendron")),
    short_label = ifelse(species == "Amborella", paste0("S", idx), as.character(Chr))
  ) |>
  arrange(species, idx)

# Split adjacent-row pairs for the three-tier linear comparison
links_adj <- links_all |>
  filter(pair_type %in% c("Amborella - Grape", "Grape - Liriodendron"))
links_bg <- links_adj |> filter(highlight == "Background")
links_hi <- links_adj |> filter(highlight == "Ancestral cluster")
# @step inputs data table(links_all$pair_type, links_all$highlight)

# @section linear
species_palette <- c(
  Amborella = "#E69F45",
  Grape = "#2E7EB8",
  Liriodendron = "#3D9A5F"
)

p_linear <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2
    ),
    data = links_bg,
    fill = "#CBD5E1", colour = NA, alpha = 0.35, inherit.aes = FALSE
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = highlight
    ),
    data = links_hi,
    colour = "#991B1B", linewidth = 0.25, alpha = 0.82, inherit.aes = FALSE
  ) +
  scale_fill_manual(
    name = "Syntenic block",
    values = c("Ancestral cluster" = "#DC2626")
  ) +
  geom_seq(aes(fill = species), shape = "band", colour = "#334155", linewidth = 0.22, thickness = 3.2, id = "seq_lin") +
  scale_for(
    scale_fill_manual(name = "Species", values = species_palette),
    layers = "seq_lin"
  ) +
  geom_seq_group_label(
    side = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, fontface = "italic", size = 3.5, colour = "#1E293B"
  ) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(
    order = seqs$seq_id,
    group_by = seq_groups("species", order = c("Amborella", "Grape", "Liriodendron")),
    segment_gap = 0.7,
    gap = 20
  ) +
  coord_collinear(axis = "x", align = "center", fit = "labels", expand = TRUE) +
  labs(title = "Linear three-species macrosynteny (Amborella - Grape - Liriodendron)") +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 22))

# @section chord
p_chord <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2
    ),
    data = links_all |> filter(highlight == "Background"),
    fill = "#CBD5E1", colour = NA, alpha = 0.20, inherit.aes = FALSE
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2
    ),
    data = links_all |> filter(highlight == "Ancestral cluster"),
    fill = "#DC2626", colour = "#991B1B", linewidth = 0.25, alpha = 0.82,
    inherit.aes = FALSE
  ) +
  geom_seq(aes(fill = species), shape = "band", colour = "#334155", linewidth = 0.22, thickness = 3.0, id = "seq_rad") +
  scale_for(
    scale_fill_manual(name = "Species", values = species_palette, guide = "none"),
    layers = "seq_rad"
  ) +
  geom_seq_group_label(
    label_layout = label_layout_fixed(side = "positive", offset = 5.5),
    fontface = "italic", size = 3.5, colour = "#1E293B"
  ) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(
    order = seqs$seq_id,
    group_by = seq_groups("species", order = c("Amborella", "Grape", "Liriodendron")),
    gap = 0.35,
    group_gap = 8
  ) +
  coord_chord(fit = "labels", expand = TRUE) +
  labs(title = "Circular chord view of all three pairwise links") +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 18, 8, 12))

# @section complete
ggchord_fusion(
  list(linear = p_linear, circular = p_chord),
  layout = layout_fusion_grid(ncol = 2, widths = c(1.25, 1), gap = 6),
  guides = "collect"
)
