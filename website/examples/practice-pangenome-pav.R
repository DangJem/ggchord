# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load fungal burnettramic acid (bua) gene clusters to build a 3-state PAV matrix
clust_path <- system.file(
  "extdata", "practice", "clinker_bua_clusters.tsv",
  package = "ggchord"
)
gene_path <- system.file(
  "extdata", "practice", "clinker_bua_genes.tsv",
  package = "ggchord"
)

clusters <- read.delim(clust_path, stringsAsFactors = FALSE)
genes_all <- read.delim(gene_path, stringsAsFactors = FALSE)

# Use complete A. alliaceus locus (27,584 bp, 9 core families) as pan-genome reference
ref_seq <- clusters |>
  filter(seq_id == "A. alliaceus") |>
  as_ggchord_seq()

short_family <- c(
  "Homolog group 1 (buaR/TF)"       = "buaR",
  "Homolog group 2 (buaC ER)"       = "buaC",
  "Homolog group 3 (P450-1)"        = "P450-1",
  "Homolog group 4 (Ankyrin)"       = "Ank",
  "Homolog group 5 (buaB)"          = "buaB",
  "Homolog group 6 (buaE)"          = "buaE",
  "Homolog group 7 (P450-2)"        = "P450-2",
  "Homolog group 8 (buaF)"          = "buaF",
  "Homolog group 9 (buaA PKS-NRPS)" = "buaA (PKS-NRPS)"
)

ref_genes <- genes_all |>
  filter(seq_id == "A. alliaceus") |>
  mutate(short_name = unname(short_family[family])) |>
  arrange(start)

# Build 3-state positional PAV matrix across 5 species: Present, Absent, or NA (off-scaffold)
species_order <- c("A. alliaceus", "A. mulundensis", "A. versicolor", "P. vexata", "A. burnettii")
off_scaffold_burnettii <- c(
  "Homolog group 1 (buaR/TF)",
  "Homolog group 2 (buaC ER)",
  "Homolog group 3 (P450-1)",
  "Homolog group 4 (Ankyrin)"
)

pav_rows <- bind_rows(lapply(seq_along(species_order), function(k) {
  sp <- species_order[k]
  present_fams <- unique(genes_all$family[genes_all$seq_id == sp])
  row_y <- k
  ref_genes |>
    transmute(
      seq_id = "A. alliaceus",
      start = start,
      end = end,
      gene = short_name,
      species = sp,
      ymin = row_y - 0.42,
      ymax = row_y + 0.42,
      state = factor(
        ifelse(
          family %in% present_fams,
          "Present",
          ifelse(sp == "A. burnettii" & family %in% off_scaffold_burnettii, NA_character_, "Absent")
        ),
        levels = c("Present", "Absent")
      )
    )
}))

# Compute per-gene occupancy count across the five fungal loci
occupancy <- pav_rows |>
  group_by(seq_id, start, end, gene) |>
  summarise(
    n_present = sum(state == "Present", na.rm = TRUE),
    pos = as.integer(round((first(start) + first(end)) / 2)),
    .groups = "drop"
  )
# @step inputs data head(pav_rows |> filter(species %in% c("A. versicolor", "A. burnettii")), 8)

# @section plot
pav_palette <- c(
  "Present" = "#0F766E",
  "Absent"  = "#FDE68A"
)

p <- ggchord(ref_seq) +
  geom_seq(shape = "line", colour = "#475569", linewidth = 0.6) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = ref_genes,
    position = position_offset(0),
    shape = "arrow_flush",
    thickness = 4.6,
    fill = "#1E3A8A",
    colour = "#0F172A",
    linewidth = 0.3,
    id = "ref_bua"
  ) +
  geom_gene_label(
    aes(label = short_name),
    layer = "ref_bua",
    label_layout = label_layout_fixed(side = "positive", offset = 3.8, orientation = "horizontal"),
    size = 2.7,
    fontface = "bold"
  ) +
  # Top summary bar track: number of species carrying each homologous gene
  geom_track_col(
    aes(seq_id = seq_id, pos = pos, y = n_present),
    data = occupancy,
    track = "occ",
    fill = "#334155",
    colour = "#0F172A",
    width = 950,
    linewidth = 0.2,
    id = "occ_bars"
  ) +
  layout_track("occ", side = "positive", thickness = 13, gap = 9.5) +
  scale_for(
    scale_y_continuous(name = "Occupancy (n)", limits = c(0, 5.5), breaks = c(0, 2, 4, 5)),
    tracks = "occ"
  ) +
  # Multi-row positional PAV matrix below reference locus via geom_track_rect()
  geom_track_rect(
    aes(seq_id = seq_id, start = start, end = end, ymin = ymin, ymax = ymax, fill = state),
    data = pav_rows,
    track = "pav",
    colour = "#FFFFFF",
    linewidth = 0.45,
    id = "pav_matrix"
  ) +
  layout_track("pav", side = "negative", thickness = 34, gap = 5.5) +
  scale_for(
    scale_y_continuous(
      name = NULL,
      limits = c(0.45, 5.55),
      breaks = seq_along(species_order),
      labels = species_order
    ),
    tracks = "pav"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Gene PAV state",
      values = pav_palette,
      breaks = c("Present", "Absent", NA),
      na.value = "#CBD5E1",
      na.translate = TRUE,
      labels = c("Present (homolog detected)", "Absent (gene loss)", "Off-scaffold (NA)"),
      guide = guide_legend(nrow = 1)
    ),
    layers = "pav_matrix"
  ) +
  scale_seq_continuous(guide = "none") +
  annotation_seq_scalebar(length = 5000, location = "bottomright") +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 12.5, face = "bold"),
    plot.subtitle = element_text(size = 8.8, colour = "grey35"),
    plot.margin = margin(10, 16, 10, 22)
  ) +
  labs(
    title = "Pan-genome three-state gene presence-absence (PAV) across five fungal bua loci",
    subtitle = "Reference A. alliaceus locus (27.6 kb) with occupancy above and Present / Absent / Off-scaffold (grey NA) matrix below"
  )
p
