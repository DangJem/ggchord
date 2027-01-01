# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load five fungal burnettramic acid (bua) biosynthetic gene clusters (clinker)
clust_path <- system.file(
  "extdata", "practice", "clinker_bua_clusters.tsv",
  package = "ggchord"
)
gene_path <- system.file(
  "extdata", "practice", "clinker_bua_genes.tsv",
  package = "ggchord"
)
link_path <- system.file(
  "extdata", "practice", "clinker_bua_links.tsv",
  package = "ggchord"
)

clusters <- read.delim(clust_path, stringsAsFactors = FALSE) |>
  mutate(display_label = paste0(seq_id, "\n(", accession, ")")) |>
  as_ggchord_seq()

genes <- read.delim(gene_path, stringsAsFactors = FALSE)
links <- read.delim(link_path, stringsAsFactors = FALSE)

cluster_order <- c(
  "A. burnettii",
  "A. alliaceus",
  "A. mulundensis",
  "A. versicolor",
  "P. vexata"
)

family_levels <- c(
  "Homolog group 9 (buaA PKS-NRPS)",
  "Homolog group 8 (buaF)",
  "Homolog group 7 (P450-2)",
  "Homolog group 6 (buaE)",
  "Homolog group 5 (buaB)",
  "Homolog group 4 (Ankyrin)",
  "Homolog group 3 (P450-1)",
  "Homolog group 2 (buaC ER)",
  "Homolog group 1 (buaR/TF)",
  "Flanking / unique"
)

genes <- genes |>
  mutate(family = factor(family, levels = family_levels))
# @step inputs data head(links, 6)

# @section plot

family_palette <- c(
  "Homolog group 9 (buaA PKS-NRPS)" = "#D55E00",
  "Homolog group 8 (buaF)"          = "#E69F00",
  "Homolog group 7 (P450-2)"        = "#009E73",
  "Homolog group 6 (buaE)"          = "#0072B2",
  "Homolog group 5 (buaB)"          = "#CC79A7",
  "Homolog group 4 (Ankyrin)"       = "#56B4E9",
  "Homolog group 3 (P450-1)"        = "#2A9D8F",
  "Homolog group 2 (buaC ER)"       = "#7C3AED",
  "Homolog group 1 (buaR/TF)"       = "#C026D3",
  "Flanking / unique"               = "#CBD5E1"
)

# Flip A. burnettii and P. vexata for collinear synteny display around buaA
p <- ggchord(clusters) +
  geom_seq(shape = "line", colour = "#94A3B8", linewidth = 0.6) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = identity_pct
    ),
    data = links,
    curvature = 0.45,
    colour = NA,
    alpha = 0.42,
    id = "homolog_links"
  ) +
  scale_for(
    scale_fill_gradientn(
      name = "Protein identity (%)",
      colours = c("#E2E8F0", "#94A3B8", "#475569", "#1E293B"),
      limits = c(30, 100),
      breaks = c(30, 50, 70, 90, 100),
      guide = guide_colorbar(barwidth = unit(55, "mm"), barheight = unit(3.5, "mm"))
    ),
    layers = "homolog_links"
  ) +
  geom_gene(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      fill = family
    ),
    data = genes,
    position = position_offset(0),
    shape = "arrow_flush",
    thickness = 4.4,
    colour = "#0F172A",
    linewidth = 0.28,
    id = "bgc_genes"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Homologous protein family",
      values = family_palette,
      guide = guide_legend(ncol = 3)
    ),
    layers = "bgc_genes"
  ) +
  geom_seq_label(
    aes(label = display_label),
    data = clusters |> filter(!seq_id %in% c("A. burnettii", "P. vexata")),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.5),
    hjust = 1,
    size = 3.0,
    fontface = "italic"
  ) +
  geom_seq_label(
    aes(label = display_label),
    data = clusters |> filter(seq_id %in% c("A. burnettii", "P. vexata")),
    anchor = "end",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = 4.5),
    hjust = 1,
    size = 3.0,
    fontface = "italic"
  ) +
  annotation_seq_scalebar(length = 5000, location = "bottomright") +
  layout_sequences(
    order = cluster_order,
    orientation = c("A. burnettii" = -1, "P. vexata" = -1),
    gap = 19
  ) +
  scale_seq_continuous(guide = "none") +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 8.0),
    legend.title = element_text(size = 8.5, face = "bold"),
    plot.title = element_text(size = 12.5, face = "bold"),
    plot.subtitle = element_text(size = 8.8, colour = "grey35"),
    plot.margin = margin(10, 14, 10, 18)
  ) +
  labs(
    title = "Fungal burnettramic acid (bua) biosynthetic gene cluster comparison",
    subtitle = "Five Aspergillus / Penicillium loci (clinker MIT dataset); A. burnettii and P. vexata displayed in reverse orientation"
  )
p
