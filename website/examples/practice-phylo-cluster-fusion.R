# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load five fungal burnettramic acid (bua) gene clusters (clinker MIT dataset)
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
  as_ggchord_seq()
genes <- read.delim(gene_path, stringsAsFactors = FALSE)
links <- read.delim(link_path, stringsAsFactors = FALSE)

# Phylogenetic display order (top to bottom) from pairwise cluster similarity
species_order <- c(
  "A. burnettii",
  "A. alliaceus",
  "A. mulundensis",
  "A. versicolor",
  "P. vexata"
)

# Build UPGMA tree segments matching species_order (y = 5 at top down to 1 at bottom)
tip_y <- setNames(seq(length(species_order), 1), species_order)
# Clade merge heights (1 - identity/100) from conserved core homologs
h1 <- 0.08  # A. burnettii + A. alliaceus
h2 <- 0.16  # + A. mulundensis
h3 <- 0.25  # + A. versicolor
h4 <- 0.44  # + P. vexata (outgroup)

y_12  <- mean(tip_y[c("A. burnettii", "A. alliaceus")])
y_123 <- mean(c(y_12, tip_y["A. mulundensis"]))
y_1234 <- mean(c(y_123, tip_y["A. versicolor"]))
y_root <- mean(c(y_1234, tip_y["P. vexata"]))

# Rectangular cladogram/phylogram coordinates (root on left at 0, tips on right at h4)
tree_h <- data.frame(
  x    = c(h4 - h1, h4 - h1, h4 - h2, h4 - h2, h4 - h3, h4 - h3, 0,       0),
  xend = c(h4,      h4,      h4 - h1, h4,      h4 - h2, h4,      h4 - h3, h4),
  y    = c(tip_y["A. burnettii"], tip_y["A. alliaceus"], y_12, tip_y["A. mulundensis"],
           y_123, tip_y["A. versicolor"], y_1234, tip_y["P. vexata"]),
  yend = c(tip_y["A. burnettii"], tip_y["A. alliaceus"], y_12, tip_y["A. mulundensis"],
           y_123, tip_y["A. versicolor"], y_1234, tip_y["P. vexata"])
)
tree_v <- data.frame(
  x    = c(h4 - h1, h4 - h2, h4 - h3, 0),
  xend = c(h4 - h1, h4 - h2, h4 - h3, 0),
  y    = c(tip_y["A. alliaceus"], tip_y["A. mulundensis"], tip_y["A. versicolor"], tip_y["P. vexata"]),
  yend = c(tip_y["A. burnettii"], y_12, y_123, y_1234)
)
tree_tips <- data.frame(
  seq_id = species_order,
  x = h4,
  y = unname(tip_y[species_order]),
  stringsAsFactors = FALSE
)

# Summarize core-family presence and protein-length metrics per species
core_fams <- c(
  "Homolog group 9 (buaA PKS-NRPS)",
  "Homolog group 8 (buaF)",
  "Homolog group 7 (P450-2)",
  "Homolog group 6 (buaE)",
  "Homolog group 5 (buaB)",
  "Homolog group 3 (P450-1)",
  "Homolog group 2 (buaC ER)",
  "Homolog group 1 (buaR/TF)"
)
short_col <- c(
  "Homolog group 9 (buaA PKS-NRPS)" = "buaA",
  "Homolog group 8 (buaF)"          = "buaF",
  "Homolog group 7 (P450-2)"        = "P450-2",
  "Homolog group 6 (buaE)"          = "buaE",
  "Homolog group 5 (buaB)"          = "buaB",
  "Homolog group 3 (P450-1)"        = "P450-1",
  "Homolog group 2 (buaC ER)"       = "buaC",
  "Homolog group 1 (buaR/TF)"       = "buaR"
)

heat_df <- bind_rows(lapply(species_order, function(sp) {
  sub_g <- genes |> filter(seq_id == sp)
  data.frame(
    seq_id = sp,
    gene_col = factor(unname(short_col[core_fams]), levels = unname(short_col[core_fams])),
    aa_len = vapply(core_fams, function(fm) {
      hit <- sub_g$aa_len[sub_g$family == fm]
      if (length(hit)) hit[1L] else NA_integer_
    }, integer(1)),
    stringsAsFactors = FALSE
  )
})) |>
  mutate(log10_aa = log10(aa_len))
# @step inputs data head(heat_df, 8)

# @section plot
# Panel 1: External ggplot2 phylogeny (continuous y = 5..1)
p_tree <- ggplot() +
  geom_segment(aes(x = x, xend = xend, y = y, yend = yend), data = tree_h,
               linewidth = 0.65, colour = "#334155") +
  geom_segment(aes(x = x, xend = xend, y = y, yend = yend), data = tree_v,
               linewidth = 0.65, colour = "#334155") +
  geom_point(aes(x = x, y = y), data = tree_tips, size = 2.2, colour = "#0F172A") +
  geom_text(aes(x = x + 0.025, y = y, label = seq_id), data = tree_tips,
            hjust = 0, fontface = "italic", size = 3.0, colour = "#0F172A") +
  coord_cartesian(xlim = c(-0.04, h4 + 0.38), clip = "off") +
  labs(title = "A. Phylogeny", subtitle = "Core bua similarity") +
  theme_minimal(base_size = 9) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.2, colour = "grey35"),
    plot.margin = margin(6, 2, 10, 6)
  )

# Panel 2: Collinear ggchord BGC synteny (reference panel for align_rows)
family_short <- c(
  "Homolog group 9 (buaA PKS-NRPS)" = "buaA (PKS-NRPS)",
  "Homolog group 8 (buaF)"          = "buaF",
  "Homolog group 7 (P450-2)"        = "P450-2",
  "Homolog group 6 (buaE)"          = "buaE",
  "Homolog group 5 (buaB)"          = "buaB",
  "Homolog group 4 (Ankyrin)"       = "Ankyrin",
  "Homolog group 3 (P450-1)"        = "P450-1",
  "Homolog group 2 (buaC ER)"       = "buaC (ER)",
  "Homolog group 1 (buaR/TF)"       = "buaR (TF)",
  "Flanking / unique"               = "Flanking"
)
family_palette <- c(
  "buaA (PKS-NRPS)" = "#D55E00",
  "buaF"            = "#E69F00",
  "P450-2"          = "#009E73",
  "buaE"            = "#0072B2",
  "buaB"            = "#CC79A7",
  "Ankyrin"         = "#56B4E9",
  "P450-1"          = "#2A9D8F",
  "buaC (ER)"       = "#7C3AED",
  "buaR (TF)"       = "#C026D3",
  "Flanking"        = "#CBD5E1"
)

genes_plot <- genes |>
  mutate(family = factor(unname(family_short[family]), levels = unname(family_short)))

p_clusters <- ggchord(clusters) +
  geom_seq(shape = "line", colour = "#94A3B8", linewidth = 0.55) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = identity_pct
    ),
    data = links,
    curvature = 0.45,
    colour = NA,
    alpha = 0.38,
    id = "bua_links"
  ) +
  scale_for(
    scale_fill_gradientn(
      name = "Identity (%)",
      colours = c("#E2E8F0", "#94A3B8", "#475569", "#1E293B"),
      limits = c(30, 100),
      breaks = c(30, 65, 100),
      guide = guide_colorbar(barwidth = unit(32, "mm"), barheight = unit(3.2, "mm"))
    ),
    layers = "bua_links"
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = family),
    data = genes_plot,
    position = position_offset(0),
    shape = "arrow_flush",
    thickness = 3.8,
    colour = "#0F172A",
    linewidth = 0.25,
    id = "bua_genes"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Gene family",
      values = family_palette,
      guide = guide_legend(ncol = 5)
    ),
    layers = "bua_genes"
  ) +
  layout_sequences(
    order = species_order,
    orientation = c("A. burnettii" = -1, "P. vexata" = -1),
    gap = 14
  ) +
  scale_seq_continuous(guide = "none") +
  coord_collinear(axis = "x", align = "start", fit = "geometry", expand = TRUE) +
  labs(title = "B. Biosynthetic gene cluster synteny", subtitle = "5 fungal bua loci (22.1-27.6 kb)") +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 7.6),
    legend.title = element_text(size = 8.2, face = "bold"),
    plot.title = element_text(size = 10.5, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.2, colour = "grey35", hjust = 0),
    plot.margin = margin(6, 6, 10, 4)
  )

# Panel 3: External ggplot2 protein-length heatmap (discrete y aligned automatically)
p_heat <- ggplot(heat_df, aes(x = gene_col, y = seq_id, fill = log10_aa)) +
  geom_tile(colour = "#FFFFFF", linewidth = 0.6, height = 0.62) +
  scale_fill_gradient(
    name = "log10(aa length)",
    low = "#DBEAFE",
    high = "#1E3A8A",
    na.value = "#E2E8F0",
    limits = c(2.2, 3.65),
    breaks = c(2.3, 3.0, 3.6),
    guide = guide_colorbar(barwidth = unit(36, "mm"), barheight = unit(3.2, "mm"))
  ) +
  labs(title = "C. Core protein length", subtitle = "Grey = absent / off-scaffold") +
  theme_minimal(base_size = 9) +
  theme(
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 7.6, angle = 40, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 8.2, face = "bold"),
    legend.text = element_text(size = 7.6),
    plot.title = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.2, colour = "grey35"),
    plot.margin = margin(6, 8, 10, 4)
  )

# Fuse all three panels with exact physical row-center alignment (align_rows)
p <- ggchord_fusion(
  list(tree = p_tree, clusters = p_clusters, heat = p_heat),
  layout = layout_fusion_grid(
    matrix(c("tree", "clusters", "heat"), nrow = 1),
    widths = c(0.85, 2.05, 1.05),
    gap = 3,
    align_rows = list(c("clusters", "tree", "heat"))
  ),
  guides = "collect"
)
p
