# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load real GRCh38 human beta-globin locus (chr11:5,224,000-5,303,000) tables
gene_path <- system.file(
  "extdata", "practice", "encode_hbb_genes.tsv",
  package = "ggchord"
)
ccre_path <- system.file(
  "extdata", "practice", "encode_hbb_ccres.tsv",
  package = "ggchord"
)
dnase_path <- system.file(
  "extdata", "practice", "encode_hbb_dnase.tsv",
  package = "ggchord"
)

genes <- read.delim(gene_path, stringsAsFactors = FALSE)
ccres <- read.delim(ccre_path, stringsAsFactors = FALSE)
dnase <- read.delim(dnase_path, stringsAsFactors = FALSE)

locus_origin <- 5224000L
locus_seq <- as_ggchord_seq(data.frame(
  seq_id = "chr11_HBB",
  length = 79000L,
  start = locus_origin + 1L
))

# Highlight canonical Locus Control Region (LCR) DNase hypersensitive sites HS1-HS5
lcr_peaks <- ccres |>
  filter(nzchar(lcr_label)) |>
  mutate(label_y = 10.8)

# Documented 3C / Capture-C active chromatin hub interactions (Carter et al. 2002; Palstra et al. 2003)
peak_pos <- setNames(lcr_peaks$pos, lcr_peaks$lcr_label)
gene_tss <- setNames(genes$tss, genes$gene)

e2g_links <- data.frame(
  seq_id = "chr11_HBB",
  pos = unname(peak_pos[c("HS2", "HS2", "HS3", "HS3", "HS4", "HS1")]),
  seq_id2 = "chr11_HBB",
  pos2 = unname(gene_tss[c("HBB", "HBG1", "HBB", "HBG2", "HBD", "HBE1")]),
  feature_id2 = c("HBB", "HBG1", "HBB", "HBG2", "HBD", "HBE1"),
  stage = factor(
    c("Adult (HBB/HBD)", "Fetal (HBG1/HBG2)", "Adult (HBB/HBD)",
      "Fetal (HBG1/HBG2)", "Adult (HBB/HBD)", "Embryonic (HBE1)"),
    levels = c("Adult (HBB/HBD)", "Fetal (HBG1/HBG2)", "Embryonic (HBE1)")
  ),
  stringsAsFactors = FALSE
)

# Intra-LCR chromatin hub contacts between adjacent hypersensitive sites
lcr_hub <- data.frame(
  seq_id = "chr11_HBB",
  pos = unname(peak_pos[c("HS1", "HS2", "HS3", "HS4")]),
  seq_id2 = "chr11_HBB",
  pos2 = unname(peak_pos[c("HS2", "HS3", "HS4", "HS5")]),
  stringsAsFactors = FALSE
)
# @step inputs data e2g_links

# @section plot
ccre_levels <- c("dELS", "pELS", "PLS", "DNase-H3K4me3", "CTCF-only")
ccre_palette <- c(
  "dELS"          = "#D97706",
  "pELS"          = "#F59E0B",
  "PLS"           = "#DC2626",
  "DNase-H3K4me3" = "#7C3AED",
  "CTCF-only"     = "#0284C7"
)

gene_levels <- c(
  "Adult globin", "Fetal globin", "Embryonic globin",
  "Pseudogene / lncRNA", "Flanking OR"
)
gene_palette <- c(
  "Adult globin"        = "#0F766E",
  "Fetal globin"        = "#2563EB",
  "Embryonic globin"    = "#9333EA",
  "Pseudogene / lncRNA" = "#94A3B8",
  "Flanking OR"         = "#CBD5E1"
)

link_palette <- c(
  "Adult (HBB/HBD)"   = "#0F766E",
  "Fetal (HBG1/HBG2)" = "#2563EB",
  "Embryonic (HBE1)"  = "#9333EA"
)

ccres_plot <- ccres |>
  mutate(class = factor(class, levels = ccre_levels))

genes_plot <- genes |>
  mutate(group = factor(group, levels = gene_levels))

p <- ggchord(locus_seq) +
  geom_seq(shape = "line", colour = "#64748B", linewidth = 0.55) +
  # Track 1 (upper): ENCODE DNase-seq clusters (0-1000 score)
  geom_track_col(
    aes(seq_id = seq_id, pos = pos, y = score),
    data = dnase,
    track = "dnase",
    fill = "#94A3B8",
    colour = NA,
    alpha = 0.65,
    width = 550
  ) +
  # Track 2 (middle): ENCODE Phase 3 SCREEN cCRE z-score peaks + anchored summit layer
  geom_track_linerange(
    aes(seq_id = seq_id, pos = pos, ymin = 0, ymax = z_score, colour = class),
    data = ccres_plot,
    track = "ccre",
    linewidth = 1.0,
    alpha = 0.85,
    id = "ccre_stems"
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = pos, y = z_score, fill = class),
    data = ccres_plot,
    track = "ccre",
    shape = 21,
    size = 2.6,
    colour = "#0F172A",
    stroke = 0.35,
    id = "ccre_peaks"
  ) +
  geom_track_text(
    aes(seq_id = seq_id, pos = pos, y = label_y, label = lcr_label),
    data = lcr_peaks,
    track = "ccre",
    size = 2.7,
    fontface = "bold",
    colour = "#9A3412"
  ) +
  scale_for(
    scale_colour_manual(values = ccre_palette, guide = "none"),
    layers = "ccre_stems"
  ) +
  scale_for(
    scale_fill_manual(
      name = "ENCODE cCRE",
      values = ccre_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "ccre_peaks"
  ) +
  # Bottom track: NCBI RefSeq curated beta-globin cluster genes
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = group, feature_id = gene),
    data = genes_plot,
    position = position_offset(-15),
    shape = "arrow_flush",
    thickness = 4.4,
    colour = "#0F172A",
    linewidth = 0.28,
    id = "hbb_genes"
  ) +
  scale_for(
    scale_fill_manual(
      name = "RefSeq gene",
      values = gene_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "hbb_genes"
  ) +
  geom_gene_label(
    aes(label = gene),
    data = genes_plot,
    layer = "hbb_genes",
    label_layout = label_layout_repel(side = "negative", offset = 3.5),
    size = 2.8,
    fontface = "bold.italic"
  ) +
  # G05: Enhancer-to-gene links anchored directly from cCRE peak base to gene TSS top edge
  geom_link_line(
    aes(
      seq_id = seq_id, pos = pos,
      seq_id2 = seq_id2, pos2 = pos2,
      feature_id2 = feature_id2,
      colour = stage
    ),
    data = e2g_links,
    layer = "ccre_stems",
    layer2 = "hbb_genes",
    anchor = "negative",
    anchor2 = "positive",
    curvature = 0.85,
    linewidth = 0.9,
    alpha = 0.85,
    arrow = grid::arrow(length = unit(1.7, "mm"), type = "closed"),
    id = "e2g_links"
  ) +
  scale_for(
    scale_colour_manual(
      name = "Active hub loop",
      values = link_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "e2g_links"
  ) +
  # G05: Intra-LCR peak-to-peak arches anchored directly to cCRE peak summits
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
    data = lcr_hub,
    layer = "ccre_peaks",
    layer2 = "ccre_peaks",
    anchor = "positive",
    side = "positive",
    arc_scale = "fixed",
    curvature = 0.04,
    colour = "#9A3412",
    linewidth = 0.55,
    linetype = "dashed",
    alpha = 0.82,
    id = "lcr_hub"
  ) +
  layout_track("ccre", side = "positive", order = 1, thickness = 18, gap = 7) +
  layout_track("dnase", side = "positive", order = 2, thickness = 11, gap = 7) +
  scale_for(
    scale_y_continuous(limits = c(0, 11.4), breaks = c(0, 4, 8), name = "cCRE z"),
    tracks = "ccre"
  ) +
  scale_for(
    scale_y_continuous(limits = c(0, 1000), breaks = c(0, 500, 1000), name = "DNase"),
    tracks = "dnase"
  ) +
  scale_seq_continuous(
    name = NULL,
    breaks = seq(6000, 76000, by = 20000),
    labels = function(x) sprintf("%.2f Mb", (locus_origin + x) / 1e6)
  ) +
  annotation_seq_scalebar(length = 10000, location = "bottomright") +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1.5, "mm"),
    legend.text = element_text(size = 7.8),
    legend.title = element_text(size = 8.2, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.6, colour = "grey35", hjust = 0),
    plot.margin = margin(10, 16, 10, 14)
  ) +
  labs(
    title = "Human beta-globin (HBB) LCR enhancer-to-gene regulatory architecture",
    subtitle = "GRCh38 chr11:5.224-5.303 Mb (ENCODE cCREs & DNase clusters + NCBI RefSeq); links anchored directly to laid-out peaks and genes"
  )
p
