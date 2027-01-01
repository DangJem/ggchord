# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load real UCSC GRCh38 cytogenetic ideogram bands (chr1, chr6, chr7, chr11, chr17, chrX)
cyto_path <- system.file(
  "extdata", "practice", "hg38_cytobands.tsv",
  package = "ggchord"
)
cyto <- read.delim(cyto_path, stringsAsFactors = FALSE)

chrom_order <- c("chr1", "chr6", "chr7", "chr11", "chr17", "chrX")
chroms <- cyto |>
  group_by(seq_id) |>
  summarise(length = max(end), .groups = "drop") |>
  mutate(seq_id = factor(seq_id, levels = chrom_order)) |>
  arrange(seq_id) |>
  mutate(seq_id = as.character(seq_id)) |>
  as_ggchord_seq()

# Separate ordinary Giemsa bands from opposing p/q-arm centromere triangles (acen)
stain_levels <- c("gneg", "gpos25", "gpos50", "gpos75", "gpos100", "gvar", "acen")
arm_bands <- cyto |>
  filter(stain != "acen") |>
  mutate(
    strand = "+",
    stain = factor(stain, levels = stain_levels)
  )

centromeres <- cyto |>
  filter(stain == "acen") |>
  mutate(
    strand = ifelse(grepl("^p", band), "+", "-"),
    stain = factor(stain, levels = stain_levels)
  )

# Canonical GRCh38 landmark loci (RefSeq midpoints in bp)
landmarks <- data.frame(
  seq_id = c(
    "chr1", "chr1", "chr6", "chr6", "chr7", "chr7",
    "chr11", "chr11", "chr17", "chr17", "chrX", "chrX"
  ),
  pos = c(
    11796321L, 55052218L, 29942532L, 151807682L, 55119707L, 117559590L,
    5227071L, 108222484L, 7676594L, 43094860L, 32291192L, 154835792L
  ),
  locus = c(
    "MTHFR", "PCSK9", "HLA-A", "ESR1", "EGFR", "CFTR",
    "HBB", "ATM", "TP53", "BRCA1", "DMD", "F8"
  ),
  category = factor(
    c(
      "Metabolic", "Metabolic", "Immune", "Signalling", "Oncology", "Channelopathy",
      "Haematology", "Oncology", "Oncology", "Oncology", "Neuromuscular", "Haematology"
    ),
    levels = c("Oncology", "Haematology", "Metabolic", "Immune", "Signalling", "Channelopathy", "Neuromuscular")
  ),
  stringsAsFactors = FALSE
)
# @step inputs data head(cyto, 8)

# @section plot
# Standard ISCN / UCSC Giemsa staining grayscale + crimson centromere accent
giemsa_palette <- c(
  "gneg"    = "#F8FAFC",
  "gpos25"  = "#CBD5E1",
  "gpos50"  = "#94A3B8",
  "gpos75"  = "#475569",
  "gpos100" = "#0F172A",
  "gvar"    = "#D6D3D1",
  "acen"    = "#B91C1C"
)

locus_palette <- c(
  "Oncology"      = "#DC2626",
  "Haematology"   = "#0F766E",
  "Metabolic"     = "#D97706",
  "Immune"        = "#2563EB",
  "Signalling"    = "#7C3AED",
  "Channelopathy" = "#0891B2",
  "Neuromuscular" = "#DB2777"
)

p <- ggchord(chroms) +
  geom_seq(shape = "line", colour = "#CBD5E1", linewidth = 0.4) +
  # Giemsa cytoband blocks forming the p and q chromosome arms
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = stain),
    data = arm_bands,
    position = position_offset(0),
    shape = "block",
    thickness = 5.2,
    colour = "#334155",
    linewidth = 0.22,
    id = "cytobands"
  ) +
  # Opposing p-arm (+) and q-arm (-) triangles forming the hourglass centromere pinch
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = stain),
    data = centromeres,
    position = position_offset(0),
    shape = "triangle",
    thickness = 5.2,
    colour = "#7F1D1D",
    linewidth = 0.3,
    id = "centromeres"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Giemsa stain",
      values = giemsa_palette,
      drop = FALSE,
      guide = guide_legend(nrow = 1)
    ),
    layers = c("cytobands", "centromeres")
  ) +
  # Landmark clinical/genomic loci pinned above each ideogram with lollipop markers
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = category, fill = category),
    data = landmarks,
    position = position_offset(2.6),
    shape = "lollipop",
    size = 4.6,
    linewidth = 0.5,
    id = "loci"
  ) +
  scale_for(
    scale_colour_manual(name = "Locus class", values = locus_palette, guide = guide_legend(nrow = 1)),
    layers = "loci"
  ) +
  scale_for(
    scale_fill_manual(name = "Locus class", values = locus_palette, guide = "none"),
    layers = "loci"
  ) +
  geom_site_label(
    aes(label = locus),
    layer = "loci",
    label_layout = label_layout_fixed(side = "positive", offset = 6.8, offset_along = 2.8),
    hjust = 0,
    size = 2.75,
    fontface = "bold.italic",
    colour = "#0F172A"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.5),
    hjust = 1,
    size = 3.1,
    fontface = "bold",
    colour = "#1E293B"
  ) +
  layout_sequences(order = chrom_order, gap = 16) +
  scale_seq_continuous(guide = "none") +
  annotation_seq_scalebar(length = 50e6, location = "bottomright") +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1.5, "mm"),
    legend.text = element_text(size = 7.8),
    legend.title = element_text(size = 8.2, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.6, colour = "grey35", hjust = 0),
    plot.margin = margin(10, 14, 10, 18)
  ) +
  labs(
    title = "Human GRCh38 cytogenetic chromosome ideograms and landmark loci",
    subtitle = "UCSC cytoBandIdeo Giemsa blocks, opposing triangle centromere pinches (acen), and RefSeq locus lollipops"
  )
p
