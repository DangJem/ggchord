# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load real NCBI RefSeq Arabidopsis thaliana chloroplast genome (NC_000932.1, 154,478 bp)
gene_path <- system.file(
  "extdata", "practice", "arabidopsis_cp_genes.tsv",
  package = "ggchord"
)
gc_path <- system.file(
  "extdata", "practice", "arabidopsis_cp_gc.tsv",
  package = "ggchord"
)

cp_seq <- as_ggchord_seq(data.frame(
  seq_id = "Ath_cpDNA",
  length = 154478L
))
cp_genes <- read.delim(gene_path, stringsAsFactors = FALSE)
cp_gc <- read.delim(gc_path, stringsAsFactors = FALSE) |>
  mutate(
    gc_dev = gc_pct - mean(gc_pct),
    skew_sign = ifelse(gc_skew >= 0, "G > C (+)", "C > G (-)")
  )

# Nucleotide-exact quadripartite chloroplast architecture (LSC / IRb / SSC / IRa)
quad_regions <- data.frame(
  seq_id = "Ath_cpDNA",
  start = c(1L, 84171L, 110435L, 128215L),
  end = c(84170L, 110434L, 128214L, 154478L),
  region = factor(
    c("LSC (84.2 kb)", "IRb (26.3 kb)", "SSC (17.8 kb)", "IRa (26.3 kb)"),
    levels = c("LSC (84.2 kb)", "IRb (26.3 kb)", "SSC (17.8 kb)", "IRa (26.3 kb)")
  ),
  stringsAsFactors = FALSE
)

# Exact 26,264 bp inverted repeat pair connecting IRb and IRa in reverse orientation
ir_ribbon <- data.frame(
  seq_id = "Ath_cpDNA", start = 84171L, end = 110434L, strand = "+",
  seq_id2 = "Ath_cpDNA", start2 = 128215L, end2 = 154478L, strand2 = "-",
  stringsAsFactors = FALSE
)

# Select landmark photosynthetic, ATP synthase, Rubisco, and rRNA genes for clear radial labels
landmark_names <- c(
  "psbA", "atpA", "rpoB", "rpoC2", "psbD", "psaB", "psaA",
  "rbcL", "atpB", "petA", "psbB", "rpl2", "ndhB", "rrn16", "rrn23",
  "ndhF", "ndhA", "ycf1", "ycf2"
)
cp_labels <- cp_genes |>
  filter(gene %in% landmark_names) |>
  group_by(gene) |>
  slice(1L) |>
  ungroup()
# @step inputs data quad_regions

# @section plot
module_levels <- c(
  "Photosystem I", "Photosystem II", "ATP synthase", "Cytochrome b6/f",
  "NADH dehydrogenase", "Rubisco", "RNA polymerase",
  "Ribosomal proteins", "rRNA", "tRNA", "Other / ORF"
)
module_palette <- c(
  "Photosystem I"      = "#15803D",
  "Photosystem II"     = "#22C55E",
  "ATP synthase"       = "#84CC16",
  "Cytochrome b6/f"    = "#0D9488",
  "NADH dehydrogenase" = "#EAB308",
  "Rubisco"            = "#DC2626",
  "RNA polymerase"     = "#EA580C",
  "Ribosomal proteins" = "#2563EB",
  "rRNA"               = "#7C3AED",
  "tRNA"               = "#DB2777",
  "Other / ORF"        = "#94A3B8"
)
quad_palette <- c(
  "LSC (84.2 kb)" = "#E2E8F0",
  "IRb (26.3 kb)" = "#FDE68A",
  "SSC (17.8 kb)" = "#BFDBFE",
  "IRa (26.3 kb)" = "#FDE68A"
)

cp_genes_plot <- cp_genes |>
  mutate(
    module = factor(module, levels = module_levels),
    label = ifelse(gene %in% landmark_names & !duplicated(gene), gene, NA_character_)
  )

p <- ggchord(cp_seq) +
  geom_seq(shape = "band", thickness = 2.6, fill = "#F8FAFC", colour = "#475569", linewidth = 0.4) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end, fill = region),
    data = quad_regions,
    colour = "#475569",
    linewidth = 0.35,
    id = "quad_ring"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Quadripartite region",
      values = quad_palette,
      guide = guide_legend(ncol = 2)
    ),
    layers = "quad_ring"
  ) +
  # Internal inverted-repeat ribbon linking IRb and IRa across the inner hollow
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2
    ),
    data = ir_ribbon,
    position = position_offset_ends(offset = -24, offset2 = -24),
    fill = "#F59E0B",
    colour = "#D97706",
    linewidth = 0.3,
    alpha = 0.22,
    curvature = 0.65
  ) +
  # Outer (+) and inner (-) strand chloroplast genes flanking the quadripartite ring
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = module),
    data = cp_genes_plot |> filter(strand == "+"),
    position = position_offset(4.2),
    shape = "block",
    thickness = 3.2,
    colour = "#0F172A",
    linewidth = 0.16,
    id = "cp_genes_plus"
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = module),
    data = cp_genes_plot |> filter(strand == "-"),
    position = position_offset(-4.2),
    shape = "block",
    thickness = 3.2,
    colour = "#0F172A",
    linewidth = 0.16,
    id = "cp_genes_minus"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Functional module",
      values = module_palette,
      guide = guide_legend(ncol = 2)
    ),
    layers = c("cp_genes_plus", "cp_genes_minus")
  ) +
  # Inner quantitative track 1: 1 kb window GC content deviation from genome mean (36.3%)
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc_dev),
    data = cp_gc,
    track = "gc",
    fill = "#475569",
    colour = "#1E293B",
    linewidth = 0.35,
    alpha = 0.45
  ) +
  # Inner quantitative track 2: 1 kb window GC skew (G-C)/(G+C)
  geom_track_col(
    aes(seq_id = seq_id, pos = pos, y = gc_skew, fill = skew_sign),
    data = cp_gc,
    track = "skew",
    colour = NA,
    width = 920,
    bounds = "clip",
    id = "gc_skew"
  ) +
  scale_for(
    scale_fill_manual(
      name = "GC skew",
      values = c("G > C (+)" = "#0284C7", "C > G (-)" = "#E11D48"),
      guide = guide_legend(ncol = 2)
    ),
    layers = "gc_skew"
  ) +
  layout_track("gc", side = "negative", order = 1, thickness = 7.0, gap = 8.2) +
  layout_track("skew", side = "negative", order = 2, thickness = 7.0, gap = 2.8) +
  scale_for(
    scale_y_continuous(limits = c(-12, 22), breaks = c(-10, 15), name = "dGC%"),
    tracks = "gc"
  ) +
  scale_for(
    scale_y_continuous(limits = c(-0.22, 0.22), breaks = c(-0.2, 0.2), name = "Skew"),
    tracks = "skew"
  ) +
  geom_gene_label(
    aes(label = label),
    layer = "cp_genes_plus",
    size = 2.7,
    fontface = "bold.italic",
    na.rm = TRUE
  ) +
  geom_gene_label(
    aes(label = label),
    layer = "cp_genes_minus",
    size = 2.7,
    fontface = "bold.italic",
    na.rm = TRUE
  ) +
  geom_seq_label_circle_center(
    aes(label = "Arabidopsis thaliana\nChloroplast (NC_000932.1)\n154,478 bp"),
    size = 3.1,
    fontface = "bold",
    colour = "#1E293B"
  ) +
  scale_seq_continuous(
    breaks = seq(0, 140000, by = 20000),
    labels = function(x) paste0(x / 1000, " kb")
  ) +
  coord_circular(start_angle = 0, fit = "labels") +
  theme_ggchord_minimal() +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.text = element_text(size = 7.8),
    legend.title = element_text(size = 8.4, face = "bold"),
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 8.6, colour = "grey35"),
    plot.margin = margin(8, 10, 8, 8)
  ) +
  labs(
    title = "Arabidopsis thaliana chloroplast genome (NC_000932.1, 154.5 kb)",
    subtitle = "Quadripartite LSC / IRb / SSC / IRa structure, strand-separated genes, 1 kb GC% & GC skew, and IRb-IRa repeat ribbon"
  )
p
