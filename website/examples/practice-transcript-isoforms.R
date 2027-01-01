# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load Ensembl human SOD1 isoform annotations and GTEx splice junctions
anno_path <- system.file(
  "extdata", "practice", "ggtranscript_sod1_annotation.tsv",
  package = "ggchord"
)
junc_path <- system.file(
  "extdata", "practice", "ggtranscript_sod1_junctions.tsv",
  package = "ggchord"
)

sod1_anno <- read.delim(anno_path, stringsAsFactors = FALSE)
sod1_junc <- read.delim(junc_path, stringsAsFactors = FALSE)

# Shift genomic coordinates on chr21 to locus-relative 1-based bp
locus_start <- min(sod1_anno$start)
locus_end   <- max(sod1_anno$end)
locus_len   <- locus_end - locus_start + 1L

isoforms <- c("SOD1-201", "SOD1-202", "SOD1-203", "SOD1-204")
iso_labels <- c(
  "SOD1-201" = "SOD1-201 (protein coding)",
  "SOD1-202" = "SOD1-202 (protein coding)",
  "SOD1-203" = "SOD1-203 (retained intron)",
  "SOD1-204" = "SOD1-204 (processed)"
)

seqs <- data.frame(
  seq_id = isoforms,
  length = rep(locus_len, length(isoforms)),
  domain_type = "cell",
  topology = "linear",
  display_label = unname(iso_labels[isoforms]),
  stringsAsFactors = FALSE
) |>
  as_ggchord_seq()

# Separate exons (thin UTR/non-coding blocks) and CDS (thick coding blocks)
exons <- sod1_anno |>
  filter(type == "exon", transcript_name %in% isoforms) |>
  transmute(
    seq_id = transcript_name,
    start = start - locus_start + 1L,
    end = end - locus_start + 1L,
    strand = strand,
    feature_class = ifelse(
      transcript_biotype == "protein_coding",
      "UTR / exon",
      "Non-coding / retained-intron exon"
    )
  )

cds <- sod1_anno |>
  filter(type == "CDS", transcript_name %in% isoforms) |>
  transmute(
    seq_id = transcript_name,
    start = start - locus_start + 1L,
    end = end - locus_start + 1L,
    strand = strand,
    feature_class = "CDS"
  )

codons <- sod1_anno |>
  filter(type %in% c("start_codon", "stop_codon"), transcript_name %in% isoforms) |>
  transmute(
    seq_id = transcript_name,
    pos = as.integer(round((start + end) / 2)) - locus_start + 1L,
    codon_type = ifelse(type == "start_codon", "Start codon (ATG)", "Stop codon")
  )

# Project observed GTEx splice junctions onto the canonical SOD1-201 row
junctions <- sod1_junc |>
  transmute(
    seq_id = "SOD1-201",
    pos = pmax(1L, pmin(locus_len, start - locus_start + 1L)),
    seq_id2 = "SOD1-201",
    pos2 = pmax(1L, pmin(locus_len, end - locus_start + 1L)),
    mean_count = mean_count
  )
# @step inputs data head(exons, 6)

# @section plot

feature_palette <- c(
  "CDS" = "#1D4ED8",
  "UTR / exon" = "#93C5FD",
  "Non-coding / retained-intron exon" = "#D97706"
)

codon_palette <- c(
  "Start codon (ATG)" = "#15803D",
  "Stop codon" = "#DC2626"
)

p <- ggchord(seqs) +
  # Backbone represents the intronic span of each transcript isoform
  geom_seq(shape = "line", colour = "#64748B", linewidth = 0.55) +
  # Exon footprints (UTR and non-coding exons)
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = feature_class),
    data = exons,
    shape = "block",
    thickness = 2.6,
    colour = "#1E293B",
    linewidth = 0.25,
    id = "exons"
  ) +
  # Thicker coding sequence (CDS) blocks overlaid on the same isoform backbone
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = feature_class),
    data = cds,
    shape = "block",
    thickness = 5.2,
    colour = "#0F172A",
    linewidth = 0.3,
    id = "cds"
  ) +
  scale_fill_manual(name = "Transcript element", values = feature_palette) +
  # Start and stop codon markers
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = codon_type),
    data = codons,
    shape = "lollipop",
    size = 2.4,
    id = "codons"
  ) +
  scale_for(
    scale_colour_manual(name = "Translation boundary", values = codon_palette),
    layers = "codons"
  ) +
  # Real GTEx splice junction arcs above canonical SOD1-201
  geom_link_line(
    aes(
      seq_id = seq_id, pos = pos,
      seq_id2 = seq_id2, pos2 = pos2,
      linewidth = mean_count
    ),
    data = junctions,
    side = "positive",
    arc_scale = "sqrt",
    curvature = 0.65,
    colour = "#7C3AED",
    alpha = 0.72,
    id = "junc"
  ) +
  scale_linewidth_continuous(
    name = "GTEx mean junction count",
    range = c(0.45, 2.1),
    breaks = c(0.5, 1.5, 4.0)
  ) +
  geom_seq_label(
    aes(label = display_label),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.5),
    hjust = 1,
    size = 3.0,
    fontface = "bold"
  ) +
  scale_seq_continuous(
    breaks = c(1, 3000, 6000, locus_len),
    labels = function(x) sprintf("%.3f Mb", (locus_start + x - 1) / 1e6),
    guide = guide_seq_axis(sequences = "SOD1-204")
  ) +
  annotation_seq_scalebar(length = 1000, location = "bottomright") +
  layout_sequences(order = isoforms, gap = 15) +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    plot.title = element_text(size = 12.5, face = "bold"),
    plot.subtitle = element_text(size = 9.0, colour = "grey35"),
    plot.margin = margin(10, 14, 10, 14)
  ) +
  labs(
    title = "Human SOD1 multi-isoform transcript structure and GTEx splice junctions",
    subtitle = "Chr21:31,659,666-31,668,931 (+) — thin UTR/non-coding exons, thick CDS, translation boundaries and splice arcs"
  )
p
