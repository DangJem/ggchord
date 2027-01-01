# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

mt_path <- system.file(
  "extdata", "practice", "human_rcrs_mtdna.tsv",
  package = "ggchord"
)
mt_raw <- read.delim(mt_path, stringsAsFactors = FALSE)

seqs <- data.frame(
  seq_id = "NC_012920.1",
  length = 16569L,
  topology = "circular",
  domain_type = "cell",
  stringsAsFactors = FALSE
)

# Separate origin-crossing D-loop control region from coding, rRNA, and tRNA genes
dloop <- mt_raw |> filter(feature_type == "D-loop")
major_genes <- mt_raw |>
  filter(feature_type %in% c("CDS", "rRNA")) |>
  mutate(
    gene_class = case_when(
      feature_type == "rRNA" ~ "rRNA (12S / 16S)",
      grepl("^ND", name) ~ "Complex I (NADH)",
      grepl("^COX", name) ~ "Complex IV (COX)",
      grepl("^ATP", name) ~ "Complex V (ATP synthase)",
      name == "CYTB" ~ "Complex III (CYTB)",
      TRUE ~ "Other CDS"
    )
  )
trnas <- mt_raw |> filter(feature_type == "tRNA")
# @step inputs data table(mt_raw$feature_type, mt_raw$strand)

# @section plot
mt_palette <- c(
  "Complex I (NADH)" = "#2B6CB0",
  "Complex III (CYTB)" = "#805AD5",
  "Complex IV (COX)" = "#C53030",
  "Complex V (ATP synthase)" = "#D69E2E",
  "rRNA (12S / 16S)" = "#0F766E"
)

ggchord(seqs, aes(seq_id = seq_id, length = length, topology = topology)) +
  geom_seq(colour = "#475569", linewidth = 0.7) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = dloop,
    fill = "#FDE68A", colour = "#B45309", linewidth = 0.35, thickness = 4.2,
    inherit.aes = FALSE
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = gene_class),
    data = major_genes, id = "mt_genes",
    position = position_lanes_strand(clearance = 1.6, lane_gap = 1.0),
    colour = "#1E293B", linewidth = 0.28, thickness = 3.2, inherit.aes = FALSE
  ) +
  scale_for(
    scale_fill_manual(name = "Mitochondrial complex", values = mt_palette),
    layers = "mt_genes"
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = trnas,
    shape = "block", fill = "#64748B", colour = "#1E293B", linewidth = 0.2,
    position = position_lanes_strand(clearance = 0.2, lane_gap = 0.4),
    thickness = 1.6, inherit.aes = FALSE
  ) +
  geom_feature_label(
    aes(seq_id = seq_id, start = start, end = end, label = name),
    data = major_genes, layer = "mt_genes",
    size = 2.9, fontface = "bold", colour = "#1E293B", inherit.aes = FALSE
  ) +
  geom_seq_label_circle_center(
    aes(label = "Homo sapiens mtDNA\nrCRS (NC_012920.1)\n16,569 bp"),
    size = 3.4, fontface = "bold", colour = "#1E293B"
  ) +
  scale_seq_continuous(
    breaks = seq(0, 16000, by = 2000),
    labels = function(x) paste0(x / 1000, " kb")
  ) +
  coord_circular(start_angle = 0, direction = "clockwise", fit = "labels", expand = TRUE) +
  labs(
    title = "Human mitochondrial reference genome (rCRS, NC_012920.1)",
    subtitle = "Heavy (+) outer and light (-) inner strand CDS/rRNA arrows, 22 tRNA blocks, and origin-crossing D-loop (gold)"
  ) +
  theme_ggchord_publication()
