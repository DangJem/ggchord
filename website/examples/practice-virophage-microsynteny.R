# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

p_dir <- function(name) {
  system.file("extdata", "practice", name, package = "ggchord")
}

seqs <- read.delim(p_dir("gggenomes_emale_seqs.tsv.gz"), stringsAsFactors = FALSE) |>
  mutate(domain_type = "cell")

genes <- read.delim(p_dir("gggenomes_emale_genes.tsv.gz"), stringsAsFactors = FALSE) |>
  mutate(
    gene_class = case_when(
      grepl("MCP|major capsid", Note, ignore.case = TRUE) ~ "Major capsid (MCP)",
      grepl("mCP|minor capsid|penton", Note, ignore.case = TRUE) ~ "Minor capsid",
      grepl("ATPase|packaging", Note, ignore.case = TRUE) ~ "Packaging ATPase",
      grepl("integrase|recombinase", Note, ignore.case = TRUE) ~ "Integrase",
      grepl("protease", Note, ignore.case = TRUE) ~ "Protease",
      grepl("polymerase|primase|helicase", Note, ignore.case = TRUE) ~ "Replication",
      TRUE ~ "Other CDS"
    )
  )

tirs <- read.delim(p_dir("gggenomes_emale_tirs.tsv.gz"), stringsAsFactors = FALSE) |>
  mutate(element = "Terminal inverted repeat (TIR)")

ngaros <- read.delim(p_dir("gggenomes_emale_ngaros.tsv.gz"), stringsAsFactors = FALSE) |>
  mutate(strand = ".", element = "Integrated Ngaro element")

# Keep adjacent-genome pairwise links along the display order with identity percentage
genome_order <- c("RCC970_016B", "E4-10_086", "Cflag_017B", "BVI_069", "BVI_008A", "E4-10_112")
adj_pairs <- paste(head(genome_order, -1), tail(genome_order, -1), sep = "|")

ava <- read.delim(p_dir("gggenomes_emale_ava.tsv.gz"), stringsAsFactors = FALSE) |>
  mutate(
    identity_pct = 100 * map_match / map_length,
    strand1 = "+",
    strand2 = ifelse(strand == "-", "-", "+"),
    pair_fwd = paste(seq_id, seq_id2, sep = "|"),
    pair_rev = paste(seq_id2, seq_id, sep = "|")
  ) |>
  filter(pair_fwd %in% adj_pairs | pair_rev %in% adj_pairs)

# Convert 0-based half-open 50-bp GC windows [start, end) to 1-based midpoints
gc_win <- read.delim(p_dir("gggenomes_emale_gc.tsv.gz"), stringsAsFactors = FALSE) |>
  transmute(
    seq_id = seq_id,
    pos = as.integer((start + 1L + end) %/% 2L),
    gc_pct = 100 * score
  )
# @step inputs data data.frame(genomes = nrow(seqs), genes = nrow(genes), adjacent_links = nrow(ava), gc_windows = nrow(gc_win))

# @section plot
gene_palette <- c(
  "Major capsid (MCP)" = "#C84B3B",
  "Minor capsid" = "#E08E45",
  "Packaging ATPase" = "#2B6CB0",
  "Integrase" = "#6B46C1",
  "Protease" = "#0F766E",
  "Replication" = "#2F855A",
  "Other CDS" = "#CBD5E1"
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand1,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = identity_pct
    ),
    data = ava, alpha = 0.45, colour = NA, inherit.aes = FALSE
  ) +
  scale_fill_identity_pct(
    name = "Identity (%)",
    guide = guide_colorbar(barwidth = unit(72, "mm"), barheight = unit(3.0, "mm"))
  ) +
  geom_seq(colour = "#475569", linewidth = 0.6) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = ngaros,
    fill = "#FDE68A", colour = "#B45309", linewidth = 0.35, thickness = 4.6, alpha = 0.75,
    inherit.aes = FALSE
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = gene_class),
    data = genes, id = "genes",
    position = position_lanes_strand(clearance = 0.5, lane_gap = 0.5),
    colour = "#1E293B", linewidth = 0.22, thickness = 2.4, inherit.aes = FALSE
  ) +
  scale_for(
    scale_fill_manual(name = "Gene function", values = gene_palette),
    layers = "genes"
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = tirs,
    fill = "#0F172A", colour = NA, thickness = 3.4, inherit.aes = FALSE
  ) +
  layout_track("gc", side = "positive", thickness = 6.0, gap = 2.8) +
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = gc_pct),
    data = gc_win, track = "gc",
    colour = "#0F766E", linewidth = 0.35, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "GC (%)", limits = c(10, 65)),
    tracks = "gc"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, size = 3.0, fontface = "bold"
  ) +
  layout_sequences(order = genome_order, gap = 24) +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  labs(
    title = "Six endogenous virophage genomes (EMALE01)",
    subtitle = "All-vs-all alignments, functional CDS arrows, terminal repeats (black), Ngaro insertions (gold), and 50-bp GC% tracks"
  ) +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 28), legend.box = "vertical")
