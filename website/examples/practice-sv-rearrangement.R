# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load real MIT gggenomes virophage (emale) genomes, genes, Ngaro transposons, and alignments
seq_path <- system.file("extdata", "practice", "gggenomes_emale_seqs.tsv.gz", package = "ggchord")
gene_path <- system.file("extdata", "practice", "gggenomes_emale_genes.tsv.gz", package = "ggchord")
ava_path <- system.file("extdata", "practice", "gggenomes_emale_ava.tsv.gz", package = "ggchord")
ngaro_path <- system.file("extdata", "practice", "gggenomes_emale_ngaros.tsv.gz", package = "ggchord")

trio_ids <- c("BVI_069", "BVI_008A", "E4-10_112")
seqs <- read.delim(seq_path, stringsAsFactors = FALSE) |>
  filter(seq_id %in% trio_ids) |>
  as_ggchord_seq()

genes <- read.delim(gene_path, stringsAsFactors = FALSE) |>
  filter(seq_id %in% trio_ids) |>
  mutate(
    role = ifelse(is.na(name) | !nzchar(name), "Uncharacterized CDS", "Core viral gene")
  )

ngaros <- read.delim(ngaro_path, stringsAsFactors = FALSE) |>
  filter(seq_id %in% trio_ids)

# Classify pairwise structural rearrangements (aligning E4-10_112 in reverse display orientation)
ava_raw <- read.delim(ava_path, stringsAsFactors = FALSE) |>
  filter(
    map_length >= 400,
    (seq_id == "BVI_008A" & seq_id2 == "BVI_069") |
      (seq_id == "BVI_008A" & seq_id2 == "E4-10_112")
  ) |>
  mutate(
    strand1 = "+",
    strand2 = strand,
    sv_class = case_when(
      map_length < 600 ~ "Terminal repeat (TIR)",
      seq_id2 == "E4-10_112" & strand == "+" ~ "Inverted translocation (Ngaro)",
      seq_id2 == "E4-10_112" & start >= 22600 ~ "Translocated block",
      TRUE ~ "Syntenic block"
    ),
    sv_class = factor(
      sv_class,
      levels = c("Syntenic block", "Inverted translocation (Ngaro)", "Translocated block", "Terminal repeat (TIR)")
    )
  )

# Identify exact rearrangement breakpoint sites on BVI_008A
breakpoints <- data.frame(
  seq_id = "BVI_008A",
  pos = c(7924L, 11042L, 17065L, 18815L),
  label = c("BP1 (BVI_069 Ngaro)", "BP2 (Ngaro left)", "BP3 (Ngaro right)", "BP4"),
  stringsAsFactors = FALSE
)
# @step inputs data ava_raw[, c("seq_id", "start", "end", "seq_id2", "start2", "end2", "strand", "sv_class")]

# @section plot
sv_palette <- c(
  "Syntenic block"                 = "#CBD5E1",
  "Inverted translocation (Ngaro)" = "#DC2626",
  "Translocated block"             = "#2563EB",
  "Terminal repeat (TIR)"          = "#D97706"
)

gene_palette <- c(
  "Core viral gene"     = "#0F766E",
  "Uncharacterized CDS" = "#64748B"
)

# Panel A: Genome-wide structural variation overview across the 3 viral assemblies
p_overview <- ggchord(seqs) +
  geom_seq(shape = "band", thickness = 2.6, fill = "#F8FAFC", colour = "#475569", linewidth = 0.4) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end),
    data = ngaros,
    fill = "#FDE68A",
    colour = "#B45309",
    linewidth = 0.45
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand1,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = sv_class
    ),
    data = ava_raw,
    curvature = 0.45,
    colour = NA,
    alpha = 0.62,
    id = "sv_ribbons"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Structural event",
      values = sv_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "sv_ribbons"
  ) +
  geom_site(
    aes(seq_id = seq_id, pos = pos),
    data = breakpoints,
    shape = "tick",
    colour = "#991B1B",
    linewidth = 0.7,
    size = 3.6
  ) +
  geom_seq_label(
    aes(label = seq_id),
    data = seqs |> filter(seq_id != "E4-10_112"),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.5),
    hjust = 1,
    size = 3.0,
    fontface = "bold"
  ) +
  geom_seq_label(
    aes(label = "E4-10_112 (rev)"),
    data = seqs |> filter(seq_id == "E4-10_112"),
    anchor = "end",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = 4.5),
    hjust = 1,
    size = 3.0,
    fontface = "bold"
  ) +
  layout_sequences(
    order = trio_ids,
    orientation = c("E4-10_112" = -1),
    gap = 18
  ) +
  scale_seq_continuous(
    breaks = seq(0, 25000, by = 5000),
    labels = function(x) paste0(x / 1000, " kb")
  ) +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8.0),
    legend.title = element_text(size = 8.4, face = "bold"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.4, colour = "grey35", hjust = 0),
    plot.margin = margin(6, 10, 6, 14)
  ) +
  labs(
    title = "A. Genome-wide structural rearrangements (26.8 kb viral assemblies)",
    subtitle = "Amber bands mark 6 kb Ngaro retrotransposon insertions; red ribbon highlights inverted translocation"
  )

# Panel B: Local breakpoint zoom across BVI_008A (7.5-22.5 kb) and E4-10_112
detail_seqs <- seqs |> filter(seq_id %in% c("BVI_008A", "E4-10_112"))
detail_genes <- genes |>
  filter(seq_id %in% c("BVI_008A", "E4-10_112")) |>
  mutate(
    role = factor(role, levels = c("Core viral gene", "Uncharacterized CDS")),
    gene_lbl = ifelse(!is.na(name) & nzchar(name), name, NA_character_)
  )
detail_ava <- ava_raw |>
  filter(seq_id == "BVI_008A", seq_id2 == "E4-10_112", map_length >= 1000)

p_detail <- ggchord(detail_seqs) +
  geom_seq(shape = "line", colour = "#64748B", linewidth = 0.55) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, strand = strand1,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2,
      fill = sv_class
    ),
    data = detail_ava,
    curvature = 0.45,
    colour = NA,
    alpha = 0.55,
    id = "detail_ribbons"
  ) +
  scale_for(
    scale_fill_manual(values = sv_palette, guide = "none"),
    layers = "detail_ribbons"
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = role),
    data = detail_genes,
    position = position_offset(0),
    shape = "arrow_flush",
    thickness = 4.2,
    colour = "#0F172A",
    linewidth = 0.28,
    id = "detail_genes"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Gene annotation",
      values = gene_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "detail_genes"
  ) +
  geom_gene_label(
    aes(label = gene_lbl),
    layer = "detail_genes",
    label_layout = label_layout_repel(side = "positive", offset = 3.2),
    size = 2.75,
    fontface = "bold.italic",
    na.rm = TRUE
  ) +
  geom_seq_label(
    aes(label = "BVI_008A"),
    data = detail_seqs |> filter(seq_id == "BVI_008A"),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.5),
    hjust = 1,
    size = 2.9,
    fontface = "bold"
  ) +
  geom_seq_label(
    aes(label = "E4-10_112 (rev)"),
    data = detail_seqs |> filter(seq_id == "E4-10_112"),
    anchor = "end",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = 4.5),
    hjust = 1,
    size = 2.9,
    fontface = "bold"
  ) +
  layout_sequences(
    order = c("BVI_008A", "E4-10_112"),
    orientation = c("E4-10_112" = -1),
    windows = data.frame(
      seq_id = c("BVI_008A", "E4-10_112"),
      instance_id = c("BVI_008A", "E4-10_112"),
      start = c(7500L, 2500L),
      end = c(22500L, 19500L)
    ),
    gap = 20
  ) +
  scale_seq_continuous(
    breaks = seq(5000, 20000, by = 5000),
    labels = function(x) paste0(x / 1000, " kb")
  ) +
  coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8.0),
    legend.title = element_text(size = 8.4, face = "bold"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.4, colour = "grey35", hjust = 0),
    plot.margin = margin(6, 10, 6, 14)
  ) +
  labs(
    title = "B. Breakpoint zoom (BVI_008A 7.5-22.5 kb vs E4-10_112)",
    subtitle = "Core viral genes flanking the 6 kb Ngaro inverted translocation"
  )

# Fuse overview and local breakpoint detail with explicit magnification connector
p <- ggchord_fusion(
  list(overview = p_overview, detail = p_detail),
  layout = layout_fusion_grid(
    matrix(c("overview", "detail"), ncol = 1),
    heights = c(1.18, 1.0),
    gap = 6
  ),
  guides = "collect"
) +
  fusion_magnify_manual(
    from = "overview",
    to = "detail",
    region = data.frame(seq_id = "BVI_008A", start = 7500L, end = 22500L),
    fill = "#FDE68A",
    colour = "#B45309",
    alpha = 0.14
  )
p
