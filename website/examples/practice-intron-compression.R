# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load Ensembl human PKNOX1 multi-isoform annotation (chr21, 59.4 kb)
pk_path <- system.file(
  "extdata", "practice", "ggtranscript_pknox1_annotation.tsv",
  package = "ggchord"
)
pk_raw <- read.delim(pk_path, stringsAsFactors = FALSE)

isoforms <- c(
  "PKNOX1-201", "PKNOX1-203", "PKNOX1-209",
  "PKNOX1-206", "PKNOX1-207", "PKNOX1-210"
)
iso_labels <- c(
  "PKNOX1-201" = "PKNOX1-201 (protein coding)",
  "PKNOX1-203" = "PKNOX1-203 (protein coding)",
  "PKNOX1-209" = "PKNOX1-209 (NMD)",
  "PKNOX1-206" = "PKNOX1-206 (retained intron)",
  "PKNOX1-207" = "PKNOX1-207 (processed)",
  "PKNOX1-210" = "PKNOX1-210 (retained intron)"
)

pk_sub <- pk_raw |>
  filter(transcript_name %in% isoforms)

locus_start <- min(pk_sub$start)
locus_end   <- max(pk_sub$end)
locus_len   <- locus_end - locus_start + 1L

seqs <- data.frame(
  seq_id = isoforms,
  length = rep(locus_len, length(isoforms)),
  domain_type = "cell",
  topology = "linear",
  display_label = unname(iso_labels[isoforms]),
  stringsAsFactors = FALSE
) |>
  as_ggchord_seq()

exons <- pk_sub |>
  filter(type == "exon") |>
  transmute(
    seq_id = transcript_name,
    start = start - locus_start + 1L,
    end = end - locus_start + 1L,
    strand = strand,
    element = ifelse(
      transcript_biotype == "protein_coding",
      "UTR / exon",
      ifelse(transcript_biotype == "nonsense_mediated_decay", "NMD exon", "Non-coding / retained intron")
    )
  )

cds <- pk_sub |>
  filter(type == "CDS") |>
  transmute(
    seq_id = transcript_name,
    start = start - locus_start + 1L,
    end = end - locus_start + 1L,
    strand = strand,
    element = "CDS"
  )

# Derive shared purely intronic gaps (> 400 bp) across all displayed isoforms
ex_ord <- exons |> arrange(start, end)
merged_s <- ex_ord$start[1L]
merged_e <- ex_ord$end[1L]
for (i in seq_len(nrow(ex_ord))[-1L]) {
  if (ex_ord$start[i] <= tail(merged_e, 1L) + 1L) {
    merged_e[length(merged_e)] <- max(tail(merged_e, 1L), ex_ord$end[i])
  } else {
    merged_s <- c(merged_s, ex_ord$start[i])
    merged_e <- c(merged_e, ex_ord$end[i])
  }
}

# Compress shared intronic gaps to 5% of linear width while keeping exons at 100%
shared_introns <- data.frame(
  start = merged_e[-length(merged_e)] + 1L,
  end   = merged_s[-1L] - 1L
) |>
  mutate(width_bp = end - start + 1L) |>
  filter(width_bp > 400L) |>
  mutate(scale = 0.05)
# @step inputs data shared_introns

# @section plot
elem_palette <- c(
  "CDS" = "#1D4ED8",
  "UTR / exon" = "#93C5FD",
  "NMD exon" = "#7C3AED",
  "Non-coding / retained intron" = "#D97706"
)

# Shared compressed-intron bands on the bottom row for visual reference
intron_regions <- shared_introns |>
  transmute(seq_id = "PKNOX1-201", start = start, end = end)

build_pknox1 <- function(compressed = FALSE) {
  lay <- if (compressed) {
    layout_sequences(
      order = isoforms,
      gap = 12.5,
      interval_scale = shared_introns |> select(start, end, scale)
    )
  } else {
    layout_sequences(order = isoforms, gap = 12.5)
  }

  g <- ggchord(seqs) +
    geom_seq(shape = "line", colour = "#64748B", linewidth = 0.5)
  if (compressed) {
    g <- g +
      geom_seq_region(
        aes(seq_id = seq_id, start = start, end = end),
        data = bind_rows(lapply(isoforms, function(id) mutate(shared_introns, seq_id = id))),
        fill = "#FEF3C7",
        colour = NA,
        alpha = 0.65,
        thickness = 4.6
      )
  }
  g +
    geom_feature(
      aes(seq_id = seq_id, start = start, end = end, fill = element),
      data = exons,
      shape = "block",
      thickness = 2.4,
      colour = "#1E293B",
      linewidth = 0.22
    ) +
    geom_feature(
      aes(seq_id = seq_id, start = start, end = end, fill = element),
      data = cds,
      shape = "block",
      thickness = 4.6,
      colour = "#0F172A",
      linewidth = 0.26
    ) +
    scale_fill_manual(name = "Transcript element", values = elem_palette) +
    geom_seq_label(
      aes(label = display_label),
      anchor = "start",
      label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4.0),
      hjust = 1,
      size = 2.8,
      fontface = "bold"
    ) +
    scale_seq_continuous(
      breaks = c(1, 20000, 40000, locus_len),
      labels = function(x) sprintf("%.2f Mb", (locus_start + x - 1) / 1e6),
      guide = guide_seq_axis(sequences = "PKNOX1-210")
    ) +
    lay +
    coord_collinear(axis = "x", align = "start", fit = "labels", expand = TRUE) +
    theme_ggchord_minimal() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 8.4, colour = "grey35"),
      plot.margin = margin(6, 12, 6, 12)
    )
}

p_linear <- build_pknox1(FALSE) +
  labs(
    title = "A. True genomic scale (59.4 kb on chr21)",
    subtitle = "Shared introns occupy > 85% of the span, squeezing short coding exons into hairlines"
  )

p_compressed <- build_pknox1(TRUE) +
  labs(
    title = "B. Piecewise intron-compressed scale (interval_scale = 0.05 on shared introns > 400 bp)",
    subtitle = "Amber bands mark compressed intronic intervals; exons retain full 1.0x width and exact genomic axis coordinates"
  )

p <- ggchord_fusion(
  list(linear = p_linear, compressed = p_compressed),
  layout = layout_fusion_grid(matrix(c("linear", "compressed"), ncol = 1), heights = c(1, 1), gap = 6),
  guides = "collect"
)
p
