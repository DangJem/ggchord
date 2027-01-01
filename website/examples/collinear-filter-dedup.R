library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- genome_comparison_example$sequences |> select(seq_id, length)
raw_hits <- genome_comparison_example$links
clean_hits <- raw_hits |>
  filter_ggchord_links(min_length = 1200, min_identity_pct = 85) |>
  deduplicate_ggchord_links()

make_panel <- function(df, ttl) {
  ggchord(seqs, aes(seq_id = seq_id, length = length)) +
    layout_sequences(gap = 14) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          strand = strand, strand2 = strand2, fill = identity_pct),
      data = df, alpha = 0.42
    ) +
    geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
    geom_seq_label(aes(label = seq_id), anchor = "start",
                   label_layout = label_layout_fixed(side = "positive", offset = 5)) +
    scale_colour_sequence(guide = "none") +
    scale_fill_identity_pct(name = "Identity (%)") +
    scale_seq_continuous(guide = "none") +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = ttl)
}

ggchord_fusion(list(
  raw = make_panel(raw_hits, paste0("All hits (n = ", nrow(raw_hits), ")")),
  clean = make_panel(clean_hits, paste0("Filtered >=1.2 kb, >=85% (n = ", nrow(clean_hits), ")"))
)) +
  layout_fusion_grid(ncol = 2)
