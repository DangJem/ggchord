library(ggchord)
library(ggplot2)

# Compare all five built-in ggchord themes on the exact same two-sequence chord plot
seq_df <- data.frame(seq_id = c("SeqA", "SeqB"), length = c(100, 90))
links_df <- data.frame(
  seq_id = "SeqA", start = c(15, 58), end = c(42, 82),
  seq_id2 = "SeqB", start2 = c(12, 48), end2 = c(38, 76),
  strand = "+", strand2 = c("+", "-"), identity_pct = c(94, 79)
)

make_card <- function(th, label) {
  ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
    geom_link_ribbon(
      aes(
        seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct
      ),
      data = links_df, alpha = 0.55, colour = NA
    ) +
    scale_fill_identity_pct(guide = "none") +
    geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
    scale_colour_ggchord(guide = "none") +
    geom_seq_label(aes(label = seq_id), size = 2.6, label_layout = label_layout_fixed(offset = 3.5)) +
    scale_seq_continuous(guide = "none") +
    layout_sequences(gap = 18) +
    coord_chord(fit = "labels", clip = "off") +
    labs(title = label) +
    th +
    theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5))
}

ggchord_fusion(
  panels = list(
    base = make_card(theme_ggchord(base_size = 9), "theme_ggchord()"),
    minimal = make_card(theme_ggchord_minimal(base_size = 9), "theme_ggchord_minimal()"),
    pub = make_card(theme_ggchord_publication(base_size = 9), "theme_ggchord_publication()"),
    plasmid = make_card(theme_ggchord_plasmid(base_size = 9), "theme_ggchord_plasmid()"),
    dark = make_card(theme_ggchord_dark(base_size = 9), "theme_ggchord_dark()")
  ),
  layout = layout_fusion_grid(ncol = 3, nrow = 2)
)
