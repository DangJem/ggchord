library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = 18, end = 48,
  seq_id2 = "B", start2 = 22, end2 = 52,
  identity_pct = 91
)

make_plot <- function(sl) {
  ggchord(ref, aes(seq_id = seq_id, length = length)) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          fill = identity_pct, colour = seq_id),
      data = hits, alpha = 0.55, linewidth = 0.8, show.legend = sl
    ) +
    geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
    geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
    scale_fill_identity_pct(name = "Identity (%)") +
    scale_colour_sequence(name = "Sequence") +
    layout_sequences(gap = 16) +
    coord_collinear(fit = "labels", clip = "off")
}

ggchord_fusion(list(
  default = make_plot(NA) + labs(title = "show.legend = NA"),
  clean = make_plot(c(fill = TRUE, colour = FALSE)) + labs(title = "c(fill = TRUE, colour = FALSE)")
)) +
  layout_fusion_grid(ncol = 2)
