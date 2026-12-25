library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- flagship_dotplot_example$seq_data
links <- flagship_dotplot_example$links |>
  mutate(span_kb = pmax(end - start, end2 - start2) / 1000)

base_p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2,
        colour = identity_pct, linewidth = span_kb),
    data = links
  ) +
  scale_linewidth_continuous(name = "Span (kb)", range = c(0.4, 1.8)) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot()

p_cont <- base_p + scale_colour_identity_pct(binned = FALSE) + labs(title = "binned = FALSE")
p_bin <- base_p + scale_colour_identity_pct(binned = TRUE) + labs(title = "binned = TRUE")

ggchord_fusion(list(cont = p_cont, bin = p_bin)) +
  layout_fusion_grid(ncol = 2, gap = 5)
