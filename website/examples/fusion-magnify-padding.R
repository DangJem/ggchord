library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = "A", length = 1000)
genes <- data.frame(
  seq_id = "A",
  start = c(140, 260, 380, 510, 760),
  end = c(220, 340, 470, 610, 880),
  strand = c("+", "+", "-", "+", "-")
)

overview <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = genes, fill = "#2B5C7A"
  ) +
  coord_collinear() +
  labs(title = "Full sequence (highlight = 340-490 bp)")

region <- data.frame(seq_id = "A", start = 340, end = 490)

fusion_magnify_auto(
  overview,
  region,
  expand = 120,
  level = "feature",
  connector = "border",
  linetype = "dashed",
  colour = "#B54F39",
  fill = "#B54F39",
  alpha = 0.14,
  layout = layout_fusion_grid(ncol = 1, heights = c(1, 1.05), gap = 6),
  detail = function(p) p + labs(title = "Derived window with expand = 120 bp (220-610 bp)")
)
