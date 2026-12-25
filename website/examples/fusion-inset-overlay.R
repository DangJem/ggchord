library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = "A", length = 1000)
genes <- data.frame(
  seq_id = "A",
  start = c(120, 290, 390, 510, 740),
  end = c(210, 360, 470, 590, 860),
  strand = c("+", "+", "-", "+", "+")
)

p_main <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes, fill = "#2B5C7A") +
  coord_circular() +
  labs(title = "Whole circle with overlapping detail inset") +
  theme(plot.background = element_rect(fill = "#FFFCF5", colour = NA))

p_inset <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(
    windows = data.frame(instance_id = "A_inset", seq_id = "A", start = 260, end = 620)
  ) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes, fill = "#B54F39") +
  coord_collinear() +
  labs(title = "Inset: 260-620 bp") +
  theme(
    plot.background = element_rect(fill = "#FFFFFF", colour = "#B54F39", linewidth = 0.6),
    panel.background = element_rect(fill = "#FFFFFF", colour = NA),
    plot.title = element_text(size = 9, face = "bold"),
    plot.margin = margin(4, 6, 4, 6)
  )

areas <- data.frame(
  panel = c("main", "inset"),
  xmin = c(0.0, 0.50),
  xmax = c(0.72, 0.98),
  ymin = c(0.04, 0.06),
  ymax = c(0.96, 0.42),
  z = c(1, 2)
)

ggchord_fusion(
  list(main = p_main, inset = p_inset),
  layout = layout_fusion(areas, units = "relative", allow_overlap = TRUE)
) +
  fusion_magnify_manual(
    from = "main", to = "inset",
    region = data.frame(seq_id = "A", start = 260, end = 620),
    connector = "border", linetype = "dotted", colour = "#B54F39"
  )
