library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pTheme", length = 1000) |> as_ggchord_seq(topology = "circular")
genes <- data.frame(seq_id = "pTheme", start = c(80, 420, 740), end = c(320, 660, 920), strand = c("+", "-", "+"))

base <- ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey45") +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
            data = genes, position = position_offset(-3.0)) +
  scale_fill_strand(guide = "none") +
  geom_seq_label_circle_center(aes(label = seq_id)) +
  coord_circular(radius = 0.80, fit = "labels")

ggchord_fusion(list(
  plasmid = base + theme_ggchord_plasmid() + labs(title = "plasmid"),
  minimal = base + theme_ggchord_minimal() + labs(title = "minimal"),
  dark = base + theme_ggchord_dark() + labs(title = "dark")
)) +
  layout_fusion_grid(ncol = 3)
