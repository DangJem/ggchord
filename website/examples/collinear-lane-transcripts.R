library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "GeneX", length = 120)
exons <- data.frame(
  seq_id = "GeneX",
  start = c(10, 40, 80, 10, 52, 80),
  end = c(28, 62, 102, 28, 68, 102),
  strand = "+",
  tx = c("tx_1", "tx_1", "tx_1", "tx_2", "tx_2", "tx_2")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = tx),
    data = exons,
    position = position_lanes_transcript(unit = "tx", side = "positive", clearance = 2, lane_gap = 1.8)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "negative", offset = 6)) +
  scale_fill_manual(name = "Transcript", values = c(tx_1 = "#2A837C", tx_2 = "#C97C4B")) +
  coord_collinear(fit = "labels", clip = "off")
