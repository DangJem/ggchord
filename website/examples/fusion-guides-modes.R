library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))

f1 <- data.frame(
  seq_id = "A", start = c(150, 520), end = c(320, 740),
  strand = "+", kind = c("CDS", "tRNA")
)
f2 <- data.frame(
  seq_id = "B", start = c(120, 440), end = c(310, 660),
  strand = "+", kind = c("Promoter", "Terminator")
)

p_left <- ggchord(seqs[1, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = kind), data = f1) +
  scale_fill_manual(name = "Kind", values = c(CDS = "#2B5C7A", tRNA = "#D59B17")) +
  coord_collinear() +
  labs(title = "Panel 1: CDS / tRNA")

p_right <- ggchord(seqs[2, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = kind), data = f2) +
  scale_fill_manual(name = "Kind", values = c(Promoter = "#269B82", Terminator = "#CE1536")) +
  coord_collinear() +
  labs(title = "Panel 2: Promoter / Terminator")

# Same legend title ("Kind") with incompatible scales stays local to each panel
ggchord_fusion(list(left = p_left, right = p_right), guides = "collect") +
  layout_fusion_grid(ncol = 2, gap = 6) +
  labs(title = "Incompatible scales sharing a title remain local") +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 10)),
    plot.margin = margin(8, 8, 6, 8)
  )
