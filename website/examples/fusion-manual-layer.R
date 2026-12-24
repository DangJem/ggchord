library(ggplot2)
library(ggchord)

seqs <- data.frame(seq_id = "A", length = 1000)
genes <- data.frame(
  seq_id = "A",
  start = c(220, 310, 740), end = c(290, 410, 860),
  strand = c("+", "-", "+")
)

p_ov <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand),
            data = genes, fill = "#2B5C7A") +
  coord_collinear()
p_dt <- p_ov + layout_sequences(
  windows = data.frame(instance_id = "A_zoom", seq_id = "A", start = 180, end = 450)
)
reg <- data.frame(seq_id = "A", start = 200, end = 430)

ggchord_fusion(list(overview = p_ov, detail = p_dt)) +
  layout_fusion_grid(ncol = 1) +
  fusion_magnify_manual(
    from = "overview", to = "detail",
    region = reg
  )
