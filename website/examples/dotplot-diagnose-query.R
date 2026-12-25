library(ggchord)

seqs <- data.frame(seq_id = c("Q", "S"), length = c(1000, 800))
links <- data.frame(
  seq_id = "Q", start = c(100, 500), end = c(320, 740),
  seq_id2 = "S", start2 = c(120, 380), end2 = c(340, 620),
  strand = "+", strand2 = c("+", "-")
)

p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links
  ) +
  layout_dotplot(x_order = "Q", y_order = "S") +
  coord_dotplot(ratio = 1)

diag <- diagnose_ggchord(p, width = 6, height = 5, units = "in", action = "report")
cat("issues:", nrow(diag$issues), "\n")

pts_x <- data.frame(source_seq_id = "Q", source_position = c(1, 500))
pts_y <- data.frame(source_seq_id = "S", source_position = c(1, 400))
res_x <- map_ggchord_position(p, pts_x, from = "source", to = "display", axis = "x", width = 6, height = 5, units = "in")
res_y <- map_ggchord_position(p, pts_y, from = "source", to = "display", axis = "y", width = 6, height = 5, units = "in")
cols <- c("source_seq_id", "source_position", "axis", "status", "x", "y")
print(rbind(res_x[, cols], res_y[, cols]))
