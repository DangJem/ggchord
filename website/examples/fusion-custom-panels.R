library(ggchord)
library(ggplot2)

# Position two panels with custom rectangles and bridge a shared locus between them
seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
links <- data.frame(seq_id = "A", start = 20, end = 50, seq_id2 = "B", start2 = 25, end2 = 55)

p_overview <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2), data = links, alpha = 0.5) +
  geom_seq_arrow(aes(colour = seq_id)) +
  coord_chord(fit = "labels") +
  labs(title = "Overview")

p_zoom <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = data.frame(instance_id = c("A", "B"), seq_id = c("A", "B"), start = c(15, 20), end = c(60, 65))) +
  geom_link_ribbon(aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2), data = links, alpha = 0.5) +
  geom_seq_arrow(aes(colour = seq_id)) +
  coord_collinear(fit = "labels") +
  labs(title = "Zoom (15–60 bp)")

areas <- data.frame(panel = c("overview", "zoom"), xmin = c(0.0, 0.48), xmax = c(0.42, 1.0), ymin = c(0.05, 0.18), ymax = c(0.95, 0.82))
bridge <- data.frame(panel = "overview", seq_id = "A", start = 15, end = 60, panel2 = "zoom", seq_id2 = "A", start2 = 15, end2 = 60)

ggchord_fusion(panels = list(overview = p_overview, zoom = p_zoom), layout = layout_fusion(areas), guides = "collect") +
  geom_link_ribbon(
    aes(panel_path = panel, seq_id = seq_id, start = start, end = end,
        panel_path2 = panel2, seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = bridge, fill = "#C84B3B", alpha = 0.25
  )
