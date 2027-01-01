library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("S1", "S2", "S3", "S4"), length = c(100, 90, 100, 90))
hits <- data.frame(
  seq_id = c("S1", "S2"), start = c(25, 25), end = c(55, 55),
  seq_id2 = c("S3", "S4"), start2 = c(25, 25), end2 = c(55, 55)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_spokes(start_angle = 20, inner_radius = 0.24, fit = "labels", clip = "off")

ggchord_fusion(list(
  curve = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, route = "curve", alpha = 0.45
  ) + labs(title = 'route = "curve"'),
  straight = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, route = "straight", alpha = 0.45
  ) + labs(title = 'route = "straight"'),
  smooth = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, route = "curve", avoid = "smooth", alpha = 0.45
  ) + labs(title = 'avoid = "smooth"')
)) +
  layout_fusion_grid(ncol = 3)
