library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Focal", "Partner_1", "Partner_2"), length = c(100, 80, 90))
hits <- data.frame(
  seq_id = "Focal", start = c(18, 52), end = c(40, 76),
  seq_id2 = c("Partner_1", "Partner_2"), start2 = c(20, 28), end2 = c(42, 52)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(
    breaks = c(1, 25, 50, 75, 100),
    guide = guide_seq_axis(
      sequences = "Focal", side = "positive",
      theme = theme(
        axis.line = element_line(colour = "#B54F39", linewidth = 0.7),
        axis.ticks = element_line(colour = "#B54F39", linewidth = 0.6),
        axis.text = element_text(colour = "#B54F39", face = "bold")
      )
    )
  ) +
  coord_spokes(start_angle = 15, inner_radius = 0.25, fit = "labels", clip = "off")
