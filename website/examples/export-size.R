library(ggchord)
library(ggplot2)

plot <- ggchord(seq_data_example) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  coord_chord()

output_file <- file.path(tempdir(), "sequence-backbones.pdf")
ggsave(output_file, plot = plot, width = 160, height = 110, units = "mm")
plot
