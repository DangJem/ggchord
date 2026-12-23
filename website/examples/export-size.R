library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))

plot <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_seq_label(aes(label = seq_id)) +
  coord_chord()

output_file <- file.path(tempdir(), "sequence-backbones.pdf")
ggsave(output_file, plot = plot, width = 160, height = 110, units = "mm")
plot
