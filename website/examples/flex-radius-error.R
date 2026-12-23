library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = "A", length = 100)

invalid_radius <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  coord_chord(radius = c("+" = 0.72))

tryCatch(
  ggplot_build(invalid_radius),
  error = function(error) conditionMessage(error)
)
