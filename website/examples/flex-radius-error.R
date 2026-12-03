library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "A", length = 100)

invalid_radius <- ggchord(reference) +
  layout_sequences(radius = c("+" = 0.72)) +
  geom_seq() +
  coord_chord()

tryCatch(
  ggplot_build(invalid_radius),
  error = function(error) conditionMessage(error)
)
