library(ggchord)
library(ggplot2)
library(dplyr)

reference <- seq_data_example |>
  filter(accver == "MT108731.1")
intervals <- ribbon_data_example |>
  filter(qaccver == reference$accver) |>
  transmute(accver = qaccver, subject = saccver,
            start = pmin(qstart, qend), end = pmax(qstart, qend))

ggchord(reference) +
  geom_seq() +
  layout_track("coverage", thickness = 12) +
  geom_track_col(
    data = intervals, stat = "coverage", binwidth = 10000,
    track = "coverage"
  ) +
  scale_y_continuous(limits = c(0, 1), name = "Coverage") +
  facet_wrap(vars(subject), ncol = 1) +
  coord_collinear()
