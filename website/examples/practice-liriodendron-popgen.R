# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

karyo_path <- system.file(
  "extdata", "practice", "liriodendron_karyotype.tsv.gz",
  package = "ggchord"
)
fst_path <- system.file(
  "extdata", "practice", "liriodendron_fst_ce_cw.tsv.gz",
  package = "ggchord"
)
pi_path <- system.file(
  "extdata", "practice", "liriodendron_pi_ce_cw.tsv.gz",
  package = "ggchord"
)

seqs <- read.delim(karyo_path, stringsAsFactors = FALSE) |>
  transmute(
    seq_id = paste0("Chr", Chr),
    length = End,
    domain_type = "cell"
  )

# Compute integer 1-based window midpoints for sliding-window population statistics
fst <- read.delim(fst_path, stringsAsFactors = FALSE) |>
  transmute(
    seq_id = paste0("Chr", Chr),
    start = Start,
    end = End,
    pos = as.integer((Start + End) %/% 2L),
    fst = Value
  )

pi_raw <- read.delim(pi_path, stringsAsFactors = FALSE) |>
  mutate(
    seq_id = paste0("Chr", Chr),
    pos = as.integer((Start + End) %/% 2L)
  )

pi_long <- bind_rows(
  pi_raw |> transmute(seq_id, pos, pi = Value_1, population = "Eastern China (CE)"),
  pi_raw |> transmute(seq_id, pos, pi = Value_2, population = "Western China (CW)")
)
# @step inputs data data.frame(chromosomes = nrow(seqs), fst_windows = nrow(fst), max_fst = round(max(fst$fst), 4), max_pi = round(max(pi_long$pi), 5))

# @section plot
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", fill = "#E2E8F0", colour = "#475569", linewidth = 0.35, thickness = 3.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = "negative", offset = 3.0), size = 2.8, fontface = "bold", colour = "#1E293B") +
  scale_seq_continuous(guide = "none") +
  layout_track("fst", side = "positive", thickness = 13, gap = 3.0) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = fst),
    data = fst, track = "fst",
    fill = "#0F766E", colour = "#115E59", alpha = 0.35, linewidth = 0.38,
    inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Fst", breaks = c(0, 0.08, 0.16), limits = c(0, 0.16)),
    tracks = "fst"
  ) +
  layout_track("pi", side = "positive", thickness = 15, gap = 4.2) +
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = pi, colour = population),
    data = pi_long, track = "pi",
    linewidth = 0.42, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Pi", breaks = c(0, 0.0025, 0.005), limits = c(0, 0.0052)),
    tracks = "pi"
  ) +
  scale_for(
    scale_colour_manual(
      name = "Population",
      values = c("Eastern China (CE)" = "#D95F02", "Western China (CW)" = "#2B6CB0")
    ),
    tracks = "pi"
  ) +
  layout_sequences(order = seqs$seq_id, gap = 2.4) +
  coord_chord() +
  labs(
    title = expression(italic("Liriodendron chinense") ~ "genome-wide divergence and diversity"),
    subtitle = "19 chromosomes · 2 Mb sliding windows (1 Mb step): inner ring Fst, outer ring population Pi"
  ) +
  theme_ggchord_publication()
