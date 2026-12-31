library(ggchord)
library(ggplot2)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE) |>
  as_ggchord_seq(topology = "circular")
dna <- attr(seq_df, "sequence")
if (is.null(dna)) dna <- seq_df$sequence[1]
L <- seq_df$length[1]
bins <- seq(1, L - 199, by = 100)
gc_vals <- vapply(bins, function(s) {
  sub <- toupper(substr(dna, s, min(s + 199, L)))
  chars <- strsplit(sub, "", fixed = TRUE)[[1]]
  100 * mean(chars %in% c("G", "C"))
}, numeric(1))
gc_df <- data.frame(seq_id = seq_df$seq_id[1], pos = bins + 100, gc = gc_vals)

ggchord(seq_df) +
  layout_track(id = "gc", side = "inside", thickness = 11, gap = 3, axis_position = "start") +
  geom_seq(shape = "double", thickness = 1.5, colour = "grey30") +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc),
    data = gc_df, track = "gc", stat = "identity", position = "identity", baseline = 50,
    fill = "#4E8BA6", alpha = 0.45, colour = "#2A6B8F", linewidth = 0.6
  ) +
  scale_for(scale_y_continuous("GC%", limits = c(30, 75), breaks = c(40, 50, 65)), tracks = "gc") +
  geom_seq_label_circle_center(aes(label = paste0(seq_id, "\n", length, " bp"))) +
  coord_circular(radius = 0.85, fit = "labels") +
  theme_ggchord_plasmid()
