library(ggchord)
library(ggplot2)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
bg <- system.file("extdata", "pUC19-gc-100.bedGraph", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE)
gc_df <- read_bedgraph(bg)
gc_df$seq_id <- seq_df$seq_id[1]
gc_df$pos <- floor((gc_df$start + gc_df$end) / 2)
kmers <- find_kmer_matches(seq_df, seq_df, k = 11, strand = "both")

p_top <- ggchord(seq_df) +
  geom_seq() +
  layout_track("gc_x", side = "positive", thickness = 12, gap = 2) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = value), data = gc_df,
    track = "gc_x", fill = "#2B5C7A", alpha = 0.45
  ) +
  scale_for(scale_y_continuous("GC%", breaks = c(30, 50, 70)), tracks = "gc_x") +
  scale_seq_continuous(name = NULL, breaks = c(1, 1000, 2000, seq_df$length[1]), guide = guide_seq_axis(side = "negative")) +
  coord_collinear()

p_right <- ggchord(seq_df) +
  geom_seq() +
  layout_track("gc_y", side = "negative", thickness = 12, gap = 2) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = value), data = gc_df,
    track = "gc_y", fill = "#B54F39", alpha = 0.45
  ) +
  scale_for(scale_y_continuous("GC%", breaks = c(30, 50, 70)), tracks = "gc_y") +
  scale_seq_continuous(name = NULL, breaks = c(1, 1000, 2000, seq_df$length[1]), guide = guide_seq_axis(side = "positive")) +
  coord_collinear(axis = "y")

p_dot <- ggchord(seq_df) +
  geom_link_point(data = kmers, alpha = 0.55, size = 0.55, colour = "#2B5C7A") +
  coord_matrix(ratio = 1)

ggchord_fusion(list(top = p_top, dot = p_dot, right = p_right)) +
  layout_fusion_grid(
    design = matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE),
    widths = c(3.2, 1.1), heights = c(1.0, 3.2), gap = 3,
    align_cols = list(dot = "top"),
    align_rows = list(dot = "right")
  )
