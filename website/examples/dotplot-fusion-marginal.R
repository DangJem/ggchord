library(ggplot2)
library(ggchord)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
bg <- system.file("extdata", "pUC19-gc-100.bedGraph", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE)
gc_df <- read_bedgraph(bg)
gc_df$seq_id <- seq_df$seq_id[1]
gc_df$pos <- floor((gc_df$start + gc_df$end) / 2)
kmers <- find_kmer_matches(seq_df, seq_df, k = 11, strand = "both")

p_gc <- ggchord(seq_df) +
  geom_seq() +
  layout_track("gc", side = "positive", thickness = 16, gap = 2.5) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = value), data = gc_df,
    track = "gc", fill = "#2B5C7A", alpha = 0.45
  ) +
  scale_for(scale_y_continuous("GC (%)"), tracks = "gc") +
  scale_seq_continuous(
    name = NULL,
    breaks = c(1, 1000, 2000, seq_df$length[1]),
    guide = guide_seq_axis(side = "negative")
  ) +
  coord_collinear()

p_dot <- ggchord(seq_df) +
  geom_link_point(data = kmers, alpha = 0.55, size = 0.6, colour = "#2B5C7A") +
  coord_matrix(ratio = 1)

ggchord_fusion(list(gc = p_gc, dotplot = p_dot)) +
  layout_fusion_grid(ncol = 1, heights = c(1, 3.2), align_cols = list(dotplot = "gc"))
