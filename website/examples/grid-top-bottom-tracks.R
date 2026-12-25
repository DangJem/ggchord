library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "GGAATTCCATGCTAG", S2 = "GGAA-TCCATGCTAG", S3 = "GGAATTCCATGCGAG"),
  alphabet = "DNA", alignment_id = "tb"
)
col_stats <- transform(
  alignment_statistics(aln, margin = "column"),
  occ_pct = 100 * occupancy
)
motif <- data.frame(
  pos = 1:15,
  y = 1,
  region = c(rep("EcoRI site", 6), rep("Spacer", 5), rep("Core", 4))
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  layout_track("top_occ", side = "top", thickness = 11, gap = 2) +
  geom_track_col(aes(pos = column, y = occ_pct), data = col_stats,
                 track = "top_occ", fill = "#2B5C7A", inherit.aes = FALSE) +
  scale_for(scale_y_continuous("Occ (%)", limits = c(0, 100)), tracks = "top_occ") +
  layout_track("bot_reg", side = "bottom", thickness = 6, gap = 2) +
  geom_track_tile(aes(pos = pos, y = y, fill = region),
                  data = motif, track = "bot_reg", inherit.aes = FALSE) +
  scale_for(scale_y_continuous(NULL, breaks = NULL), tracks = "bot_reg") +
  scale_for(scale_fill_manual("Region", values = c("EcoRI site" = "#B54F39", "Spacer" = "#C9C9C2", "Core" = "#187B77")),
            tracks = "bot_reg") +
  coord_grid(ratio = 1.0)
