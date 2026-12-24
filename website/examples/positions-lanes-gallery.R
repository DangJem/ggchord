library(ggchord)
library(ggplot2)

# Compare reading-frame, transcript, grouped, manual, follower, and spread positions
seqs <- data.frame(seq_id = c("Frames", "Transcripts", "Grouped", "Manual"), length = 1200)
frame_df <- data.frame(seq_id = "Frames", start = c(100, 260, 420, 620), end = c(340, 520, 680, 940), strand = c("+", "+", "+", "-"), frame = c(1L, 2L, 3L, -1L))
tx_df <- data.frame(seq_id = "Transcripts", transcript_id = c("isoA", "isoA", "isoB", "isoB"), start = c(120, 640, 220, 760), end = c(360, 960, 520, 1080), strand = "+")
grp_df <- data.frame(seq_id = "Grouped", start = c(120, 320, 220, 700), end = c(380, 600, 540, 1020), strand = "+", cls = c("Core", "Core", "Accessory", "Accessory"))
man_df <- data.frame(seq_id = "Manual", start = c(150, 450, 750), end = c(380, 700, 1020), strand = "+", lane = c(1, 2, 1), feature_id = c("m1", "m2", "m3"))
follow_df <- data.frame(seq_id = "Manual", start = c(210, 520, 830), end = c(310, 630, 940), strand = "+", feature_id = c("m1", "m2", "m3"))
sites_df <- data.frame(seq_id = "Manual", pos = c(240, 260, 280))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", thickness = 1.4) +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, position_frame = frame),
            data = frame_df, position = position_lanes_frame(clearance = 0.6)) +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, position_unit = transcript_id),
            data = tx_df, position = position_lanes_transcript(side = "positive", clearance = 0.8)) +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand, position_group = cls, fill = cls),
               data = grp_df, position = position_lanes_group(levels = c("Core", "Accessory"), side = "positive"), id = "grp") +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand, position_lane = lane, feature_id = feature_id),
               data = man_df, position = position_lanes_manual(side = "positive"), id = "manual") +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = feature_id),
               data = follow_df, fill = "#C84B3B", position = position_follow(layer = "manual", by = "feature_id", offset = 1.6)) +
  geom_site(aes(seq_id = seq_id, pos = pos), data = sites_df, position = position_spread(side = "negative", max_displacement = 14)) +
  geom_labels(aes(seq_id = seq_id, label = seq_id), geom = "seq", anchor = "start", hjust = 1) +
  coord_collinear(row_gap = 18, fit = "labels")
