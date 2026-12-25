library(ggchord)
library(ggplot2)

# Canonical S3 tables carry structural roles automatically
seqs_s3 <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(100, 80)))
link_s3 <- as_ggchord_link(data.frame(
  seq_id = "A", start = 20, end = 40,
  seq_id2 = "B", start2 = 30, end2 = 50
))
p_canonical <- ggchord(seqs_s3) +
  geom_seq_arrow() +
  geom_link_ribbon(data = link_s3) +
  coord_chord() +
  labs(title = "Canonical S3 tables")

# Plain data frames use arbitrary column names mapped explicitly in aes()
seqs_raw <- data.frame(contig = c("A", "B"), size = c(100, 80))
link_raw <- data.frame(
  q = "A", q1 = 20, q2 = 40,
  s = "B", s1 = 30, s2 = 50
)
p_explicit <- ggchord(seqs_raw, aes(seq_id = contig, length = size)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = q, start = q1, end = q2,
        seq_id2 = s, start2 = s1, end2 = s2),
    data = link_raw
  ) +
  coord_chord() +
  labs(title = "Plain data.frame + explicit aes()")

ggchord_fusion(list(a = p_canonical, b = p_explicit)) +
  layout_fusion_grid(ncol = 2)
