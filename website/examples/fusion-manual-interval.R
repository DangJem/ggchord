library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
features <- data.frame(seq_id = "R", start = c(20, 60), end = c(35, 75))
window <- data.frame(instance_id = "detail", seq_id = "R", start = 15, end = 40)

overview <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_feature(aes(seq_id = seq_id, start = start, end = end), data = features) +
  coord_circular()

detail <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_site(aes(seq_id = seq_id, pos = pos), data = data.frame(seq_id = "R", pos = 25), shape = "circle") +
  layout_sequences(windows = window) +
  coord_collinear()

# @step detail plot detail
fusion_magnify_manual(overview, detail, window)
