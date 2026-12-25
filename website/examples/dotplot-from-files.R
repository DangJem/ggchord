library(ggchord)
library(ggplot2)
library(dplyr)

blast_file <- system.file("extdata", "tutorial", "MT108731.1__MT118296.1.tsv", package = "ggchord")
links <- read_blast(blast_file)
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% c("MT108731.1", "MT118296.1")) |>
  select(seq_id, length)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2,
        colour = identity_pct, linewidth = alignment_length),
    data = links
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  scale_linewidth_continuous(name = "Length (bp)", range = c(0.6, 1.8)) +
  layout_dotplot(x_order = "MT108731.1", y_order = "MT118296.1") +
  coord_dotplot() +
  labs(title = "read_blast() direct import: MT108731.1 vs. MT118296.1")
