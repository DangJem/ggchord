library(ggchord)
library(ggplot2)
library(dplyr)

# Compare probability-scaled and information-content (bits) protein sequence logos
prot_file <- system.file("extdata", "tutorial", "protein-aligned.fasta", package = "ggchord")
prot_aln <- read_aligned_fasta(prot_file, alphabet = "AA")

pick <- c(
  "gi|12644515|sp|Q9MBB1|CHSY_EQU" = "Equisetum CHSY",
  "gi|12644514|sp|Q9MB41|CHS2_IPO" = "Ipomoea CHS2",
  "gi|12644512|sp|Q9MB39|CHS4_IPO" = "Ipomoea CHS4",
  "gi|13925890|gb|AAK49457.1|"     = "Plant AAK49457",
  "gi|13936399|dbj|BAB47196.1|"    = "Plant BAB47196"
)

cells <- alignment_cells(prot_aln) |>
  filter(row_id %in% names(pick), column >= 336, column <= 363) |>
  mutate(row_id = unname(pick[row_id]), seq_id = row_id)

base_grid <- ggchord(
  cells,
  aes(
    seq_id = seq_id, row_id = row_id, column = column, pos = pos,
    letter = letter, alphabet = alphabet, alignment_id = alignment_id
  )
) +
  geom_grid(alpha = 0.78, size = 2.75) +
  scale_fill_residue("AA", palette = "clustalx_static", guide = "none") +
  geom_consensus(size = 2.75) +
  scale_seq_discrete(breaks = seq(336, 363, by = 5)) +
  layout_grid(order = unname(pick), columns_per_line = 28) +
  coord_grid(ratio = 1.0, clip = "off") +
  theme_ggchord_publication(base_size = 9.5) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank()
  )

p_prob <- base_grid +
  geom_logo(method = "probability") +
  labs(title = "method = 'probability' (relative residue frequency)")

p_bits <- base_grid +
  geom_logo(method = "bits") +
  labs(title = "method = 'bits' (Shannon information content)")

ggchord_fusion(
  panels = list(prob = p_prob, bits = p_bits),
  layout = layout_fusion(data.frame(
    panel = c("prob", "bits"),
    xmin = c(0, 0), xmax = c(1, 1),
    ymin = c(0.52, 0.00), ymax = c(1.00, 0.48)
  ))
)
