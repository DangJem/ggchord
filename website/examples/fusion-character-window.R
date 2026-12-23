# @section source
library(ggchord)
library(ggplot2)
library(dplyr)

reference <- genome_comparison_example$sequences |>
  filter(seq_id == "OQ646790.1") |>
  select(seq_id, length, seq_unit, sequence) |>
  mutate(alphabet = "DNA")
# @step source data select(reference, seq_id, length, seq_unit, alphabet)

# @section overview
observations <- as_ggchord_residues(reference, "DNA") |>
  filter(pos >= 11014, pos <= 11021)
overview <- ggchord(
  reference,
  aes(seq_id = seq_id, length = length, sequence = sequence, alphabet = alphabet)
) +
  geom_residue_tile(
    aes(seq_id = seq_id, pos = pos, letter = letter, alphabet = alphabet),
    data = observations
  ) +
  geom_seq() +
  coord_collinear() +
  scale_seq_continuous(
    breaks = c(1, 10000, 20000, 30000, 40000, 50000, reference$length),
    minor_breaks = NULL
  ) +
  labs(title = reference$seq_id)
# @step overview plot overview

# @section window
window <- data.frame(seq_id = reference$seq_id, start = 11014, end = 11021)
# @step window data window

fusion_magnify_auto(
  overview, window, level = "residue",
  layout = layout_fusion_grid(ncol = 1, heights = c(1, 1.2)),
  detail = function(plot) plot + guides(x = guide_axis(n.dodge = 2)),
  alpha = 0.07
)
