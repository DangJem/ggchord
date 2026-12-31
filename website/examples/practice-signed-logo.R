# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

energy_path <- system.file(
  "extdata", "practice", "logomaker_crp_energy.txt",
  package = "ggchord"
)
crp_raw <- read.delim(energy_path, comment.char = "#", stringsAsFactors = FALSE)

# Negate delta-G (kcal/mol) so positive heights indicate favourable CRP binding affinity (-ddG)
bases <- c("A", "C", "G", "T")
crp_long <- bind_rows(lapply(bases, function(b) {
  data.frame(
    column = as.integer(crp_raw$pos) + 1L,
    letter = b,
    weight = -as.numeric(crp_raw[[b]]),
    alphabet = "DNA",
    stringsAsFactors = FALSE
  )
})) |>
  arrange(column, letter)

# Identify the most favourable base and total energetic span (kcal/mol) at each position
col_summary <- crp_long |>
  group_by(column) |>
  summarise(
    preferred = letter[which.max(weight)],
    max_affinity = max(weight),
    energy_span = max(weight) - min(weight),
    .groups = "drop"
  )

aln <- as_ggchord_alignment(
  c("CRP preferred" = paste(col_summary$preferred, collapse = "")),
  alphabet = "DNA"
)
# @step inputs data head(col_summary, 6)

# @section plot
dna_pal <- c(A = "#2F855A", C = "#2B6CB0", G = "#D69E2E", T = "#C53030")

ggchord(aln) +
  geom_grid(alphabet = "DNA", alpha = 0.20, size = 3.1) +
  scale_fill_residue("DNA", values = dna_pal, guide = "none") +
  geom_logo(
    aes(pos = column, letter = letter, weight = weight),
    data = crp_long, method = "weight", alphabet = "DNA"
  ) +
  layout_track("span", side = "top", thickness = 11, gap = 2.5) +
  geom_track_col(
    aes(pos = column, y = energy_span, fill = energy_span),
    data = col_summary, track = "span",
    colour = NA, width = 0.72, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "Span (kcal/mol)", limits = c(0, 2.2)),
    tracks = "span"
  ) +
  scale_for(
    scale_fill_gradient(
      name = "Energy span (kcal/mol)",
      low = "#CBD5E1", high = "#991B1B", limits = c(0, 2.1)
    ),
    tracks = "span"
  ) +
  layout_grid(columns_per_line = nrow(col_summary)) +
  coord_grid() +
  labs(
    title = expression(italic("E. coli") ~ "CRP binding energy logo (Kinney et al. 2010 / Logomaker)"),
    subtitle = "Signed -ddG weights (kcal/mol) via geom_logo(method = 'weight'): favourable bases above zero, unfavourable below"
  ) +
  theme_ggchord_publication()
