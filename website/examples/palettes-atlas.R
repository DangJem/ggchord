library(ggchord)
library(ggplot2)
library(dplyr)

# Build a visual swatch atlas of every built-in ggchord palette family
palettes <- list(
  "pal_ggchord()" = pal_ggchord(6),
  "pal_sequence()" = pal_sequence(paste0("S", 1:6)),
  "pal_strand()" = pal_strand(),
  "pal_feature_type()" = pal_feature_type(c("CDS", "gene", "promoter", "rep_origin", "terminator", "misc_feature")),
  "pal_plasmid()" = pal_plasmid()[c("cds", "resistance_gene", "rep_origin", "primer_bind", "mcs", "protein_bind")],
  "pal_signal()" = pal_signal(),
  "pal_identity_pct_continuous()" = pal_identity_pct_continuous(),
  "pal_identity_pct_binned()" = pal_identity_pct_binned(),
  "pal_residue('DNA')" = pal_residue("DNA")[c("A", "C", "G", "T")],
  "pal_residue('AA', 'chemistry')" = pal_residue("AA", palette = "chemistry")[c("G", "N", "K", "D", "A", "C")]
)

swatch_df <- bind_rows(lapply(seq_along(palettes), function(i) {
  cols <- palettes[[i]]
  nms <- names(cols)
  if (is.null(nms)) nms <- as.character(seq_along(cols))
  data.frame(
    family = names(palettes)[i],
    idx = seq_along(cols),
    label = nms,
    hex = unname(cols),
    stringsAsFactors = FALSE
  )
}))
swatch_df$family <- factor(swatch_df$family, levels = rev(names(palettes)))

# Also verify the full role-to-scale mapping helper
role_scales <- scales_ggchord()

ggplot(swatch_df, aes(x = idx, y = family, fill = hex)) +
  geom_tile(width = 0.86, height = 0.72, colour = "#3A494E", linewidth = 0.25) +
  geom_text(
    aes(label = label),
    size = 2.6, colour = "#1E2D32", fontface = "bold",
    vjust = -1.65
  ) +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.08))) +
  labs(
    title = paste0("Built-in ggchord palette atlas (", length(role_scales), " default role scales)"),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(face = "bold", colour = "#24363A", size = 9.2),
    plot.title = element_text(face = "bold", colour = "#24363A", size = 12, margin = margin(b = 8))
  )
