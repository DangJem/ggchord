# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

brca2_path <- system.file("extdata", "P51587-signatures.tsv", package = "ggchord")
pka_path <- system.file("extdata", "P00517-signatures.tsv", package = "ggchord")

# Read real UniProt/InterPro Pfam domain signatures in native amino-acid (aa) coordinates
brca2_sig <- read_signature_matches(brca2_path)
pka_sig <- read_signature_matches(pka_path)

seqs <- data.frame(
  seq_id = c("BRCA2 (P51587)", "PKA-C alpha (P00517)"),
  length = c(3418L, 351L),
  domain_type = "cell",
  stringsAsFactors = FALSE
)

domains <- bind_rows(
  as.data.frame(brca2_sig$features$signature) |> mutate(seq_id = "BRCA2 (P51587)"),
  as.data.frame(pka_sig$features$signature) |> mutate(seq_id = "PKA-C alpha (P00517)")
) |>
  mutate(
    domain_label = case_when(
      signature_id == "PF00634" ~ "BRC repeat",
      signature_id == "PF09169" ~ "Helical",
      signature_id == "PF09103" ~ "OB1",
      signature_id == "PF09121" ~ "Tower",
      signature_id == "PF21318" ~ "OB2",
      signature_id == "PF09104" ~ "OB3",
      signature_id == "PF22687" ~ "TR2",
      TRUE ~ "Protein kinase"
    ),
    neglog10_e = -log10(pmax(as.numeric(source_score), 1e-120)),
    mid_aa = as.integer((start + end) %/% 2L)
  )
# @step inputs data domains[, c("seq_id", "signature_id", "domain_label", "start", "end", "source_score")]

# @section plot
domain_palette <- c(
  "BRC repeat" = "#D97706",
  "Helical" = "#2563EB",
  "OB1" = "#0D9488",
  "Tower" = "#7C3AED",
  "OB2" = "#0891B2",
  "OB3" = "#0F766E",
  "TR2" = "#BE123C",
  "Protein kinase" = "#4F46E5"
)

ggchord(seqs, aes(seq_id = seq_id, length = length, domain_type = domain_type)) +
  geom_seq(colour = "#64748B", linewidth = 0.9) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = domain_label),
    data = domains,
    shape = "block", colour = "#1E293B", linewidth = 0.28, thickness = 4.2,
    position = position_offset(0),
    inherit.aes = FALSE
  ) +
  geom_feature_label(
    aes(seq_id = seq_id, start = start, end = end, label = domain_label),
    data = domains,
    size = 2.7, colour = "#1E293B", inherit.aes = FALSE
  ) +
  scale_fill_manual(name = "Pfam domain", values = domain_palette) +
  layout_track("eval", side = "positive", thickness = 11, gap = 5.5) +
  geom_track_col(
    aes(seq_id = seq_id, pos = mid_aa, y = neglog10_e),
    data = domains, track = "eval",
    fill = "#475569", colour = NA, width = 38, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(name = "-log10(E)", breaks = c(0, 50, 100), limits = c(0, 105)),
    tracks = "eval"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -4),
    hjust = 1, size = 3.1, fontface = "bold"
  ) +
  layout_sequences(order = seqs$seq_id, gap = 24) +
  coord_collinear(axis = "x", fit = "labels", expand = TRUE) +
  labs(
    title = "Human BRCA2 and PKA Pfam domain architectures",
    subtitle = "Native amino-acid (aa) coordinates from InterPro/Pfam signatures with domain confidence tracks"
  ) +
  theme_ggchord_publication() +
  theme(plot.margin = margin(8, 12, 8, 28))
