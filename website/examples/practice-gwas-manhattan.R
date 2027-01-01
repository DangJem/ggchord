# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

gwas_path <- system.file("extdata", "practice", "rmvp_pig60k.rds", package = "ggchord")
pig <- readRDS(gwas_path)

# Retain chromosomes 1-18 and X (chromosome Y holds a single marker in pig60K)
chr_levels <- c(as.character(1:18), "X")
gwas <- pig |>
  filter(as.character(Chromosome) %in% chr_levels) |>
  mutate(
    seq_id = factor(paste0("Chr", Chromosome), levels = paste0("Chr", chr_levels)),
    chr_parity = ifelse(as.integer(seq_id) %% 2L == 1L, "Odd chromosome", "Even chromosome"),
    neglog10_t1 = -log10(pmax(trait1, 1e-300)),
    neglog10_t2 = -log10(pmax(trait2, 1e-300)),
    neglog10_t3 = -log10(pmax(trait3, 1e-300))
  )

seqs <- gwas |>
  group_by(seq_id) |>
  summarise(length = max(Position), .groups = "drop") |>
  mutate(seq_id = as.character(seq_id), domain_type = "cell")

gwas <- gwas |> mutate(seq_id = as.character(seq_id))
sig_cutoff <- -log10(5e-8)

# Split background points from genome-wide significant peaks (P < 5e-8)
gwas_sig1 <- gwas |> filter(neglog10_t1 >= sig_cutoff)
gwas_sig2 <- gwas |> filter(neglog10_t2 >= sig_cutoff)
gwas_sig3 <- gwas |> filter(neglog10_t3 >= sig_cutoff)
# @step inputs data data.frame(chromosomes = nrow(seqs), snps = nrow(gwas), sig_trait1 = nrow(gwas_sig1), sig_trait2 = nrow(gwas_sig2), sig_trait3 = nrow(gwas_sig3))

# @section plot
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", fill = "#E2E8F0", colour = "#475569", linewidth = 0.3, thickness = 2.6) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = "negative", offset = 3.0), size = 2.7, fontface = "bold", colour = "#1E293B") +
  scale_seq_continuous(guide = "none") +
  layout_track("t1", side = "positive", thickness = 11, gap = 2.2) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t1, colour = chr_parity),
    data = gwas, track = "t1", id = "bg_t1",
    size = 0.45, alpha = 0.55, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t1),
    data = gwas_sig1, track = "t1",
    colour = "#DC2626", size = 1.6, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(name = "Trait 1 -log10(P)", limits = c(0, 9.5)), tracks = "t1") +
  scale_for(
    scale_colour_manual(values = c("Odd chromosome" = "#2B6CB0", "Even chromosome" = "#93C5FD"), guide = "none"),
    layers = "bg_t1"
  ) +
  layout_track("t2", side = "positive", thickness = 11, gap = 2.4) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t2, colour = chr_parity),
    data = gwas, track = "t2", id = "bg_t2",
    size = 0.45, alpha = 0.55, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t2),
    data = gwas_sig2, track = "t2",
    colour = "#DC2626", size = 1.6, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(name = "Trait 2 -log10(P)", limits = c(0, 9.8)), tracks = "t2") +
  scale_for(
    scale_colour_manual(values = c("Odd chromosome" = "#0F766E", "Even chromosome" = "#5EEAD4"), guide = "none"),
    layers = "bg_t2"
  ) +
  layout_track("t3", side = "positive", thickness = 11, gap = 2.4) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t3, colour = chr_parity),
    data = gwas, track = "t3", id = "bg_t3",
    size = 0.45, alpha = 0.55, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = Position, y = neglog10_t3),
    data = gwas_sig3, track = "t3",
    colour = "#DC2626", size = 1.6, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(name = "Trait 3 -log10(P)", limits = c(0, 9.5)), tracks = "t3") +
  scale_for(
    scale_colour_manual(values = c("Odd chromosome" = "#7C3AED", "Even chromosome" = "#C4B5FD"), guide = "none"),
    layers = "bg_t3"
  ) +
  layout_sequences(order = seqs$seq_id, gap = 2.0) +
  coord_chord() +
  labs(
    title = "Three-trait circular GWAS Manhattan landscape (Pig 60K)",
    subtitle = "44,579 SNPs across chromosomes 1-18 and X · red points mark genome-wide significance (P < 5e-8)"
  ) +
  theme_ggchord_publication()
