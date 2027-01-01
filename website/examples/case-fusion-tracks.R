# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

study <- flagship_fusion_example
seqs_full <- genome_comparison_example$sequences
seqs <- seqs_full |> select(seq_id, length)
all_cds <- genome_comparison_example$annotations |>
  filter(type == "CDS") |>
  mutate(feature_id = ifelse(is.na(feature_id) | !nzchar(feature_id),
    paste(seq_id, start, end, strand, sep = "/"),
    feature_id))

# Curate major CDS for a clean chord backbone
chord_cds <- all_cds |>
  filter((!is.na(anno) & nzchar(anno) & anno != "hypothetical protein") |
    ((end - start + 1) >= 850))

all_hsp <- genome_comparison_example$source_alignments
overview_hsp <- study$links

# Select the four orthologous RNR-L CDS blocks (~1.7 kb)
rnr_cds_blocks <- all_cds |>
  filter(
    (seq_id == "MT108731.1" & start == 49101) |
    (seq_id == "MT118296.1" & start == 29921) |
    (seq_id == "OQ646790.1" & start == 31762) |
    (seq_id == "OR222515.1" & start == 32239)
  ) |>
  mutate(feature_id = paste0("rnr_cds:", seq_id))

# Exact 54-bp (18 in-frame codons, ungapped) four-way RNR-L locus
rnr_win <- data.frame(
  seq_id = c("MT108731.1", "MT118296.1", "OQ646790.1", "OR222515.1"),
  start  = c(49332, 30152, 31969, 32470),
  end    = c(49385, 30205, 32022, 32523),
  stringsAsFactors = FALSE
)
rnr_sites <- rnr_win |>
  mutate(pos = floor((start + end) / 2), site_id = paste0("rnr_site:", seq_id))

rnr_point_links <- data.frame(
  seq_id  = c("MT108731.1", "MT118296.1", "OQ646790.1", "OR222515.1"),
  pos     = rnr_sites$pos[c(1, 2, 3, 4)],
  seq_id2 = c("MT118296.1", "OQ646790.1", "OR222515.1", "MT108731.1"),
  pos2    = rnr_sites$pos[c(2, 3, 4, 1)],
  stringsAsFactors = FALSE
)

# Build the source-backed four-sequence DNA alignment
rnr_strs <- setNames(mapply(function(id, s, e) {
  substring(seqs_full$sequence[seqs_full$seq_id == id], s, e)
}, rnr_win$seq_id, rnr_win$start, rnr_win$end), rnr_win$seq_id)

src_meta <- data.frame(
  row_id = rnr_win$seq_id,
  seq_id = rnr_win$seq_id,
  start  = rnr_win$start,
  strand = "+",
  source_length = seqs$length[match(rnr_win$seq_id, seqs$seq_id)],
  stringsAsFactors = FALSE
)
rnr_aln <- as_ggchord_alignment(
  rnr_strs, alphabet = "DNA",
  source_data = src_meta, alignment_id = "rnr_4way"
)
rnr_cells <- alignment_cells(rnr_aln)

col_stats <- alignment_statistics(rnr_cells) |>
  mutate(conservation_pct = pmax(0, pmin(100, 100 * (1 - entropy / log2(4)))))

genetic_code <- c(
  TTT = "F", TTC = "F", TTA = "L", TTG = "L",
  TCT = "S", TCC = "S", TCA = "S", TCG = "S",
  TAT = "Y", TAC = "Y", TAA = "*", TAG = "*",
  TGT = "C", TGC = "C", TGA = "*", TGG = "W",
  CTT = "L", CTC = "L", CTA = "L", CTG = "L",
  CCT = "P", CCC = "P", CCA = "P", CCG = "P",
  CAT = "H", CAC = "H", CAA = "Q", CAG = "Q",
  CGT = "R", CGC = "R", CGA = "R", CGG = "R",
  ATT = "I", ATC = "I", ATA = "I", ATG = "M",
  ACT = "T", ACC = "T", ACA = "T", ACG = "T",
  AAT = "N", AAC = "N", AAA = "K", AAG = "K",
  AGT = "S", AGC = "S", AGA = "R", AGG = "R",
  GTT = "V", GTC = "V", GTA = "V", GTG = "V",
  GCT = "A", GCC = "A", GCA = "A", GCG = "A",
  GAT = "D", GAC = "D", GAA = "E", GAG = "E",
  GGT = "G", GGC = "G", GGA = "G", GGG = "G"
)
dna_mat <- do.call(rbind, strsplit(rnr_strs, "", fixed = TRUE))
n_col <- ncol(dna_mat)
site_class <- character(n_col)
for (j in seq_len(n_col)) {
  bases <- unique(dna_mat[, j])
  if (length(bases) == 1L) {
    site_class[j] <- "Invariant"
  } else {
    cod_start <- ((j - 1L) %/% 3L) * 3L + 1L
    codons <- apply(dna_mat[, cod_start:(cod_start + 2L), drop = FALSE], 1, paste0, collapse = "")
    aas <- unique(unname(genetic_code[codons]))
    site_class[j] <- if (length(aas) == 1L) "Synonymous SNP" else "Nonsynonymous SNP"
  }
}
grid_site_track <- data.frame(
  column = seq_len(n_col),
  site_class = factor(site_class, levels = c("Invariant", "Synonymous SNP", "Nonsynonymous SNP")),
  stringsAsFactors = FALSE
)

# @section signals
km11 <- find_kmer_matches(seqs_full, seqs_full, k = 11, strand = "both") |>
  filter(seq_id != seq_id2)

compute_orthogonal_signals <- function(seq_tbl, km_tbl, win = 1500L, step = 750L) {
  bind_rows(lapply(seq_len(nrow(seq_tbl)), function(i) {
    id <- seq_tbl$seq_id[i]
    chars <- strsplit(toupper(seq_tbl$sequence[i]), "", fixed = TRUE)[[1L]]
    n <- length(chars)
    starts <- seq.int(1L, max(1L, n - win + 1L), by = step)
    ends <- pmin(n, starts + win - 1L)
    mids <- floor((starts + ends) / 2)
    km_pos <- sort(unique(km_tbl$pos[km_tbl$seq_id == id]))

    gc_pct <- numeric(length(starts))
    gc_skew <- numeric(length(starts))
    ry_skew <- numeric(length(starts))
    kmer_pct <- numeric(length(starts))

    for (j in seq_along(starts)) {
      w <- chars[starts[j]:ends[j]]
      g <- sum(w == "G")
      c_ <- sum(w == "C")
      a <- sum(w == "A")
      t_ <- sum(w == "T")
      gc_pct[j] <- 100 * (g + c_) / length(w)
      gc_skew[j] <- if ((g + c_) == 0L) 0 else (g - c_) / (g + c_)
      ry_skew[j] <- ((a + g) - (c_ + t_)) / length(w)
      kmer_pct[j] <- 100 * sum(km_pos >= starts[j] & km_pos <= ends[j]) / (ends[j] - starts[j] + 1L)
    }

    data.frame(
      seq_id = id, start = starts, end = ends, pos = mids,
      gc_pct = gc_pct, gc_skew = gc_skew, ry_skew = ry_skew,
      ry_sign = ifelse(ry_skew >= 0, "R > Y (purine)", "Y > R (pyrimidine)"),
      kmer_pct = kmer_pct,
      stringsAsFactors = FALSE
    )
  }))
}

sig_all <- compute_orthogonal_signals(seqs_full, km11, win = 1500L, step = 750L)

kmer_peaks <- sig_all |>
  group_by(seq_id) |>
  filter(kmer_pct >= quantile(kmer_pct, 0.90)) |>
  ungroup()

hsp_blocks <- bind_rows(
  all_hsp |> transmute(seq_id = seq_id, start = pmin(start, end), end = pmax(start, end)),
  all_hsp |> transmute(seq_id = seq_id2, start = pmin(start2, end2), end = pmax(start2, end2))
)
# @step signals data rnr_win

# @section palette
paper <- "#FFFCF5"
sequence_colours <- c(
  "MT108731.1" = "#E64B35", "MT118296.1" = "#233E4A",
  "OQ646790.1" = "#269B82", "OR222515.1" = "#D59B17"
)
ry_colours <- c(
  "R > Y (purine)" = "#C99545",
  "Y > R (pyrimidine)" = "#6B8296"
)
site_class_colours <- c(
  "Invariant" = "#E3E8E5",
  "Synonymous SNP" = "#7A629D",
  "Nonsynonymous SNP" = "#A6385B"
)
soft_dna <- c(
  A = "#E8B7AE", T = "#EBD6A7",
  G = "#A4D2C7", C = "#AEC9E4"
)

ring_headers <- data.frame(
  x = rep(0, 5),
  y = c(1.115, 1.240, 1.375, 1.510, 1.645),
  label = c("1 · GC%", "2 · HSP depth", "3 · GC skew", "4 · 11-mer %", "5 · R-Y skew"),
  colour = c("#8C4430", "#654778", "#284B66", "#3A6140", "#8A6224"),
  stringsAsFactors = FALSE
)

panel_theme <- theme_ggchord_publication(base_size = 10.5) +
  theme(
    plot.background = element_rect(fill = paper, colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 9.2, face = "bold", colour = "#1E3C47"),
    legend.text = element_text(size = 8.4, colour = "#25363B"),
    legend.key.spacing.x = unit(2.5, "mm"),
    legend.margin = margin(2, 4, 2, 4),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0, colour = "#1E3C47"),
    plot.subtitle = element_text(size = 8.8, colour = "#52646A", hjust = 0),
    plot.margin = margin(2, 4, 2, 4)
  )

# @section chord
chord_tracks <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = overview_hsp, id = "hsp_ribbons",
    position = position_offset_ends(offset = -4.5, offset2 = -4.5),
    alpha = 0.24, linewidth = 0.16, colour = "#516960",
    curvature = 0.54, avoid = "smooth"
  ) +
  geom_seq_arrow(
    aes(colour = seq_id), linewidth = 1.25,
    arrow = arrow(length = unit(1.5, "mm"), type = "closed")
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = seq_id),
    data = chord_cds, id = "cds_genes",
    position = position_offset(1.9),
    thickness = 1.45, linewidth = 0.12, colour = "#FFFCF5"
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = seq_id),
    data = rnr_cds_blocks, id = "rnr_feat",
    shape = shape_spec("block"),
    position = "identity", thickness = 2.8, linewidth = 0.40, colour = "#1E3C47"
  ) +
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = seq_id),
    data = rnr_sites, id = "rnr_site",
    shape = "diamond", size = 2.8
  ) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = seq_id),
    data = rnr_point_links, id = "rnr_links",
    position = position_offset_ends(offset = -4.5, offset2 = -4.5),
    linewidth = 0.42, alpha = 0.50, curvature = 0.36
  ) +
  layout_track("r1_gc", side = "positive", order = 1, thickness = 2.8, gap = 4.6) +
  geom_track_tile(
    aes(seq_id = seq_id, pos = pos, y = 0.5, fill = gc_pct),
    data = sig_all, track = "r1_gc", id = "r1_gc_l",
    width = 770, height = 0.92, bounds = "clip", inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(0, 1), guide = "none"), tracks = "r1_gc") +
  scale_for(
    scale_fill_gradientn(
      name = "A · Ring 1: GC (%)",
      colours = c("#F2E8D8", "#C8815D", "#753626"),
      limits = c(54, 68), oob = squish, breaks = c(56, 60, 64, 68),
      guide = guide_colorbar(
        order = 3, barwidth = unit(58, "mm"), barheight = unit(4.0, "mm"),
        theme = theme(legend.title = element_text(vjust = 0.85, margin = margin(r = 7)))
      )
    ),
    layers = "r1_gc_l"
  ) +
  layout_track("r2_hsp", side = "positive", order = 2, thickness = 4.8, gap = 1.9) +
  stat_coverage(
    aes(seq_id = seq_id, start = start, end = end, y = after_stat(mean_depth)),
    data = hsp_blocks, track = "r2_hsp", binwidth = 1400,
    fill = "#7C5D8F", alpha = 0.82, colour = NA, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(0, 3.2), guide = "none"), tracks = "r2_hsp") +
  layout_track("r3_skew", side = "positive", order = 3, thickness = 5.0, gap = 1.9) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc_skew),
    data = sig_all, track = "r3_skew", position = "identity", baseline = 0,
    fill = "#5A82A3", alpha = 0.32, colour = NA, inherit.aes = FALSE
  ) +
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = gc_skew),
    data = sig_all, track = "r3_skew",
    colour = "#284B66", linewidth = 0.44, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(-0.11, 0.11), oob = squish, guide = "none"), tracks = "r3_skew") +
  layout_track("r4_kmer", side = "positive", order = 4, thickness = 5.0, gap = 1.9) +
  geom_track_step(
    aes(seq_id = seq_id, pos = pos, y = kmer_pct),
    data = sig_all, track = "r4_kmer",
    colour = "#4B7552", linewidth = 0.48, inherit.aes = FALSE
  ) +
  geom_track_point(
    aes(seq_id = seq_id, pos = pos, y = kmer_pct),
    data = kmer_peaks, track = "r4_kmer",
    colour = "#27472C", fill = "#FFFCF5", shape = 21, size = 1.05, stroke = 0.35,
    inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(0, 105), guide = "none"), tracks = "r4_kmer") +
  layout_track("r5_ry", side = "positive", order = 5, thickness = 4.8, gap = 1.9) +
  geom_track_bar(
    aes(seq_id = seq_id, pos = pos, y = ry_skew, fill = ry_sign),
    data = sig_all, track = "r5_ry", id = "r5_ry_l",
    stat = "identity", position = "identity", baseline = 0,
    width = 620, alpha = 0.88, colour = NA, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(-0.09, 0.09), oob = squish, guide = "none"), tracks = "r5_ry") +
  scale_for(
    scale_fill_manual(
      name = "A · Ring 5: Purine skew",
      values = ry_colours, limits = names(ry_colours), drop = FALSE,
      guide = guide_legend(
        nrow = 1, order = 4,
        theme = theme(legend.key.width = unit(5.5, "mm"),
          legend.key.height = unit(4.2, "mm"))
      )
    ),
    layers = "r5_ry_l"
  ) +
  scale_for(
    scale_fill_identity_pct(
      name = "A · Identity (%)",
      guide = guide_coloursteps(
        order = 2, even.steps = FALSE, show.limits = TRUE,
        theme = theme(
          legend.key.width = unit(96, "mm"),
          legend.key.height = unit(4.0, "mm"),
          legend.title = element_text(vjust = 0.85, margin = margin(r = 7)),
          legend.text = element_text(size = 8.2)
        )
      )
    ),
    layers = "hsp_ribbons"
  ) +
  scale_colour_manual(
    aesthetics = c("colour", "fill"),
    name = "A · Genome (5-role)",
    values = sequence_colours,
    limits = names(sequence_colours), drop = FALSE,
    guide = guide_legend(
      nrow = 1, order = 1,
      theme = theme(
        legend.key.width = unit(15, "mm"),
        legend.key.height = unit(8.8, "mm")
      )
    )
  ) +
  geom_text(
    aes(x = x, y = y, label = label),
    data = ring_headers,
    colour = ring_headers$colour,
    size = 2.8, fontface = "bold", hjust = 0.5, vjust = 0.5,
    inherit.aes = FALSE
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = seq_id),
    data = filter(seqs, seq_id != "OR222515.1"),
    size = 3.15, fontface = "bold", colour = "#1E3C47",
    label_layout = label_layout_fixed(orientation = "tangent", side = "positive", offset = 37.5)
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, label = seq_id),
    data = filter(seqs, seq_id == "OR222515.1"),
    anchor = "end", hjust = 0.5, size = 3.15, fontface = "bold", colour = "#1E3C47",
    label_layout = label_layout_fixed(orientation = "tangent", side = "positive", offset = 37.5, offset_along = -22)
  ) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(orientation = study$orientation, gap = c(8, 8, 8, 38)) +
  coord_chord(start_angle = 19, fit = "labels", clip = "off") +
  labs(
    title = "A  |  Four-genome 5-track chord",
    subtitle = "5 orthogonal outer tracks: GC% · BLASTn depth · GC skew · 11-mer % · Purine skew"
  ) +
  panel_theme +
  render_policy(mode = "fixed")

# @section grid
# Order rows top-to-bottom by anchor height on Panel A so trajectories never cross
grid_row_order <- c("MT108731.1", "OR222515.1", "MT118296.1", "OQ646790.1")

grid_tracks <- ggchord(
  rnr_cells,
  aes(seq_id = seq_id, pos = column, letter = letter, source_pos = pos)
) +
  geom_grid(alphabet = "DNA", aligned = TRUE, alpha = 0.88, size = 3.15,
    cell_colour = "#6A7675", cell_linewidth = 0.18) +
  scale_fill_residue("DNA", values = soft_dna, guide = "none") +
  geom_consensus(size = 3.15) +
  geom_logo(method = "bits") +
  layout_track("g_cons", side = "top", thickness = 8.5, gap = 1.8) +
  geom_track_col(
    aes(pos = column, y = conservation_pct),
    data = col_stats, track = "g_cons",
    fill = "#2B7A78", alpha = 0.42, colour = NA, width = 0.78, inherit.aes = FALSE
  ) +
  geom_track_step(
    aes(pos = column, y = conservation_pct),
    data = col_stats, track = "g_cons",
    colour = "#1F585B", linewidth = 0.48, inherit.aes = FALSE
  ) +
  scale_for(
    scale_y_continuous(
      "Cons.%", limits = c(0, 100), breaks = c(0, 100),
      guide = guide_axis(theme = theme(
        axis.title = element_text(size = 7.4, colour = "#52646A"),
        axis.text = element_text(size = 7.0, colour = "#52646A")
      ))
    ),
    tracks = "g_cons"
  ) +
  layout_track("g_site", side = "bottom", thickness = 3.4, gap = 1.4) +
  geom_track_tile(
    aes(pos = column, y = 0.5, fill = site_class),
    data = grid_site_track, track = "g_site", id = "g_site_l",
    height = 0.86, width = 0.94, colour = "#FFFCF5", linewidth = 0.22,
    inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(0, 1), guide = "none"), tracks = "g_site") +
  scale_for(
    scale_fill_manual(
      name = "B · Codon site",
      values = site_class_colours,
      limits = names(site_class_colours), drop = FALSE,
      guide = guide_legend(
        nrow = 1, order = 5,
        theme = theme(legend.key.width = unit(5.5, "mm"),
          legend.key.height = unit(4.2, "mm"))
      )
    ),
    layers = "g_site_l"
  ) +
  scale_seq_discrete(breaks = seq(1, 54, by = 3)) +
  layout_grid(
    order = grid_row_order,
    columns_per_line = 18L,
    block_gap = 5.5
  ) +
  coord_grid(ratio = 1.0, clip = "off") +
  labs(
    title = "B  |  Converged 4-genome RNR-L alignment",
    subtitle = "54 bp (18 codons, 6 codons/block) · logo, conservation & codon site class",
    x = "Alignment column (RNR-L frame +0 codons)"
  ) +
  panel_theme +
  theme(
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 8.4, face = "bold", colour = "#1E3C47", margin = margin(r = 3)),
    axis.text.x = element_text(size = 7.6, colour = "#52646A"),
    axis.title.x = element_text(size = 8.5, colour = "#52646A", margin = margin(t = 3)),
    plot.margin = margin(2, 6, 2, 10)
  ) +
  render_policy(mode = "fixed")

# @section assembly
lines_chord_to_grid <- rnr_win |>
  mutate(
    pos = floor((start + end) / 2),
    seq_id2 = seq_id,
    pos2 = start,
    panel_path = "chord",
    panel_path2 = "grid"
  )

areas <- tribble(
  ~panel,  ~xmin, ~xmax, ~ymin, ~ymax,
  "chord", 0.00,  0.555, 0.01,  0.99,
  "grid",  0.555, 1.00,  0.01,  0.99
)

fusion_tracks_overview <- ggchord_fusion(
  list(chord = chord_tracks, grid = grid_tracks),
  guides = "collect"
) +
  layout_fusion(areas) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos,
        seq_id2 = seq_id2, pos2 = pos2,
        panel_path = panel_path, panel_path2 = panel_path2, colour = seq_id),
    data = lines_chord_to_grid,
    linewidth = 0.62, alpha = 0.64, curvature = 0.06, linetype = "dashed",
    show.legend = FALSE
  ) +
  scale_colour_manual(values = sequence_colours, guide = "none") +
  labs(
    title = "Four bacteriophage genomes: five-track chord converged into RNR-L codon alignment",
    subtitle = "Orthologous ribonucleotide reductase loci linked by dashed trajectories from 5 orthogonal whole-genome tracks to nucleotide resolution",
    caption = paste0(
      "Panel A tracks (inner→outer): 1 GC% (54–68%), 2 BLASTn HSP depth (0–3.2×), ",
      "3 GC skew (-0.11 to +0.11), 4 shared 11-mer (0–100%), 5 purine skew (-0.09 to +0.09)."
    )
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.box.spacing = unit(6.5, "mm"),
    legend.spacing.x = unit(9.0, "mm"),
    legend.spacing.y = unit(3.2, "mm"),
    legend.title = element_text(size = 9.2, face = "bold", colour = "#1E3C47", margin = margin(r = 5)),
    legend.text = element_text(size = 8.4, colour = "#25363B"),
    legend.margin = margin(4, 6, 2, 6),
    plot.background = element_rect(fill = paper, colour = NA),
    plot.margin = margin(8, 10, 6, 10),
    plot.title = element_text(face = "bold", size = 16.5, colour = "#1E3C47"),
    plot.subtitle = element_text(size = 9.6, colour = "#52646A", margin = margin(b = 5)),
    plot.caption = element_text(size = 8.2, colour = "#52646A", hjust = 0, margin = margin(t = 5))
  )

fusion_tracks_overview
