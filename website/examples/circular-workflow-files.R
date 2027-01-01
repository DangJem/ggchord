library(ggchord)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE) |>
  as_ggchord_seq(topology = "circular")
cuts <- find_restriction_sites(seq_df, enzymes = c("EcoRI", "BamHI", "HindIII", "PstI"), circular = TRUE)
primers <- find_primer_bindings(seq_df, primers = primer_catalog(), circular = TRUE)[1:4, ]

ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  geom_primer(data = primers, id = "primers", fill = "#762A83", position = position_offset(4)) +
  geom_primer_label(aes(label = label), layer = "primers",
                    label_layout = label_layout_repel(region = "outside", offset = 5)) +
  geom_cuts(data = cuts, id = "cuts", colour = "#B54F39") +
  geom_cuts_label(aes(label = label), layer = "cuts",
                  label_layout = label_layout_repel(region = "inside", offset = 4)) +
  geom_seq_label_circle_center(aes(label = paste0(seq_id, "\n", scales::comma(length), " bp"))) +
  coord_circular(radius = 0.80, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
