library(ggchord)
library(ggplot2)

bases <- c("cds-WGH15551.1" = "ATGAGCGAATCCAAGGCCGTCTCC")
source <- data.frame(accver = names(bases), source_accver = "OQ646790.1",
                     start = 11006, strand = "+", source_length = 57367)
cells <- as_ggchord_alignment(bases, alphabet = "DNA", source_data = source)

alignment <- ggplot(cells, aes(alignment_column, accver, label = symbol)) +
  geom_residue() +
  coord_fixed()
alignment <- register_ggchord_alignment(alignment, cells)

region <- data.frame(accver = "OQ646790.1", start = 11014, end = 11021)
fusion_magnify_auto(alignment, region, level = "residue",
                    layout = layout_fusion_grid(ncol = 1))
