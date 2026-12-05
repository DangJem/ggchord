# @section source
library(ggchord)

bases <- c("cds-WGH15551.1" = "ATGAGCGAATCCAAGGCCGTCTCC")
origins <- data.frame(accver = names(bases), source_accver = "OQ646790.1",
                      start = 11006, strand = "+", source_length = 57367)
# @step source data origins

# @section cells
alignment <- as_ggchord_alignment(bases, alphabet = "DNA", source_data = origins)
cells <- alignment_cells(alignment)
# @step cells data head(cells[c("col", "letter", "pos")], 3)

# @section overview
overview <- ggchord(alignment) + geom_alignment()
# @step overview plot overview

# @section window
window <- data.frame(accver = "OQ646790.1", start = 11014, end = 11021)
# @step window data paste(cells$letter[cells$pos %in% seq(window$start, window$end)], collapse = "")

fusion_magnify_auto(overview, window, level = "residue",
                    layout = layout_fusion_grid(ncol = 1))
