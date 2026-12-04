# @section source
library(ggchord)

bases <- c("cds-WGH15551.1" = "ATGAGCGAATCCAAGGCCGTCTCC")
origins <- data.frame(accver = names(bases), source_accver = "OQ646790.1",
                      start = 11006, strand = "+", source_length = 57367)
# @step source data origins

# @section cells
cells <- as_ggchord_alignment(bases, alphabet = "DNA", source_data = origins)
# @step cells data head(cells[c("alignment_column", "symbol", "source_position")], 3)

# @section overview
overview <- ggchord(cells) + geom_residue()
# @step overview plot overview

# @section window
window <- data.frame(accver = "OQ646790.1", start = 11014, end = 11021)
# @step window data paste(cells$symbol[cells$source_position %in% seq(window$start, window$end)], collapse = "")

fusion_magnify_auto(overview, window, level = "residue",
                    layout = layout_fusion_grid(ncol = 1))
