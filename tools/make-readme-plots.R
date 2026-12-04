# Run from the repository root. The optional directory defaults to man/figures.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript tools/make-readme-plots.R [output-directory]")
output <- if (length(args)) args[[1L]] else "man/figures"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# Use the same recipes, dimensions and device-time Fusion layout as the handbook.
figures <- c(
  "start-comparison" = "readme-first-plot", "case-chord" = "showcasechord",
  "case-collinear" = "showcasecollinear", "case-radial" = "flagradial",
  "case-sankey" = "flagsankey", "case-dotplot" = "flagdotplot", "case-fusion" = "flagfusion"
)
rendered <- tempfile("readme-handbook-")
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla",
  "tools/website/draw-handbook.R", ".", shQuote(rendered), names(figures)))
if (status != 0L) stop("Could not render the README handbook figures")
copied <- file.copy(file.path(rendered, paste0(names(figures), ".png")),
  file.path(output, paste0(figures, ".png")), overwrite = TRUE)
if (!all(copied)) stop("Could not copy README figures: ", paste(names(figures)[!copied], collapse = ", "))

# The README circular map uses the dense pETDuet-1 record with 139 enzyme rows.
pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
source("tools/plasmid-catalogue.R", local = TRUE)
plasmid <- draw_reference_map(flagship_circular_example$dense)
ggplot2::ggsave(file.path(output, "showcaseplasmid.png"), plasmid, width = 16.5, height = 8,
  dpi = 144, units = "in", bg = "#FFFCF5")
