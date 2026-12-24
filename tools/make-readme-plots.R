# Run from the repository root. Without arguments, render all README figures.
# For a scoped change, pass an output directory and the affected handbook IDs.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1L]] else "man/figures/readme"
requested <- if (length(args) > 1L) args[-1L] else character()

# Use the same recipes, dimensions and device-time Fusion layout as the handbook.
figures <- c(
  "start-comparison" = "readme-first-plot",
  "case-chord" = "showcasechord",
  "case-collinear" = "showcasecollinear",
  "case-radial" = "flagradial",
  "case-sankey" = "flagsankey",
  "map-duet" = "completeduet",
  "case-circular-rings" = "flagrings",
  "case-dotplot" = "flagdotplot",
  "case-grid" = "flaggrid",
  "case-fusion" = "flagfusion"
)
if (length(requested)) {
  unknown <- setdiff(requested, names(figures))
  if (length(unknown)) stop("Unknown README figure IDs: ", paste(unknown, collapse = ", "))
  figures <- figures[unique(requested)]
}
dir.create(output, recursive = TRUE, showWarnings = FALSE)
rendered <- tempfile("readme-handbook-")
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla",
  "tools/website/draw-handbook.R", ".", shQuote(rendered), names(figures)))
if (status != 0L) stop("Could not render the README handbook figures")
copied <- file.copy(file.path(rendered, paste0(names(figures), ".png")),
  file.path(output, paste0(figures, ".png")), overwrite = TRUE)
if (!all(copied)) stop("Could not copy README figures: ", paste(names(figures)[!copied], collapse = ", "))
