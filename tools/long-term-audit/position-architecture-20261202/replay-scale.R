# Rscript --vanilla tools/long-term-audit/position-architecture-20261202/replay-scale.R BASELINE_STEM OUTPUT_PNG
# Run from the repository root. BASELINE_STEM refers to readme.rds and readme.png
# from the plasmid-fit render.R recipe. This probe deliberately supplies the
# answer from that render, then independently measures and compares the result.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
reference <- readRDS(paste0(args[1L], ".rds"))
baseline_png <- normalizePath(paste0(args[1L], ".png"))
stopifnot(baseline_png != normalizePath(args[2L], mustWork = FALSE),
  isTRUE(reference$render_context$converged))
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
  library(ggplot2)
})
recipe <- new.env()
sys.source("inst/examples/plasmid-map.R", recipe)
ns <- asNamespace("ggchord")
case <- flagship_circular_example$dense
ragg::agg_png(tempfile(fileext = ".png"), 4, 3, units = "in", res = 110)
print(ggplot(data.frame(x = 1, y = 1, label = "A"), aes(x, y, label = label)) + geom_text())
invisible(dev.off())
context <- reference$render_context
# The baseline's last fit kept the measured viewport after residual sign changes.
context$contain_panel <- TRUE
invisible(gc())
start <- proc.time()[["elapsed"]]
p <- recipe$draw_plasmid_map(case$seq_data, case$features, case$sites, case$primers,
  outside_features = character(), feature_linewidth = .18)
stopifnot(!identical(p$ggchord$layout_policy$mode, "adaptive"))
ragg::agg_png(args[2L], 16.5, 8, units = "in", res = 144, background = "#FFFCF5")
built <- ns$ggchord_with_render_context(context, ggplot_build(p))
table <- ns$ggchord_with_render_context(context, ns$ggchord_base_gtable(built))
measured <- ns$ggchord_panel_context(table, built)
grid::grid.newpage()
grid::grid.draw(table)
invisible(dev.off())
elapsed <- proc.time()[["elapsed"]] - start
layout <- built$plot$ggchord$ref$layout
fields <- c("annotation_positions", "body_positions", "layer_geometry", "axis_geometry")
stopifnot(all(fields %in% intersect(names(layout), names(reference))))
same_fields <- vapply(fields, function(name) identical(layout[[name]], reference[[name]]), logical(1))
same_scale <- identical(measured$units_per_mm, reference$render_context$units_per_mm)
png_hash <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
same_png <- identical(png_hash(args[2L]), png_hash(baseline_png))
print(data.frame(seconds = elapsed, labels = nrow(layout$annotation_positions),
  measured_scale_equal = same_scale, png_equal = same_png, as.list(same_fields)))
stopifnot(same_scale, same_png, all(same_fields))
