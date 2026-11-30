# Explicit historical reconstruction using an already prepared source snapshot.
root <- Sys.getenv("GGCHORD_BASELINE_SOURCE")
stopifnot(nzchar(root), dir.exists(root))
out <- Sys.getenv("GGCHORD_PLASMID_AUDIT", "tools/long-term-audit/position-plasmids-20261129")
dir.create(file.path(out, "old"), recursive = TRUE, showWarnings = FALSE)
pkgload::load_all(root, quiet = TRUE, export_all = FALSE, helpers = FALSE)
library(ggplot2)
manifest <- jsonlite::read_json(file.path(out, "manifest.json"))
chosen <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(chosen) || all(chosen %in% vapply(manifest, `[[`, "", "id")))

for (case in manifest) {
  if (length(chosen) && !case$id %in% chosen) next
  recipe <- file.path(out, "recipes", if (case$id == "map-tripz") "map-tripz.R" else "case-circular.R")
  result <- new.env(parent = globalenv())
  known <- flagship_circular_example$references[[case$ref]]
  path <- file.path(out, "old", case$slug)
  warnings <- character()
  failure <- NULL
  timings <- list()
  table <- plot <- NULL
  measure <- function(key, expr) {
    start <- proc.time()[["elapsed"]]
    on.exit(timings[[key]] <<- proc.time()[["elapsed"]] - start)
    force(expr)
  }
  tryCatch(withCallingHandlers({
    plot <- measure("construct", {
      expressions <- parse(file = recipe)
      eval(expressions[seq_len(length(expressions) - 2L)], result)
      result$draw_reference_map(known)
    })
    ragg::agg_png(paste0(path, ".png"), width = case$width, height = case$height,
      units = "in", res = case$dpi, background = case$background)
    local({
      on.exit(grDevices::dev.off())
      built <- measure("build", ggplot_build(plot))
      table <<- measure("measure_and_refine", ggplot_gtable(built))
      measure("draw", grid::grid.draw(table))
    })
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) failure <<- conditionMessage(e))
  layout <- attr(table, "ggchord_render_layout")
  if (!is.null(layout)) saveRDS(layout, paste0(path, ".rds"))
  context <- layout$render_context
  element_render_family <- if (is.null(plot)) "" else plot$theme$text@family
  if (!length(element_render_family)) element_render_family <- ""
  font <- systemfonts::match_fonts(element_render_family)
  record <- c(case, list(
    source = "6fdb6abc5091094b7b3075a1cf0f076345c53984",
    source_data_sha256 = "efbe6e803c5cd1a11374778f055ef3d5baef798ce073fd8c2e9d7543fd3c6f05",
    R = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")),
    ragg = as.character(packageVersion("ragg")), theme_family = element_render_family,
    matched_font = font$path, actual_features = nrow(known$features),
    actual_sites = nrow(known$sites), actual_primers = nrow(known$primers),
    panel_mm = as.list(context$panel_mm), converged = context$converged,
    refinement_passes = context$refinement_passes, warnings = warnings,
    timings = timings, failure = failure))
  jsonlite::write_json(record, paste0(path, ".json"), pretty = TRUE, auto_unbox = TRUE)
  cat(case$id, case$ref, if (!is.null(failure)) paste("FAILED", failure) else
    paste("OK", as.character(context$converged), round(sum(unlist(timings)), 3), "s"), "\n")
}
