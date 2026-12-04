# From the repository root:
# Rscript --vanilla tools/profile-showcase-render.R OUTPUT [timing|profile|geometry|paired] [case ...]
# With GGCHORD_PROFILE_BASELINE set to a commit hash, paired compares its
# optimised helpers with the current ones on the same functional version.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply an output directory")
output <- args[1L]
mode <- if (length(args) >= 2L) match.arg(args[2L], c("timing", "profile", "geometry", "paired")) else "timing"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
  library(ggplot2)
})

specs <- jsonlite::read_json("website/handbook-examples.json")
views <- c("base", "dotplot", "chord", "collinear", "radial", "sankey", "fusion", "puc19", "circular")
cases <- if (length(args) > 2L) args[-(1:2)] else views
stopifnot(all(cases %in% views), !anyDuplicated(cases))
sizes <- lapply(setNames(views, views), function(view) specs[[paste0("case-", view)]])
sizes$base <- list(width = 8, height = 5, dpi = 144, background = "white")
sizes$puc19 <- list(width = 10, height = 8, dpi = 110, background = "#FFFCF5")
sizes$circular <- list(width = 16.5, height = 8, dpi = 144, background = "#FFFCF5")

# This optional comparison loads only the earlier plotting helpers, leaving
# simultaneous changes to public calls, recipes and data identical in both runs.
baseline <- Sys.getenv("GGCHORD_PROFILE_BASELINE")
if (nzchar(baseline)) {
  if (!grepl("^[[:xdigit:]]{7,40}$", baseline)) stop("Supply a commit hash")
  ns <- asNamespace("ggchord")
  previous <- new.env(parent = ns)
  files <- c("annotation-candidates", "annotation-inner-layout", "helpers-label-boxes")
  for (name in files) {
    code <- system2("git", c("show", paste0(baseline, ":R/", name, ".R")), stdout = TRUE)
    stopifnot(is.null(attr(code, "status")))
    eval(parse(text = code), previous)
  }
  optimised <- c("ggchord_boxes_overlap_any", "ggchord_oriented_box_overlaps",
    "ggchord_label_candidate", "ggchord_label_pick", "ggchord_label_refine_inner",
    "ggchord_label_resolved_geometry")
  current <- mget(optimised, ns, inherits = FALSE)
  old <- mget(optimised, previous, inherits = FALSE)
  for (name in optimised) environment(old[[name]]) <- ns
  select_implementation <- function(version) {
    definitions <- if (version == "baseline") old else current
    for (name in optimised) utils::assignInNamespace(name, definitions[[name]], ns)
  }
  if (mode != "paired") select_implementation("baseline")
} else if (mode == "paired") stop("Set GGCHORD_PROFILE_BASELINE to the earlier commit")

make_plot <- function(case) {
  if (case == "base") return(ggchord(seq_data_example) + geom_seq() + coord_collinear())
  env <- new.env(parent = globalenv())
  if (case %in% c("puc19", "circular")) {
    sys.source("tools/plasmid-catalogue.R", envir = env)
    reference <- if (case == "puc19") flagship_circular_example$references[["pUC19"]] else
      flagship_circular_example$dense
    return(env$draw_reference_map(reference))
  }
  source(file.path("website/examples", paste0("case-", case, ".R")), local = env)$value
}
elapsed <- function() unname(proc.time()[["elapsed"]])
render <- function(case, name, profile = FALSE, snapshot = FALSE, version = "") {
  size <- sizes[[case]]
  png_path <- file.path(output, paste0(name, ".png"))
  ragg::agg_png(png_path, width = size$width, height = size$height, units = "in",
    res = size$dpi, background = size$background)
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device))
  if (profile) {
    profile_path <- file.path(output, paste0(name, ".prof"))
    Rprof(profile_path, interval = .01)
    on.exit(Rprof(NULL), add = TRUE)
  }
  cpu0 <- proc.time()
  t0 <- elapsed()
  plot <- make_plot(case)
  t1 <- elapsed()
  fusion <- inherits(plot, "ggchord_fusion")
  if (fusion) {
    # Fusion measures and draws its component views on the final device.
    t2 <- t3 <- t1
    grid::grid.newpage()
    grid::grid.draw(plot)
    layout <- NULL
  } else {
    built <- ggplot_build(plot)
    t2 <- elapsed()
    table <- ggplot_gtable(built)
    t3 <- elapsed()
    grid::grid.newpage()
    grid::grid.draw(table)
    layout <- attr(table, "ggchord_render_layout")
  }
  grDevices::dev.off(device)
  t4 <- elapsed()
  cpu <- sum((proc.time() - cpu0)[1:2])
  if (profile) {
    Rprof(NULL)
    samples <- summaryRprof(profile_path)
    write.csv(samples$by.total, file.path(output, paste0(name, "-cpu.csv")))
    write.csv(samples$by.self, file.path(output, paste0(name, "-self.csv")))
  }
  if (snapshot && !fusion && !is.null(layout) && is.list(layout) && length(layout$layer_geometry)) saveRDS(layout[intersect(names(layout),
    c("body_positions", "annotation_positions", "layer_geometry"))],
    file.path(output, paste0(version, case, "-geometry.rds")))
  data.frame(case, png = basename(png_path), setup = t1 - t0,
    build = if (fusion) NA_real_ else t2 - t1, gtable = if (fusion) NA_real_ else t3 - t2,
    draw_close = t4 - t3, total = t4 - t0, cpu = cpu, md5 = unname(tools::md5sum(png_path)))
}

if (mode == "geometry") {
  for (case in cases) {
    size <- sizes[[case]]
    value <- export_ggchord_layout(make_plot(case), stages = c("position", "geometry"),
      width = size$width, height = size$height, device = ragg::agg_png, dpi = size$dpi)
    stopifnot(!nrow(value$diagnostics))
    saveRDS(list(position = value$position, geometry = value$geometry[
      c("layers", "panels", "fronts", "paths", "text", "connections", "zoom_regions", "zoom_paths", "residue_cells")]),
      file.path(output, paste0(case, "-export.rds")))
  }
  quit(status = 0L)
}

invisible(render("base", paste0(mode, "-warm")))
results <- list()
rounds <- if (mode %in% c("timing", "paired"))
  as.integer(Sys.getenv("GGCHORD_PROFILE_REPEATS", "3")) else 1L
stopifnot(length(rounds) == 1L, is.finite(rounds), rounds >= 1L)
for (i in seq_len(rounds)) {
  for (case in if (i %% 2L == 0L) rev(cases) else cases) {
    versions <- if (mode != "paired") "" else if (i %% 2L) c("baseline", "current") else
      c("current", "baseline")
    for (version in versions) {
      if (nzchar(version)) select_implementation(version)
      prefix <- if (nzchar(version)) paste0(version, "-") else ""
      name <- paste0(prefix, paste(case, mode, i, sep = "-"))
      row <- render(case, name, mode == "profile", i == 1L, prefix)
      row$version <- version
      row$iteration <- i
      results[[length(results) + 1L]] <- row
      write.csv(do.call(rbind, results), file.path(output, paste0(mode, ".csv")), row.names = FALSE)
      message(sprintf("%s  %.3fs", name, row$total))
    }
    if (mode == "paired" && !identical(results[[length(results) - 1L]]$md5, row$md5))
      stop("Different rendered PNGs for ", case, " in round ", i)
  }
}
