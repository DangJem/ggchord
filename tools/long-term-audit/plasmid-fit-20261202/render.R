# Rscript --vanilla render.R PACKAGE_SOURCE OUTPUT MANIFEST SLUG [--handbook]
# Each invocation renders one case, in a fresh R process with no profiler.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L || (length(args) == 5L && args[5L] == "--handbook"))
handbook <- length(args) == 5L
pkg <- normalizePath(args[1])
out <- args[2]
cases <- jsonlite::read_json(args[3])
slug <- args[4]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
setwd(pkg)
suppressPackageStartupMessages({
  pkgload::load_all(pkg, quiet = TRUE, helpers = FALSE, export_all = FALSE)
  library(ggplot2)
})
recipe <- new.env()
sys.source("inst/examples/plasmid-map.R", recipe)
dense <- identical(slug, "readme")
case <- if (dense) list(width = 16.5, height = 8, dpi = 144, background = "#FFFCF5") else
  Filter(function(x) identical(x$slug, slug), cases)[[1L]]
ref <- if (dense) flagship_circular_example$dense else flagship_circular_example$references[[case$ref]]
make_plot <- function() {
  if (handbook && !dense) {
    plan <- system2("python3", c("-m", "tools.website.handbook", case$id, "--plan"), stdout = TRUE)
    lesson <- new.env(parent = .GlobalEnv)
    plan <- jsonlite::fromJSON(paste(plan, collapse = "\n"), simplifyVector = FALSE)
    for (step in plan$steps) {
      eval(parse(text = step$chunk), envir = lesson)
      eval(parse(text = step$expression), envir = lesson)
    }
    final <- parse(text = plan$final)
    for (chunk in head(final, -1L)) eval(chunk, envir = lesson)
    preview <- final[[length(final)]]
    stopifnot(identical(preview[[1L]], as.name("view_ggchord")),
      preview$width == case$width, preview$height == case$height, preview$dpi == case$dpi)
    # Export this plot once on the same physical device as the published preview.
    return(eval(preview[[2L]], envir = lesson))
  }
  outside <- if (!dense && identical(case$ref, "pTRIPZ"))
    ref$features$feature_id[ref$features$label == "tet operator"] else character()
  p <- recipe$draw_plasmid_map(ref$seq_data, ref$features, ref$sites, ref$primers,
    outside_features = outside, feature_linewidth = .18)
  if (!dense) p <- suppressMessages(p + layout_annotations(scenario = "plasmid", on_failure = "warn"))
  p
}
# Prewarm the graphics stack and fonts with the same non-plasmid plot.
ragg::agg_png(tempfile(fileext = ".png"), 4, 3, units = "in", res = 110)
print(ggplot(data.frame(x = 1, y = 1, label = "A"), aes(x, y, label = label)) + geom_text())
invisible(dev.off())

ns <- asNamespace("ggchord")
probe <- new.env(parent = emptyenv())
stages <- c("ggchord_geometry_with_body_plan", "ggchord_solve_domain_labels",
  "ggchord_retry_plasmid_gaps", "ggchord_label_refine_inner", "ggchord_label_clear_inner_routes")
probe$calls <- setNames(integer(length(stages)), stages)
probe$times <- setNames(numeric(length(stages)), stages)
probe$rows <- list()
probe$accepted <- NULL
probe$last_calls <- probe$calls
probe$last_times <- probe$times
for (stage in stages) {
  f <- get(stage, ns)
  body(f) <- substitute({
    pr <- PROBE
    pr$calls[[NAME]] <- pr$calls[[NAME]] + 1L
    stage_start <- proc.time()[["elapsed"]]
    on.exit(pr$times[[NAME]] <- pr$times[[NAME]] + (proc.time()[["elapsed"]] - stage_start), add = TRUE)
    ORIGINAL
  }, list(PROBE = probe, NAME = stage, ORIGINAL = body(f)))
  utils::assignInNamespace(stage, f, ns)
}
panel <- get("ggchord_panel_context", ns)
utils::assignInNamespace("ggchord_panel_context", function(table, built) {
  measured <- panel(table, built)
  l <- built$plot$ggchord$ref$layout
  pos <- l$annotation_positions
  ids <- order(pos$PANEL, pos$request_id)
  state <- pos[ids, c("PANEL", "request_id", "selected_region", "renderer","fit_applied","status"),
    drop = FALSE]
  trial <- identical(as.character(substitute(built)), "trial_built")
  differences <- if (is.null(probe$accepted)) NA_integer_ else
    sum(vapply(seq_len(nrow(state)), function(i)
      !identical(state[i, , drop = FALSE], probe$accepted[i, , drop = FALSE]), logical(1)))
  if (!trial) probe$accepted <- state
  pc <- probe$calls
  pt <- probe$times
  i <- length(probe$rows) + 1L
  probe$rows[[i]] <- data.frame(pass = i - 1L, trial = trial,
    input = NA_real_,
    output = max(measured$units_per_mm), changed = differences,
    inside = sum(pos$selected_region == "inside"), outside = sum(pos$selected_region == "outside"),
    ring_radius_mm = l$backbone_bounds$center[1L] / measured$units_per_mm[1L],
    as.list(pc - probe$last_calls), as.list(setNames(pt - probe$last_times,paste0(names(pt),"_s"))))
  probe$last_calls <- pc
  probe$last_times <- pt
  message(slug, " pass ", i - 1L, if (trial) " extrapolation" else "",
    " output ", format(max(measured$units_per_mm)), " changes ", differences)
  measured
}, ns)
invisible(gc())
stem <- file.path(out, slug)
start <- proc.time()
p <- make_plot()
ragg::agg_png(paste0(stem,".png"), case$width, case$height,
  units = "in", res = case$dpi, background = case$background)
table <- ggplot_gtable(ggplot_build(p))
grid::grid.newpage()
grid::grid.draw(table)
invisible(dev.off())
time <- proc.time() - start
l <- attr(table, "ggchord_render_layout")
stopifnot(all(l$annotation_positions$status == "placed"), isTRUE(l$render_context$converged))
saveRDS(l,paste0(stem,".rds"))
fit <- do.call(rbind, probe$rows)
# The first build is unmeasured. Ordinary fits consume the previous ordinary
# measurement. A trial uses its extrapolated proposal and may be discarded.
ordinary <- !fit$trial
fit$input[ordinary] <- c(NA_real_, head(fit$output[ordinary], -1L))
if (any(fit$trial)) {
  fit$input[fit$trial] <- l$render_context$refinement_acceleration$proposed_units_per_mm
}
write.csv(fit, paste0(stem, "-fit.csv"), row.names = FALSE)
result <- data.frame(slug,seconds = unname(time["elapsed"]),cpu = unname(sum(time[1:2])),
  passes=l$render_context$refinement_passes,
  accepted_extrapolation=isTRUE(l$render_context$refinement_acceleration$accepted),
  labels=nrow(l$annotation_positions),as.list(probe$calls),
  as.list(setNames(probe$times,paste0(names(probe$times),"_s"))))
write.csv(result,paste0(stem,"-time.csv"),row.names=FALSE)
print(result)
