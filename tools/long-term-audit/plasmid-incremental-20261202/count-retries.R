# Rscript --vanilla count-retries.R PACKAGE_SOURCE CSV EXPECTED_PNG
# A separate instrumented replay of the README example, outside timing runs.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
pkg <- normalizePath(args[1L])
suppressPackageStartupMessages({
  pkgload::load_all(pkg, quiet = TRUE, helpers = FALSE, export_all = FALSE)
  library(ggplot2)
})
recipe <- new.env()
sys.source(file.path(pkg, "inst/examples/plasmid-map.R"), recipe)
ns <- asNamespace("ggchord")
state <- new.env(parent = emptyenv())
state$rows <- list()
state$scale <- -1L

# Each device input has its own cache. The first plan at that scale starts
# without a predecessor; later plans are real trial widenings.
geometry <- get("ggchord_geometry_with_body_plan", ns)
utils::assignInNamespace("ggchord_geometry_with_body_plan",
  function(plot, plan, geometry_cache, gap_cache = NULL) {
    if (is.null(gap_cache) || !identical(state$cache, gap_cache)) {
      state$scale <- state$scale + 1L
      state$trial <- 0L
      state$cache <- gap_cache
    } else {
      state$trial <- state$trial + 1L
    }
    state$reuse <- 0L
    state$consulted <- 0L
    state$picks <- 0L
    # Retain the identities of cache entries present before this plan. A
    # later lookup can also hit an entry filled by an earlier phase of the
    # current plan, which is useful but distinct from a cross-plan hit.
    old_picks <- gap_cache$picks
    old_sectors <- gap_cache$sectors
    state$old_picks <- vapply(old_picks, rlang::obj_address, "")
    state$old_words <- unlist(lapply(old_sectors, function(s)
      vapply(s$words, rlang::obj_address, "")), use.names = FALSE)
    state$prior_pick_hits <- state$prior_inner_hits <- 0L
    count <- function(key) if (is.null(gap_cache[[key]])) 0L else gap_cache[[key]]
    before <- c(reused = count("inner_reused"), evaluated = count("inner_evaluated"))
    layout <- geometry(plot, plan, geometry_cache, gap_cache)
    after <- c(reused = count("inner_reused"), evaluated = count("inner_evaluated"))
    bodies <- layout$body_positions
    offsets <- unique(bodies$normal_offset_mm[bodies$resolved_position == "plasmid_inside"])
    state$rows[[length(state$rows) + 1L]] <- data.frame(device_pass = state$scale,
      gap_trial = state$trial, lane_centers_mm = paste(round(sort(offsets), 4), collapse = "/"),
      greedy_reuse_attempts = state$consulted, greedy_reused = state$reuse,
      greedy_hits_from_prior_plan = state$prior_pick_hits,
      pick_calls_all_stages = state$picks, inner_slots_reused = after[1L] - before[1L],
      inner_hits_from_prior_plan = state$prior_inner_hits,
      inner_slots_evaluated = after[2L] - before[2L])
    layout
  }, ns)
choose <- get("ggchord_label_pick", ns)
utils::assignInNamespace("ggchord_label_pick", function(...) {
  state$picks <- state$picks + 1L
  choose(...)
}, ns)
reuse <- get("ggchord_label_reuse_pick", ns)
utils::assignInNamespace("ggchord_label_reuse_pick", function(request, layout, resources, occupied, entry) {
  state$consulted <- state$consulted + 1L
  answer <- reuse(request, layout, resources, occupied, entry)
  if (!is.null(answer)) {
    state$reuse <- state$reuse + 1L
    if (rlang::obj_address(entry) %in% state$old_picks)
      state$prior_pick_hits <- state$prior_pick_hits + 1L
  }
  answer
}, ns)
inner <- get("ggchord_inner_trial_matches", ns)
utils::assignInNamespace("ggchord_inner_trial_matches", function(memo, ...) {
  matched <- inner(memo, ...)
  if (!is.null(memo) && rlang::obj_address(memo) %in% state$old_words)
    state$prior_inner_hits <- state$prior_inner_hits + sum(!is.na(matched))
  matched
}, ns)

ragg::agg_png(tempfile(fileext = ".png"), 4, 3, units = "in", res = 110)
print(ggplot(data.frame(x = 1, y = 1, label = "A"), aes(x, y, label = label)) + geom_text())
invisible(dev.off())
ref <- flagship_circular_example$dense
clock <- function() unname(proc.time()[["elapsed"]])
start <- clock()
p <- recipe$draw_plasmid_map(ref$seq_data, ref$features, ref$sites, ref$primers,
  outside_features = character(), feature_linewidth = .18)
png <- tempfile(fileext = ".png")
ragg::agg_png(png, 16.5, 8, units = "in", res = 144, background = "#FFFCF5")
g <- ggplot_gtable(ggplot_build(p))
built <- clock()
grid::grid.newpage()
grid::grid.draw(g)
drawn <- clock()
invisible(dev.off())
closed <- clock()
sha256 <- function(file) digest::digest(file, algo = "sha256", file = TRUE)
stopifnot(identical(sha256(png), sha256(args[3L])))
write.csv(do.call(rbind, state$rows), args[2L], row.names = FALSE)
print(c(build_table_seconds = built - start, grid_draw_seconds = drawn - built,
  png_close_seconds = closed - drawn))
