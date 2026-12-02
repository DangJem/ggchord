# Rscript --vanilla compare.R RESULTS MANIFEST REPORT_DIRECTORY [CASE]
# RESULTS has baseline/{case} and optimized/{case} from render.R. It can also
# include previous/readme when comparing the fit history of three versions.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
results <- args[1L]
manifest <- jsonlite::read_json(args[2L])
report <- args[3L]
dir.create(report, recursive = TRUE, showWarnings = FALSE)
slugs <- c("readme", vapply(manifest, `[[`, "", "slug"))
artifact <- function(version, case, suffix) {
  file.path(results, version, paste0(case, suffix))
}
layout <- function(version, case) readRDS(artifact(version, case, ".rds"))
stages <- function(version, case) read.csv(artifact(version, case, "-time.csv"))

dense_trace <- function(version) {
  fit <- read.csv(artifact(version, "readme", "-fit.csv"))
  acc <- layout(version, "readme")$render_context$refinement_acceleration
  ordinary <- !fit$trial
  stopifnot(identical(fit$input[ordinary], c(NA_real_, head(fit$output[ordinary], -1L))))
  fit$relative_error <- abs(fit$output / fit$input - 1)
  if (any(fit$trial)) {
    stopifnot(isTRUE(all.equal(fit$relative_error[fit$trial],
      as.numeric(acc$measured_relative), tolerance = 1e-10)))
  }
  fit$version <- version
  fit[c("version", setdiff(names(fit), "version"))]
}
pair <- c("baseline", "optimized")
versions <- c(if (file.exists(artifact("previous", "readme", "-fit.csv"))) "previous", pair)

compare_case <- function(case) {
  before <- layout("baseline", case)
  after <- layout("optimized", case)
  times <- lapply(pair, stages, case = case)
  pngs <- vapply(pair, artifact, "", case = case, suffix = ".png")
  hashes <- vapply(pngs, digest::digest, "", algo = "sha256", file = TRUE)
  same_pixels <- identical(unname(hashes[1L]), unname(hashes[2L])) ||
    identical(png::readPNG(pngs[1L], native = TRUE), png::readPNG(pngs[2L], native = TRUE))
  fields <- c("annotation_positions", "body_positions", "layer_geometry",
    "backbone_bounds", "axis_geometry", "restriction_sites")
  present <- function(x) all(fields %in% names(x))
  stopifnot(present(before), present(after))
  geometry <- vapply(fields, function(field) identical(before[[field]], after[[field]]), FALSE)
  bc <- before$render_context
  ac <- after$render_context
  data.frame(slug = case, baseline_seconds = times[[1L]]$seconds,
    optimized_seconds = times[[2L]]$seconds,
    baseline_passes = times[[1L]]$passes, optimized_passes = times[[2L]]$passes,
    labels = nrow(after$annotation_positions),
    converged = isTRUE(ac$converged) && isTRUE(bc$converged),
    panel_equal = identical(ac$panel_mm, bc$panel_mm) &&
      identical(ac$units_per_mm, bc$units_per_mm),
    as.list(geometry), baseline_sha256 = unname(hashes[1L]),
    optimized_sha256 = unname(hashes[2L]), pixels_equal = same_pixels)
}
if (length(args) == 4L) {
  stopifnot(args[4L] %in% slugs)
  row <- compare_case(args[4L])
  write.csv(row, file.path(report, paste0(args[4L], "-check.csv")), row.names = FALSE)
  stopifnot(all(row[vapply(row, is.logical, FALSE)]))
  quit(status = 0L)
}
trace <- do.call(rbind, lapply(versions, dense_trace))
write.csv(trace, file.path(report, "dense-fit.csv"), row.names = FALSE)
comparison <- do.call(rbind, lapply(slugs, compare_case))
write.csv(comparison, file.path(report, "comparison.csv"), row.names = FALSE)
timings <- lapply(versions, function(version) {
  cases <- if (identical(version, "previous")) "readme" else slugs
  rows <- do.call(rbind, lapply(cases, stages, version = version))
  data.frame(version, rows)
})
write.csv(do.call(rbind, timings), file.path(report, "timings.csv"), row.names = FALSE)
print(comparison[c("slug", "baseline_seconds", "optimized_seconds", "pixels_equal")],
  row.names = FALSE)
checks <- vapply(comparison, is.logical, FALSE)
stopifnot(all(comparison[checks]))
