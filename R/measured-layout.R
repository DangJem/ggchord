#' Measure a layout once for several queries
#'
#' Capture the source, statistics, final placement and diagnostics on one
#' target device. Pass the result as the plot to [map_ggchord_position()],
#' [diagnose_ggchord()] or [export_ggchord_layout()] to inspect the same
#' measurement. This also works with individual leaves in a Fusion.
#'
#' @param plot A ggchord plot, Fusion or registered character plot.
#' @param width,height Target device dimensions.
#' @inheritParams export_ggchord_layout
#' @return A measured layout for repeated inspection. It retains the built
#'   data for all layers and panels. Create a new measurement after changing
#'   the plot, its inputs, the font settings or the target device.
#' @export
#' @examples
#' seqs <- data.frame(seq_id = "A", length = 1000)
#' p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   coord_collinear()
#' measured <- measure_ggchord_layout(p, width = 6, height = 4, device = "pdf")
#' diagnose_ggchord(measured)
#' map_ggchord_position(measured, data.frame(source_seq_id = "A", source_position = 100))
#' export_ggchord_layout(measured, stages = "geometry")
measure_ggchord_layout <- function(plot, width, height, units = "in",
    device = NULL, dpi = 300) {

  caller <- "measure_ggchord_layout()"
  ggchord_output_plot(plot, caller)
  request <- ggchord_output_request(width, height, units, device, dpi, caller)
  if (is.null(request$size)) ggchord_stop(caller, ": specify width and height")
  failures <- list()
  record_failure <- function(path, error, layer_id = NULL) {
    failures[[length(failures) + 1L]] <<- list(path = path, layer_id = layer_id,
      message = conditionMessage(error), condition = error)
  }
  stages <- c("source", "mapped", "statistic", "position", "geometry")
  catalogue <- ggchord_output_catalogue(plot, stages, record_failure)
  setup_failures <- failures
  for (entry in catalogue$layers) ggchord_output_capture_source(entry)
  result <- NULL
  issues <- NULL
  warnings <- character()
  actual <- NULL
  failure <- NULL
  withCallingHandlers(tryCatch(ggchord_with_output_device(request, function() {
    actual <<- names(dev.cur())
    result <<- ggchord_output_build_geometry(catalogue$plot, record_failure)
    text_cache <- new.env(parent = emptyenv())
    ggchord_output_attach_geometry(catalogue$layers, result, text_cache)
    issues <<- ggchord_diagnose_built(result, request$size * 25.4, text_cache)
    TRUE
  }), error = function(e) {
    failure <<- conditionMessage(e)
    record_failure(character(), e)
  }), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  measurement <- ggchord_output_measurement(request, !is.null(actual),
    failure = if (is.null(actual)) failure, actual = actual)
  positions <- ggchord_output_positions(result, measurement, failures)
  ggchord_capture_positions(catalogue$layers, positions, result)
  # All device-dependent values are now fixed. Later readers need neither
  # source callbacks nor a drawable copy of the Fusion composition.
  catalogue$layers <- lapply(catalogue$layers, function(entry) {
    entry$source <- NULL
    entry$capture <- as.list(entry$capture, all.names = TRUE)
    entry
  })
  if (!is.null(result$fusion)) result$fusion <- result$fusion["export"]
  structure(list(catalogue = catalogue, result = result, request = request, positions = positions,
    actual = actual, failure = failure, failures = failures, setup_failures = setup_failures,
    issues = issues, warnings = unique(warnings)), class = c("ggchord_measured_layout", "ggchord_layout_snapshot"))
}

#' @export
print.ggchord_measured_layout <- function(x, ...) {
  cat("Measured ggchord layout\n")
  cat(x$request$width, "x", x$request$height, x$request$units,
    "on", x$actual %||% "unavailable device", "\n")
  cat(length(x$catalogue$layers), "layers,", nrow(x$positions), "placements,",
    length(x$failures), "build failures\n")
  invisible(x)
}

# Consumers may repeat the same device arguments or omit them entirely.
ggchord_check_measured_request <- function(x, request, check_device, check_dpi, caller) {
  stored <- x$request
  if ((!is.null(request$size) &&
      !isTRUE(all.equal(request$size, stored$size, tolerance = 1e-12))) ||
      (check_device && !identical(request$device, stored$device)) ||
      (check_dpi && request$dpi != stored$dpi))
    ggchord_stop(caller, ": output conditions differ from the measured layout; ",
      "call measure_ggchord_layout() on the plot with the new conditions")
  stored
}
