#' Preview a plot using explicit device dimensions
#' @inheritParams export_ggchord_layout
#' @param plot A ggchord plot, Fusion or registered character plot.
#' @return Invisibly, the plot, measurement metadata and diagnostics.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' p_basic <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_collinear()
#'
#' view_ggchord(p_basic, width = 180, height = 100, units = "mm")
view_ggchord <- function(plot, width = 8, height = 6, units = "in",
    device = "png", dpi = 150) {

  caller <- "view_ggchord()"
  measured <- inherits(plot, "ggchord_measured_layout")
  if (!measured) ggchord_output_plot(plot, caller)
  request <- if (measured && missing(width) && missing(height)) {
    ggchord_output_request(NULL, NULL, units, if (missing(device)) NULL else device,
      if (missing(dpi)) plot$request$dpi else dpi, caller)
  } else ggchord_output_request(width, height, units, device, dpi, caller)
  if (measured) request <- ggchord_check_measured_request(plot, request,
    !missing(device), !missing(dpi), caller)
  if (is.null(request$size) || is.null(request$device))
    ggchord_stop(caller, ": specify a width, height and preview device")
  shown <- interactive()
  warnings <- character()
  preview <- withCallingHandlers(ggchord_with_output_device(request, function() {
    if (shown) grDevices::dev.control(displaylist = "enable")
    if (measured) {
      if (is.null(plot$result$render_grob)) ggchord_stop("Measured layout has no drawable result")
      grid.draw(plot$result$render_grob)
      issues <- plot$issues
    } else {
      result <- ggchord_output_build_geometry(ggchord_query_clone(plot))
      issues <- ggchord_diagnose_built(result, request$size * 25.4)
    }
    list(issues = issues,
      recording = if (shown) grDevices::recordPlot())
  }), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (!is.null(preview$recording)) grDevices::replayPlot(preview$recording)
  measurement <- ggchord_output_measurement(request, TRUE,
    actual = attr(preview, "measurement_device"))
  warning_rows <- lapply(unique(warnings), function(message)
    ggchord_output_issue("warning", "plot_warning", message))
  issues <- ggchord_rbind_fill(c(list(preview$issues), warning_rows))
  invisible(list(plot = plot, measurement = measurement,
    diagnostics = structure(list(issues = issues, measurement = measurement),
      class = "ggchord_diagnostics")))
}
