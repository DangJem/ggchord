#' Show the most common letter's fraction in each alignment column
#'
#' Add a row of bars above an existing character grid. A full-height bar
#' means every displayed sequence has the same nongap letter in that column.
#' Gaps contribute to the denominator. A column of gaps has height zero.
#' Letters differing only in case count together. Ambiguity characters are
#' counted literally. Supply a complete rectangular alignment or a rectangular
#' window so that missing rows are distinguishable from observed gaps.
#'
#' @param mapping Optional aesthetic mapping. Map `alpha` to
#'   `ggplot2::after_stat(conservation)` to vary bar opacity by fraction.
#' @param data An alignment table, or a data function. By default use the
#'   plot's alignment. Each sequence contributes one observation per column.
#' @param ... Additional styles for [ggplot2::geom_rect()].
#' @param na.rm Whether to omit missing aesthetic values quietly.
#' @param show.legend Whether to include the layer in a legend.
#' @param inherit.aes Whether to inherit plot-level mappings.
#' @param id Optional layer identifier.
#' @return An alignment summary layer for [coord_alignment()]. The statistic
#'   provides `conservation`, the largest nongap letter count divided by the
#'   number of rows. The summary row has no source coordinates.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG", C = "ACTG"), "DNA")
#' ggchord(aln) + geom_alignment() + geom_alignment_conservation()
geom_alignment_conservation <- function(mapping = NULL, data = NULL, ...,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = FALSE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_alignment_summary("Conservation", mapping, data, list(...), na.rm, show.legend, inherit.aes, id)
}

#' Read a consensus letter below every alignment column
#'
#' Unique most-frequent nongap letters are shown in upper case. A tie displays
#' `+`; an all-gap column displays `-`. Ambiguity codes count as written.
#' Each displayed sequence has one vote. The consensus row is a visual
#' summary with no source position. In a wrapped view it follows each block.
#' @inheritParams geom_alignment_conservation
#' @param mapping Optional visual mapping. Use `aes(fill = after_stat(conservation))`
#'   with a separate fill scale if combining continuous and discrete fills.
#' @param ... Named text and tile styles such as `colour`, `fill` and `family`.
#' @return A summary layer for [geom_alignment()] with [coord_alignment()].
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG", C = "ACAG"), "DNA")
#' ggchord(aln) + geom_alignment(reference = "A") + geom_alignment_consensus()
geom_alignment_consensus <- function(mapping = NULL, data = NULL, ...,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = FALSE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_alignment_summary("Consensus", mapping, data, list(...), na.rm, show.legend, inherit.aes, id)
}

ggchord_alignment_summary <- function(kind, mapping, data, styles, na.rm, show.legend, inherit.aes, id) {
  if (inherits(data, "ggchord_alignment")) data <- alignment_cells(data)
  caller <- paste0("geom_alignment_", tolower(kind), "()")
  mapping <- mapping %||% aes()
  defaults <- aes(x = display_col, y = display_row, label = letter, row_id = accver, group = 1)
  for (name in setdiff(names(defaults), names(mapping))) mapping[[name]] <- defaults[[name]]
  params <- c(list(na.rm = na.rm), styles)
  if (kind == "Consensus") params$auto_size <- !"size" %in% c(names(styles), names(mapping))
  geom <- if (kind == "Consensus") GeomAlignmentConsensus else GeomAlignmentConservation
  layer <- ggplot2::layer(mapping = mapping, data = data, geom = geom,
    stat = StatAlignmentSummary, position = "identity", inherit.aes = inherit.aes,
    show.legend = show.legend, params = params)
  name <- ggchord_declared_id(id)
  if (!is.null(name)) layer <- layer_id(layer, name)
  ggproto(NULL, layer,
    layer_data = function(self, plot_data) {
      rows <- ggproto_parent(layer, self)$layer_data(plot_data)
      ggchord_require_columns(rows, c("accver", "col", "letter"), caller)
      rows$.alignment_summary <- rep(kind, nrow(rows))
      rows
    },
    compute_aesthetics = function(self, data, plot) {
      if (!inherits(plot$coordinates, "CoordAlignment"))
        ggchord_stop(caller, ": use coord_alignment()")
      ggproto_parent(layer, self)$compute_aesthetics(data, plot)
    })
}

StatAlignmentSummary <- ggproto("StatAlignmentSummary", ggplot2::Stat,
  required_aes = c("x", "y", "label", "row_id"),
  dropped_aes = c("label", "row_id"),
  compute_group = function(data, scales) {
    if (!nrow(data)) return(data.frame())
    columns <- split(data, interaction(data$x, data$y, drop = TRUE))
    n <- length(unique(data$row_id))
    values <- lapply(columns, function(column) {
      if (anyDuplicated(column$row_id) || nrow(column) != n)
        ggchord_stop("geom_alignment_conservation(): each sequence must have one letter or gap per column")
      letters <- toupper(as.character(column$label))
      freq <- table(letters[!letters %in% c("-", ".")])
      peak <- max(c(0, freq))
      modes <- names(freq)[freq == peak]
      consensus <- if (!length(modes)) "-" else if (length(modes) > 1L) "+" else modes
      data.frame(x = column$x[1L], y = column$y[1L], label = consensus, conservation = peak / n)
    })
    do.call(rbind, unname(values))
  })

GeomAlignmentConservation <- ggproto("GeomAlignmentConservation", ggplot2::GeomRect,
  required_aes = c("x", "y", "conservation"),
  setup_data = function(data, params) {
    data$xmin <- data$x - .42
    data$xmax <- data$x + .42
    data$ymin <- as.numeric(data$y) - .42
    data$ymax <- data$ymin + .84 * data$conservation
    data
  })
