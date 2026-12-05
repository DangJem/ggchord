#' Arrange the rows and columns of an existing sequence alignment
#'
#' Each aligned letter or gap occupies one column. The default makes one
#' column as wide as one row is tall. Wrap long rows into successive blocks
#' of columns with `line_width`. All alignment layers share the same origin
#' and row order, including layers that show only a subset of letters.
#'
#' @param line_width Maximum number of alignment columns per displayed line.
#'   Leave NULL to keep each sequence on a single line.
#' @param ratio Physical height of a row divided by the width of a column.
#'   Use a positive number, or NULL to let the panel fill the available space.
#' @param xlim,ylim Optional display limits along each axis.
#' @param expand Whether to include the scale expansion.
#' @param clip Clip drawing to the panel (`on` or `off`).
#' @return An alignment coordinate system for [geom_alignment()].
#' @export
#' @examples
#' aligned <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(aligned) + geom_alignment() + coord_alignment(line_width = 2)
coord_alignment <- function(line_width = NULL, ratio = 1, xlim = NULL, ylim = NULL,
    expand = TRUE, clip = "on") {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(line_width)) ggchord_label_integer(line_width, "line_width")
  if (!is.null(ratio) && (!is.numeric(ratio) || length(ratio) != 1L ||
      !is.finite(ratio) || ratio <= 0))
    ggchord_stop("coord_alignment(): ratio must be a positive number or NULL")
  base <- ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = expand, clip = clip)
  ggproto(NULL, CoordAlignment, line_width = line_width, ratio = ratio,
    limits = base$limits, expand = base$expand, clip = base$clip)
}

CoordAlignment <- ggproto("CoordAlignment", ggplot2::CoordCartesian,
  setup_params = function(self, data) {
    summary <- any(vapply(data, function(d) ".alignment_summary" %in% names(d), logical(1)))
    if (is.null(self$line_width) && !summary) return(list())
    rows <- Filter(function(d) all(c("col", "accver") %in% names(d)) && nrow(d), data)
    if (!length(rows)) ggchord_stop("coord_alignment(): wrapping needs col and accver")
    columns <- unlist(lapply(rows, "[[", "col"), use.names = FALSE)
    ids <- unlist(lapply(rows, function(d) as.character(d$accver)), use.names = FALSE)
    summary_row <- if (summary) tail(make.unique(c(unique(ids), "Conservation")), 1L)
    if (is.null(self$line_width)) {
      # An added summary should preserve the user's discrete sequence order.
      factor_ids <- unique(unlist(lapply(rows, function(d) levels(d$accver)), use.names = FALSE))
      displayed <- c(intersect(factor_ids, ids), setdiff(sort(unique(ids)), factor_ids))
      return(list(summary_row = summary_row, row_levels = c(displayed, summary_row)))
    }
    if (summary) {
      cols <- unique(columns)
      columns <- c(cols, columns)
      ids <- c(rep(summary_row, length(cols)), ids)
    }
    grid <- ggchord_residue_wrap(columns, ids, self$line_width)
    list(origin = min(columns), last = max(columns), width = self$line_width,
      row_levels = levels(grid$row), summary_row = summary_row)
  },
  setup_data = function(data, params) {
    if (is.null(params$row_levels)) return(data)
    lapply(data, function(d) {
      if (all(c("col", "accver") %in% names(d))) {
        ids <- if (".alignment_summary" %in% names(d)) rep(params$summary_row, nrow(d)) else d$accver
        if (is.null(params$width)) {
          d$display_col <- d$col
          d$display_row <- factor(ids, levels = params$row_levels)
        } else {
          display <- ggchord_residue_wrap(d$col, ids, params$width, params$origin, params$last, params$row_levels)
          d$display_col <- display$column
          d$display_row <- display$row
        }
      }
      d
    })
  }
)

# Redirect only positional mappings for an ordinary annotation overlay.
# Its label, colour or grouping may still refer to the original col or accver.
ggchord_alignment_mappings <- function(mapping) {
  for (axis in intersect(c("x", "y", "xend", "yend"), names(mapping))) {
    name <- if (axis %in% c("x", "xend")) "col" else "accver"
    if (identical(ggchord_legend_variable(mapping[[axis]], name), name))
      mapping[[axis]] <- new_quosure(sym(if (name == "col") "display_col" else "display_row"), emptyenv())
  }
  mapping
}
