#' Arrange the rows and columns of an existing sequence alignment
#'
#' Each aligned letter or gap occupies one column. The default makes one
#' column as wide as one row is tall. Wrap long rows into successive blocks
#' of columns with `line_width`. All alignment layers share the same origin
#' and row order, including layers that show only a subset of letters.
#' The horizontal axis labels the first and last visible columns and selects
#' intermediate columns according to the span. Wrapped blocks share an axis
#' counting from 1. Set breaks on the x scale to choose the ticks yourself.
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
    kinds <- unique(unlist(lapply(data, "[[", ".alignment_summary"), use.names = FALSE))
    rows <- Filter(function(d) all(c("col", "accver") %in% names(d)) && nrow(d), data)
    if (!length(rows)) {
      if (!is.null(self$line_width)) ggchord_stop("coord_alignment(): wrapping needs col and accver")
      return(list())
    }
    columns <- unlist(lapply(rows, "[[", "col"), use.names = FALSE)
    if (is.null(self$line_width) && !length(kinds)) return(list(columns = sort(unique(columns))))
    ids <- unlist(lapply(rows, function(d) as.character(d$accver)), use.names = FALSE)
    summaries <- setNames(tail(make.unique(c(unique(ids), kinds)), length(kinds)), kinds)
    bars <- unname(summaries[intersect("Conservation", kinds)])
    consensus <- unname(summaries[intersect("Consensus", kinds)])
    if (is.null(self$line_width)) {
      # An added summary should preserve the user's discrete sequence order.
      factor_ids <- unique(unlist(lapply(rows, function(d) levels(d$accver)), use.names = FALSE))
      displayed <- c(intersect(factor_ids, ids), setdiff(sort(unique(ids)), factor_ids))
      return(list(summaries = summaries, row_levels = c(consensus, displayed, bars), columns = sort(unique(columns))))
    }
    cols <- unique(columns)
    if (length(bars)) {
      columns <- c(cols, columns)
      ids <- c(rep(bars, length(cols)), ids)
    }
    if (length(consensus)) {
      columns <- c(columns, cols)
      ids <- c(ids, rep(consensus, length(cols)))
    }
    grid <- ggchord_residue_wrap(columns, ids, self$line_width)
    list(origin = min(columns), last = max(columns), width = self$line_width,
      row_levels = levels(grid$row), summaries = summaries, columns = sort(unique(grid$column)))
  },
  setup_panel_params = function(self, scale_x, scale_y, params = list()) {
    x_view <- scale_x
    if (!is.null(params$columns) && is_waiver(scale_x$breaks)) {
      x_view <- ggproto(NULL, scale_x)
      columns <- params$columns
      x_view$breaks <- function(limits, n = NULL) {
        visible <- columns[columns >= min(limits) & columns <= max(limits)]
        ggchord_alignment_breaks(visible, n)
      }
    }
    ggproto_parent(ggplot2::CoordCartesian, self)$setup_panel_params(x_view, scale_y, params)
  },
  setup_data = function(data, params) {
    if (is.null(params$row_levels)) return(data)
    lapply(data, function(d) {
      if (all(c("col", "accver") %in% names(d))) {
        ids <- if (".alignment_summary" %in% names(d)) unname(params$summaries[d$.alignment_summary]) else d$accver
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

# Positions may skip columns, for example when a source ruler omits gaps.
ggchord_alignment_breaks <- function(columns, n = NULL) {
  if (length(columns) <= max(1L, n %||% 7L)) return(columns)
  ends <- range(columns)
  if (!is.null(n) && n <= 2) return(unique(ends))
  targets <- pretty(ends, n = n %||% 5L)
  near_end <- diff(targets)[1L] / 2
  inner <- targets[targets > ends[1L] & targets < ends[2L]]
  ticks <- vapply(inner, function(x) columns[which.min(abs(columns - x))], numeric(1))
  sort(unique(c(ends, ticks[ticks >= ends[1L] + near_end & ticks <= ends[2L] - near_end])))
}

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
