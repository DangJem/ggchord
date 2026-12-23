#' Project sequence rows and discrete residue columns
#'
#' Columns of an existing alignment include observed gaps. Ordinary sequences
#' keep their own lengths. Set row order and wrapping with [layout_grid()].
#' Supply the prepared cell table as `data` in [ggchord()].
#' Cut marks follow the edges of the displayed cells. A bound cut label
#' uses the top boundary when known, otherwise the bottom boundary.
#' Sequence and annotation labels follow their visible rows across wrapped
#' blocks. Fixed layouts use the specified offset. Repelled labels stagger
#' vertically within each block.
#' @param ratio Physical row height divided by column width. Set to NULL
#'   to fill the panel without imposing an aspect ratio.
#' @param xlim,ylim Optional visible ranges in projected cell units.
#' @param expand Whether to include a margin around the outer cells.
#' @param clip Clip drawing to the panel (`"on"` or `"off"`).
#' @return A Cartesian coordinate system for [geom_grid()].
#' @export
#' @examples
#' cells <- as_ggchord_grid(c(A = "ACG", B = "ACGT"))
#' ggchord(
#'   cells,
#'   aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
#'       letter = letter, alphabet = alphabet)
#' ) +
#'   geom_seq() +
#'   geom_grid() +
#'   coord_grid(ratio = 1)
coord_grid <- function(ratio = 1, xlim = NULL, ylim = NULL, expand = TRUE, clip = "on") {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(ratio) && (!is.numeric(ratio) || length(ratio) != 1L ||
      !is.finite(ratio) || ratio <= 0))
    ggchord_stop("coord_grid(): ratio must be positive or NULL")
  base <- ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = expand, clip = clip,
    ratio = ratio)
  ggproto("CoordGrid", base, ggchord_grid = TRUE)
}

#' Order and wrap sequence rows
#'
#' @param order Distinct row IDs from top to bottom. Supply a subset to
#'   display only those rows. The default follows the input.
#' @param columns_per_line Maximum number of displayed columns per block. By
#'   default all columns share one block.
#' @param group_by Grouping column or [seq_groups()] declaration.
#' @param group_gap Gap in mm at group boundaries.
#' @param row_gap,block_gap Extra space between rows or blocks, in millimetres
#'   or absolute grid units. The default is zero between rows and 2 mm between blocks.
#' @param repeat_labels Repeat row names in every block.
#' @details Wrapped grids draw a column ruler for each block when the sequence
#'   guide is enabled. The common column title is printed once for the panel.
#' @return A layout declaration for [coord_grid()].
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-GTT", B = "ACTGTA"), "DNA")
#' ggchord(
#'   alignment_cells(aln),
#'   aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
#'       letter = letter, alphabet = alphabet, alignment_id = alignment_id)
#' ) +
#'   geom_grid() +
#'   layout_grid(order = c("B", "A"), columns_per_line = 3, row_gap = 1,
#'               block_gap = 4, repeat_labels = FALSE) +
#'   coord_grid()
layout_grid <- function(order = NULL, columns_per_line = NULL, row_gap = NULL,
    block_gap = NULL, repeat_labels = TRUE, group_by = NULL, group_gap = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(order)) ggchord_id_vector(order, "layout_grid() order")
  if (!is.null(columns_per_line)) ggchord_label_integer(columns_per_line, "columns_per_line")
  if (!is.logical(repeat_labels) || length(repeat_labels) != 1L || is.na(repeat_labels))
    ggchord_stop("layout_grid(): repeat_labels must be TRUE or FALSE")
  gap <- function(x, field) {
    value <- ggchord_physical_mm(x, field, nonnegative = TRUE)
    if (length(value) != 1L || !is.numeric(value)) ggchord_stop(field, " must be a single distance")
    value
  }
  structure(list(order = order, columns_per_line = columns_per_line, group_by = group_by,
    group_gap = ggchord_layout_mm(group_gap, "group_gap"),
    row_gap = gap(row_gap %||% 0, "row_gap"), block_gap = gap(block_gap %||% 2, "block_gap"),
    repeat_labels = repeat_labels), class = "ggchord_grid_layout")
}

#' Map ordered residue columns to grid cells
#'
#' The position domain consists of real, one-based column IDs. Adjacent
#' displayed columns occupy adjacent cells even if their IDs are not consecutive.
#' The original column numbers survive wrapping and source lookups.
#' @param name Column axis title, NULL to omit.
#' @param limits Distinct positive integer column IDs in display order, or
#'   a function of the observed IDs. Omitted columns are outside the view.
#' @param breaks Column IDs to label, a function of the visible IDs or NULL.
#' @param labels Labels matching breaks, or a function of the selected IDs.
#' @param drop Omit unobserved levels from explicit limits.
#' @param guide A [guide_seq_axis()] or `"none"`. Grid columns share an axis,
#'   so it has no individual sequence selector.
#' @return A discrete sequence position scale for [coord_grid()].
#' @export
#' @examples
#' cells <- as_ggchord_grid(c(A = "ACGT", B = "ACG"))
#' ggchord(
#'   cells,
#'   aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
#'       letter = letter, alphabet = alphabet)
#' ) +
#'   geom_grid() +
#'   scale_seq_discrete(name = "Column", limits = c(4, 3, 1),
#'                     breaks = c(4, 1), labels = c("Last", "First"), drop = FALSE,
#'                     guide = guide_seq_axis(angle = 30)) +
#'   coord_grid()
scale_seq_discrete <- function(name = ggplot2::waiver(), limits = NULL, breaks = ggplot2::waiver(), labels = ggplot2::waiver(), drop = FALSE, guide = guide_seq_axis()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.logical(drop) || length(drop) != 1L || is.na(drop))
    ggchord_stop("scale_seq_discrete(): drop must be TRUE or FALSE")
  if (identical(guide, "none") || inherits(guide, "GuideNone")) guide <- guide_seq_axis(character())
  if (!inherits(guide, "ggchord_seq_axis") || length(guide$sequences) ||
      identical(guide$placement, "shared"))
    ggchord_stop("Grid columns share one guide_seq_axis() without sequence selection")
  sc <- ggplot2::discrete_scale("seq_position", palette = seq_len, name = name,
    drop = drop, guide = "none")
  sc$ggchord_grid_scale <- TRUE
  sc$ggchord_axis_guide <- guide
  sc$ggchord_axis_spec <- list(limits = limits, breaks = breaks, labels = labels)
  sc
}

ggchord_grid_domain <- function(cells, layout, scale) {
  if (!isTRUE(scale$ggchord_grid_scale)) ggchord_stop("coord_grid() requires scale_seq_discrete()")
  ids <- unique(as.character(cells$row_id))
  rows <- layout$order %||% ids
  if (!all(rows %in% ids)) ggchord_stop("layout_grid(): unknown row ", setdiff(rows, ids)[1L])
  members <- cells[match(ids, cells$row_id), , drop = FALSE]
  group_by <- layout$group_by
  if (!is.null(group_by)) {
    declaration <- if (inherits(group_by, "ggchord_seq_groups")) group_by else seq_groups(group_by)
    field <- declaration$by
    if (is.character(field) && length(field) == 1L && is.null(names(field))) {
      if (!field %in% names(cells)) ggchord_stop("Unknown Grid grouping column ", field)
      count <- vapply(split(cells[[field]], cells$row_id), function(x) length(unique(x)), integer(1))
      if (any(count > 1L)) ggchord_stop("Group membership varies within Grid row ", names(count)[which(count > 1L)[1L]])
    }
  }
  groups <- ggchord_resolve_groups(group_by, members, members, rows, rep(1, length(rows)), grid = TRUE)
  if (!is.null(groups)) rows <- groups$key
  observed <- sort(unique(cells$column[cells$row_id %in% rows]))
  limits <- scale$ggchord_axis_spec$limits
  if (is.function(limits)) limits <- limits(observed)
  cols <- limits %||% observed
  ggchord_project_integer(cols, "limits", "scale_seq_discrete()")
  if (!length(cols) || anyDuplicated(cols)) ggchord_stop("Grid requires distinct column IDs")
  if (scale$drop) cols <- cols[cols %in% observed]
  if (!length(cols)) ggchord_stop("No observed columns remain in the grid")
  # Explicit factor levels avoid the character sort of a discrete scale.
  trained <- scale$clone()
  trained$train(factor(cols, levels = cols))
  cols <- cols[match(trained$get_limits(), as.character(cols))]
  width <- min(layout$columns_per_line %||% length(cols), length(cols))
  list(rows = rows, registered_rows = ids, columns = cols, width = width, count = ceiling(length(cols) / width),
    scale = trained, layout = layout, groups = groups)
}

ggchord_grid_addresses <- function(domain, ids, columns) {
  index <- match(columns, domain$columns)
  block <- (index - 1L) %/% domain$width + 1L
  first <- (block - 1L) * domain$width + 1L
  last <- pmin(block * domain$width, length(domain$columns))
  instance <- as.character(ids)
  if (domain$count > 1L && length(columns)) instance <- paste0(instance, " [", domain$columns[first],
    "-", domain$columns[last], "]")
  data.frame(block = block, x = index - first + 1L, instance = instance)
}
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
# Its label, colour or grouping may still refer to the original column or row_id.
ggchord_alignment_mappings <- function(mapping) {
  for (axis in intersect(c("x", "y", "xend", "yend"), names(mapping))) {
    name <- if (axis %in% c("x", "xend")) "column" else "row_id"
    if (identical(ggchord_legend_variable(mapping[[axis]], name), name))
      mapping[[axis]] <- new_quosure(sym(if (name == "column") "display_col" else "display_row"), emptyenv())
  }
  mapping
}
