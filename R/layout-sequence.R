#' Arrange reference paths and display windows
#'
#' @param order Complete display order of references or instances.
#' @param orientation Display orientation (1 or -1) by reference or instance.
#' @param length_mode Display length allocation mode: `"proportional"` (shared
#'   scale across references), `"equal"` (equal display span per reference), or
#'   `"group"` (shared proportional scale within each `group_by` group and
#'   independent normalization across groups according to layout topology;
#'   requires `group_by`).
#' @param group_by A reference grouping column or [seq_groups()] declaration.
#' @param windows An optional table with instance_id, seq_id, start and end.
#' @param gap Inter-sequence clearance (degrees for [coord_chord()] and
#'   [coord_circular()]; mm or absolute grid units for [coord_collinear()] and
#'   [coord_sankey()]).
#' @param group_gap Extra clearance between sequence groups (degrees for
#'   [coord_chord()] and [coord_spokes()]; mm for [coord_circular()] rings and
#'   [coord_sankey()]).
#' @param segment_gap Clearance in mm between windows sharing one Collinear row.
#' @param interval_scale Optional data frame with `start`, `end`, `scale` (and
#'   optional `seq_id`) specifying strictly positive piecewise display scaling
#'   rates (`scale < 1` compresses intervals such as long introns; `scale > 1`
#'   expands focal intervals; uncovered subintervals keep `scale = 1`).
#'   Supported on [coord_collinear()].
#' @return A layout declaration to add to a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' windows <- data.frame(seq_id = "A", start = 1, end = 500, window_id = "w1")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   layout_sequences(
#'     order = c("B", "A"), orientation = c(A = 1, B = -1), gap = 8
#'   ) +
#'   coord_collinear(align = "center")
#'
#' w <- data.frame(instance_id = c("A_left", "A_right"),
#'                 seq_id = "A", start = c(1, 501), end = c(500, 1000),
#'                 row_id = "A_split")
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   layout_sequences(windows = w, segment_gap = 3) +
#'   coord_collinear()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_collinear(curvature = c(A = 0.6, B = -0.4))
layout_sequences <- function(order = NULL, orientation = 1, length_mode = "proportional",
    windows = NULL, group_by = NULL, gap = NULL, group_gap = NULL, segment_gap = NULL,
    interval_scale = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(order)) ggchord_id_vector(order, "order")
  length_mode <- ggchord_match_choice(length_mode, c("proportional", "equal", "group"), "length_mode")
  interval_scale <- ggchord_validate_interval_scale(interval_scale)
  if (!is.null(windows)) {
    ggchord_require_columns(windows, c("instance_id", "seq_id", "start", "end"), "layout_sequences(windows)")
    windows <- as.data.frame(windows)
    ggchord_id_vector(windows$instance_id, "windows instance_id")
    if (anyNA(windows$seq_id) || any(!nzchar(windows$seq_id)))
      ggchord_stop("windows must identify a source reference for every instance")
    for (key in c("start", "end")) {
      x <- windows[[key]]
      if (!is.numeric(x) || any(!is.finite(x)))
        ggchord_stop("windows ", key, " must contain finite source positions")
    }
    if (any(windows$start > windows$end)) ggchord_stop("windows start must not exceed end")
    if (!is.null(windows$ring_id) && (!is.character(windows$ring_id) ||
        anyNA(windows$ring_id) || any(!nzchar(trimws(windows$ring_id)))))
      ggchord_stop("windows ring_id must contain nonempty ring identifiers")
  }
  structure(list(order = order, orientation = orientation, length_mode = length_mode,
    windows = windows, group_by = group_by, gap = gap, group_gap = group_gap,
    segment_gap = segment_gap, interval_scale = interval_scale),
    class = "ggchord_sequence_layout")
}

ggchord_id_vector <- function(x, field) {
  if (!is.character(x) || !length(x) || anyNA(x) ||
      any(!nzchar(trimws(x))) || anyDuplicated(x))
    ggchord_stop(field, " must contain distinct nonempty identifiers")
  invisible(x)
}

#' @export
ggplot_add.ggchord_sequence_layout <- function(object, plot, ...) {

  if (!inherits(plot, "ggchord")) ggchord_stop("Add a reference layout to a ggchord plot")
  if (!is.null(plot$ggchord$sequence_layout) || !is.null(plot$ggchord$matrix_layout))
    message("A reference layout is already present and will be replaced.")
  plot$ggchord$sequence_layout <- plot$ggchord$matrix_layout <- NULL
  field <- if (inherits(object, "ggchord_matrix_layout")) "matrix_layout" else "sequence_layout"
  plot$ggchord[[field]] <- object
  plot
}

#' Arrange the two reference axes and cell topology of a Matrix plot
#'
#' Configure the horizontal (`x`) and vertical (`y`) reference axes of
#' [coord_matrix()]. Each axis uses an independent serial 1D projection
#' supporting `"proportional"`, `"equal"`, or `"group"` length allocation,
#' optional windows/duplicate instances, piecewise `interval_scale`, numeric or
#' physical `grid::unit()` gaps, and per-domain display expansion (`x_expand` /
#' `y_expand`) that never alters source domains, window cropping, or statistics.
#'
#' @param x_order,y_order Reference (or window instance) ID order on each axis.
#' @param x_orientation,y_orientation Display direction (`1` or `-1`) along each axis.
#' @param x_length_mode,y_length_mode Independent serial length allocation mode:
#'   `"proportional"` (layout unit = 1 transformed display unit), `"equal"`
#'   (layout unit = 1 reference cell unit; with `coord_matrix(ratio = 1)`
#'   produces square cells even on non-square matrices), or `"group"` (layout
#'   unit = 1 group unit; requires `x_group_by` / `y_group_by`).
#' @param x_gap,y_gap Nonnegative gaps between adjacent axis instances, in axis
#'   layout units (numeric) or physical lengths via [grid::unit()]. Defaults to
#'   `0` for flush genomic dotplot / Hi-C layouts.
#' @param x_group_by,y_group_by Optional reference grouping column name,
#'   named vector, or group data frame for each axis.
#' @param x_group_gap,y_group_gap Optional gap between adjacent groups (numeric
#'   or [grid::unit()]).
#' @param x_windows,y_windows Optional window table (`instance_id`, `seq_id`,
#'   `start`, `end`) allowing subsetting or repeated reference instances on an axis.
#' @param x_interval_scale,y_interval_scale Optional piecewise scaling table
#'   (`seq_id`, `start`, `end`, `scale`) for each axis.
#' @param x_expand,y_expand Optional per-domain display expansion inside each
#'   reference cell (`0` default; accepts a nonnegative scalar fraction,
#'   [ggplot2::expansion()], or named vector by reference/instance ID).
#'   Overrides `scale_seq_continuous(expand = ...)`, and is orthogonal to outer
#'   panel expansion (`coord_matrix(expand = ...)`).
#' @param y_direction Vertical stacking order of logical rows along the Y axis:
#'   `"bottom_to_top"` (default: logical row 1 at bottom, diagonal bottom-left to
#'   top-right; `region = "lower"` sits upper-left visually) or `"top_to_bottom"`
#'   (logical row 1 at top, diagonal top-left to bottom-right; `region = "lower"`
#'   sits bottom-left visually). Within each cell, `y_orientation = 1` still
#'   increases upward.
#' @param region Logical index matrix region at reference-cell granularity:
#'   `"all"`, `"lower"` (`row > col`), or `"upper"` (`row < col`). Distinct from
#'   intra-domain continuous triangular filtering (e.g. single-reference Hi-C).
#' @param diag Logical index diagonal (`row == col`) inclusion: `"include"`,
#'   `"exclude"`, or `"only"` (cannot combine `"only"` with non-`"all"` `region`).
#' @param cells Optional explicit cell mask overriding `region`/`diag` (cannot
#'   be supplied alongside explicit `region`/`diag`): a logical matrix
#'   (`nrow(y) x ncol(x)`), a `data.frame(x, y)`, or a predicate
#'   `function(x_id, y_id, col, row)` (e.g. `function(x, y, ...) x == y` for
#'   reference entity-identity matching).
#' @param cell_style Optional named list styling matrix cells by logical region
#'   (`"default"`, `"lower"`, `"upper"`, `"diag"`). Each region entry is a list
#'   with optional `fill`, `colour` (or `color`), `linewidth`, and `grid`
#'   (`"none"`, `"x"`, `"y"`, or `"both"`, inheriting gridline aesthetics from
#'   `theme(panel.grid.major)`). Default `NULL` preserves the standard alternating
#'   Matrix cell shading and borders.
#' @param axis_display Reference axis presentation mode: `"default"` (standard
#'   dual primary/secondary numeric + sequence headers), `"outer"` (clean bottom
#'   X and left Y outer reference ticks and reference names, automatically omitting
#'   the reference Y axis on rows occupied solely by a diagonal Track), or `"none"`.
#' @return A Matrix layout declaration.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_segment(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = links
#'   ) +
#'   layout_matrix(x_order = "A", y_order = "B", y_orientation = -1) +
#'   coord_matrix()
layout_matrix <- function(
    x_order = NULL, y_order = NULL,
    x_orientation = 1, y_orientation = 1,
    x_length_mode = c("proportional", "equal", "group"),
    y_length_mode = c("proportional", "equal", "group"),
    x_gap = 0, y_gap = 0,
    x_group_by = NULL, y_group_by = NULL,
    x_group_gap = NULL, y_group_gap = NULL,
    x_windows = NULL, y_windows = NULL,
    x_interval_scale = NULL, y_interval_scale = NULL,
    x_expand = 0, y_expand = 0,
    y_direction = c("bottom_to_top", "top_to_bottom"),
    region = c("all", "lower", "upper"),
    diag = c("include", "exclude", "only"),
    cells = NULL,
    cell_style = NULL,
    axis_display = c("default", "outer", "none")) {

  ggchord_check_argument_names(sys.call(), sys.function())
  region_explicit <- !missing(region)
  diag_explicit <- !missing(diag)
  x_expand_explicit <- !missing(x_expand)
  y_expand_explicit <- !missing(y_expand)
  if (!is.null(x_order)) ggchord_id_vector(x_order, "x_order")
  if (!is.null(y_order)) ggchord_id_vector(y_order, "y_order")
  x_length_mode <- ggchord_match_arg(x_length_mode)
  y_length_mode <- ggchord_match_arg(y_length_mode)
  y_direction <- ggchord_match_arg(y_direction)
  region <- ggchord_match_arg(region)
  diag <- ggchord_match_arg(diag)
  axis_display <- ggchord_match_arg(axis_display)
  if (!is.null(cell_style)) {
    if (!is.list(cell_style) || is.null(names(cell_style)) ||
        any(!names(cell_style) %in% c("default", "lower", "upper", "diag"))) {
      ggchord_stop("layout_matrix(): cell_style must be a named list with keys in 'default', 'lower', 'upper', 'diag'")
    }
    for (nm in names(cell_style)) {
      entry <- cell_style[[nm]]
      if (!is.list(entry)) ggchord_stop("layout_matrix(): cell_style$", nm, " must be a list")
      bad_k <- setdiff(names(entry), c("fill", "colour", "color", "linewidth", "grid"))
      if (length(bad_k))
        ggchord_stop("layout_matrix(): unknown cell_style$", nm, " field: ", bad_k[1L])
      if (!is.null(entry$grid))
        entry$grid <- ggchord_match_choice(entry$grid, c("none", "x", "y", "both"), paste0("cell_style$", nm, "$grid"))
      if (!is.null(entry$color) && is.null(entry$colour)) entry$colour <- entry$color
      cell_style[[nm]] <- entry
    }
  }
  for (g in list(x_gap, y_gap)) {
    if (!grid::is.unit(g) && (!is.numeric(g) || any(!is.finite(g) | g < 0))) {
      ggchord_stop("layout_matrix(): gaps must be nonnegative finite numbers or grid::unit()")
    }
  }
  if (!is.null(cells) && (region_explicit || diag_explicit)) {
    ggchord_stop("layout_matrix(): supply either cells or region/diag, not both")
  }
  if (identical(diag, "only") && region_explicit && !identical(region, "all")) {
    ggchord_stop("layout_matrix(): diag = 'only' cannot be combined with region = '", region, "'")
  }
  structure(list(
    x_order = x_order, y_order = y_order,
    x_orientation = x_orientation, y_orientation = y_orientation,
    x_length_mode = x_length_mode, y_length_mode = y_length_mode,
    x_gap = x_gap, y_gap = y_gap,
    x_group_by = x_group_by, y_group_by = y_group_by,
    x_group_gap = x_group_gap, y_group_gap = y_group_gap,
    x_windows = x_windows, y_windows = y_windows,
    x_interval_scale = x_interval_scale, y_interval_scale = y_interval_scale,
    x_expand = x_expand, y_expand = y_expand,
    x_expand_explicit = x_expand_explicit, y_expand_explicit = y_expand_explicit,
    y_direction = y_direction,
    region = region, diag = diag, cells = cells,
    cell_style = cell_style, axis_display = axis_display,
    region_explicit = region_explicit, diag_explicit = diag_explicit
  ), class = c("ggchord_matrix_layout", "ggchord_sequence_layout"))
}

# Resolve the supported flexible input forms before converting physical units.
ggchord_layout_values <- function(value, source, instance = source, field, default) {
  expand <- function(value, ids, keys, named_only = FALSE) {
    if (is.null(value)) return(rep(NA, length(ids)))
    if (anyNA(value) || (is.list(value) && !is.unit(value)))
      ggchord_stop(field, " must contain finite scalar settings")
    if (is.null(names(value))) {
      if (named_only || !length(value) %in% c(1L, length(ids)))
        ggchord_stop(field, " needs an unnamed scalar, exact-length vector or named settings")
      return(rep_len(value, length(ids)))
    }
    if (anyDuplicated(names(value)) || anyNA(names(value)) || any(!names(value) %in% keys))
      ggchord_stop(field, " has unknown or repeated configuration keys")
    value[match(ids, names(value))]
  }
  if (is.list(value) && !is.unit(value)) {
    if (is.null(names(value)) || anyDuplicated(names(value)) ||
        any(!names(value) %in% c("source", "instance")))
      ggchord_stop(field, " accepts list(source = ..., instance = ...)")
    out <- expand(value$source, source, unique(source), TRUE)
    local <- expand(value$instance, instance, instance, TRUE)
    out[!is.na(local)] <- local[!is.na(local)]
  } else out <- expand(value, source, unique(source))
  out[is.na(out)] <- default
  setNames(out, instance)
}

ggchord_layout_mm <- function(value, field) {
  if (is.unit(value)) {
    value <- setNames(vapply(seq_along(value), function(i)
      ggchord_unit_inches(value[i]) * 25.4, numeric(1)), names(value))
  } else if (is.list(value)) {
    value <- lapply(value, ggchord_layout_mm, field = field)
  }
  if (!is.null(value) && !is.list(value) &&
      (!is.numeric(value) || any(!is.finite(value) | value < 0)))
    ggchord_stop(field, " must use nonnegative mm or absolute grid units")
  value
}

ggchord_configure_layout <- function(plot) {
  ggchord_validate_coord_contract(plot)
  if (isTRUE(plot$ggchord$layout_configured)) return(plot)
  coord <- plot$coordinates
  matrix_coord <- isTRUE(coord$ggchord_matrix)
  layout <- plot$ggchord$sequence_layout
  if (matrix_coord) {
    if (!is.null(layout)) ggchord_stop("Use layout_matrix() with coord_matrix()")
    return(plot)
  }
  if (!is.null(plot$ggchord$matrix_layout)) ggchord_stop("layout_matrix() requires coord_matrix()")
  layout <- layout %||% layout_sequences()
  coordinate_options <- Filter(Negate(is.null), coord$geometry_options)
  for (field in names(coordinate_options))
    layout[[field]] <- coordinate_options[[field]]
  source <- plot$ggchord$data$seq_data
  windows <- layout$windows
  mode <- if (isTRUE(coord$ggchord_radial)) "radial" else
    if (isTRUE(coord$ggchord_sankey)) "sankey" else
    if (isTRUE(coord$ggchord_collinear)) "linear" else
    if (isTRUE(coord$ggchord_circular)) "circular" else "chord"
  supported <- switch(mode, radial = c("inner_radius", "curvature", "group_gap"),
    sankey = c("gap", "group_gap", "column_gap", "curvature"),
    linear = c("gap", "group_gap", "segment_gap", "align", "anchor", "curvature"),
    circular = c("gap", "group_gap", "radius"), chord = c("gap", "group_gap", "radius", "curvature"))
  optional <- c("gap", "group_gap", "segment_gap", "column_gap", "radius",
    "inner_radius", "curvature", "align", "anchor")
  bad <- setdiff(optional[!vapply(layout[optional], is.null, logical(1))], supported)
  if (length(bad)) ggchord_stop("Unsupported layout parameter for ", mode, ": ", bad[1L])
  if (!is.null(layout$segment_gap) && is.null(layout$group_by) && (is.null(windows$row_id) || !anyDuplicated(windows$row_id)))
    ggchord_stop("segment_gap applies to windows sharing a Collinear display row")
  if (mode != "linear" && anyDuplicated(windows$row_id))
    ggchord_stop("Multiple windows in one display row require coord_collinear()")
  if (!mode %in% c("circular", "chord") && !is.null(windows$ring_id))
    ggchord_stop("windows ring_id requires coord_circular() or coord_chord()")
  if (!is.null(windows)) {
    at <- match(windows$seq_id, source$seq_id)
    w_lo <- ggchord_domain_start(windows$seq_id, source)
    w_hi <- ggchord_domain_end(windows$seq_id, source)
    if (anyNA(at) || any(windows$start < w_lo | windows$end > w_hi))
      ggchord_stop("Layout windows must lie within a known complete reference")
  }
  keys <- windows$instance_id %||% source$seq_id
  order <- layout$order %||% sort(keys, method = "radix")
  if (!setequal(order, keys) || length(order) != length(keys))
    ggchord_stop("layout_sequences(order) must list every reference or display instance exactly once")
  if (!is.null(windows)) windows <- windows[match(order, keys), , drop = FALSE]
  ids <- windows$seq_id %||% order
  layout$order <- order
  values <- function(name, default) ggchord_layout_values(layout[[name]], ids, order, name, default)
  layout$orientation <- values("orientation", 1)
  if (!is.null(windows$orientation)) {
    known <- !is.na(windows$orientation)
    layout$orientation[known] <- windows$orientation[known]
  }
  if (any(!layout$orientation %in% c(-1, 1))) ggchord_stop("orientation must be 1 or -1")
  # Group directions multiply the already resolved member directions.
  members <- if (!is.null(windows)) windows else data.frame(instance_id = order, seq_id = ids)
  groups <- ggchord_resolve_groups(layout$group_by, source, members, order, layout$orientation)
  layout$groups <- groups
  if (!is.null(groups)) {
    if (!is.null(windows$row_id) &&
        any(windows$row_id[match(groups$key, windows$instance_id)] != groups$seq_group_id))
      ggchord_stop("windows row_id conflicts with sequence groups")
    old_order <- order
    order <- groups$key
    ids <- groups$seq_id
    layout$order <- order
    layout$orientation <- setNames(groups$orientation, order)
    if (!is.null(windows)) windows <- windows[match(order, windows$instance_id), , drop = FALSE]
    values <- function(name, default) {
      result <- ggchord_layout_values(layout[[name]], members$seq_id, old_order, name, default)
      result[order]
    }
    if (mode == "linear") {
      if (is.null(windows)) windows <- data.frame(instance_id = order, seq_id = ids,
        start = ggchord_domain_start(ids, source),
        end = ggchord_domain_end(ids, source))
      windows$row_id <- groups$seq_group_id
    }
  }
  if (mode %in% c("chord", "circular")) {
    layout$gap <- values("gap", if (mode == "chord") 2 else 0) / 360
    layout$radius <- values("radius", 1)
    if (mode == "chord") {
      group_gap <- ggchord_layout_mm(layout$group_gap, "angular group_gap")
      layout$gap <- ggchord_group_boundary_gap(layout$gap, groups$seq_group_id,
        if (is.null(group_gap)) NULL else group_gap / 360, TRUE)
    }
  }
  if (mode == "circular") {
    if (!is.null(layout$group_gap)) layout$group_gap <- ggchord_layout_mm(layout$group_gap, "group_gap")
    layout <- ggchord_ring_settings(plot, layout, ids, order, windows)
  } else if (length(plot$ggchord$ring_layouts)) ggchord_stop("layout_ring() requires coord_circular()")
  layout$curvature <- values("curvature", if (mode %in% c("chord", "circular")) 1 else 0)
  if (mode %in% c("linear", "sankey")) {
    layout$auto_row_gap <- is.null(layout$gap)
    layout$row_gap <- ggchord_layout_mm(layout$gap, "gap")
    layout$row_gap <- values("row_gap", 6)
    layout$gap <- NULL
  }
  updates <- list()
  if (mode == "radial") {
    inner <- layout$inner_radius %||% .12
    if (!is.numeric(inner) || length(inner) != 1L || !is.finite(inner) || inner < 0 || inner >= 1)
      ggchord_stop("inner_radius must be in [0, 1)")
    updates$radial_inner_radius <- 2 * inner / (1 - inner)
    updates$radial_inner_automatic <- is.null(layout$inner_radius)
  }
  if (mode == "linear") {
    if (!is.null(layout$align)) layout$align <- ggchord_match_choice(layout$align, c("start", "center", "end"), "align")
    updates$collinear_align <- c(start = "left", center = "center", end = "right")[[layout$align %||% "start"]]
    if (!is.null(layout$anchor)) {
      anchor <- layout$anchor
      if (!is.data.frame(anchor)) ggchord_stop("anchor must be a data frame")
      if ("pos" %in% names(anchor) && !"position" %in% names(anchor)) {
        anchor$position <- anchor$pos
        anchor$pos <- NULL
      }
      if ("instance_id" %in% names(anchor)) anchor$seq_id <- anchor$instance_id
      ggchord_validate_collinear_anchor(anchor)
      updates$collinear_anchor <- anchor
    }
    if (!is.null(windows$row_id)) {
      updates$collinear_segments <- data.frame(seq_id = order,
        row_id = windows$row_id, orientation = unname(layout$orientation))
      updates$collinear_segment_gap_mm <- ggchord_layout_mm(layout$segment_gap %||% 2, "segment_gap")
    }
  }
  if (mode == "sankey" && !is.null(layout$column_gap)) {
    gap <- ggchord_layout_mm(layout$column_gap, "column_gap")
    if (length(gap) != 1L || gap <= 0) ggchord_stop("column_gap must be one positive distance")
    updates$sankey_column_gap_mm <- gap
  }
  if (mode == "sankey" && !is.null(groups))
    layout$row_gap <- ggchord_group_boundary_gap(layout$row_gap, groups$seq_group_id,
      ggchord_layout_mm(layout$group_gap, "group_gap"))
  layout$windows <- windows
  plot$coordinates <- ggproto(NULL, coord, !!!updates)
  plot$ggchord$sequence_layout <- layout
  plot$ggchord$layout_configured <- TRUE
  plot
}

ggchord_layout_units_per_mm <- function(axis) {
  measured <- ggchord_render_context()$units_per_mm
  if (length(measured) == 2L && all(is.finite(measured))) return(unname(measured[axis]))
  ggchord_device_units_per_inch(c(0, 2), c(0, 2)) / 25.4
}

ggchord_path_normal_axis <- function(coord) {
  if (!isTRUE(coord$ggchord_collinear) || isTRUE(coord$ggchord_radial)) return(NULL)
  vertical <- if (isTRUE(coord$ggchord_sankey)) identical(coord$sankey_axis, "y") else
    identical(coord$collinear_seq_axis, "vertical")
  if (vertical) "x" else "y"
}

# Use the measured panel after guides and margins. For a fixed aspect ratio,
# measuring the fitted panel would feed the chosen gap back into its own budget.
ggchord_spacing_extent_mm <- function(plot, axis) {
  size <- ggchord_render_context()$panel_mm[axis]
  if (is.null(plot$coordinates$ratio) && length(size) && is.finite(size) && size > 0)
    return(unname(size))
  size <- ggchord_render_dimensions()[axis]
  if (!is.finite(size)) size <- 7 * 25.4
  facets <- plot$ggchord$source_facet_setup$panels
  if (NROW(facets)) size <- size / max(if (axis == 1L) facets$COL else facets$ROW)
  unname(size)
}

# Divide the free span after allowing for the drawn geometry on facing and
# exterior sides. Each gap gets the same pitch so references stay aligned.
ggchord_auto_spacing_mm <- function(plot, axis, gaps, share, maximum, clearance = 0) {
  panel <- ggchord_spacing_extent_mm(plot, axis)
  footprint <- ggchord_render_context()$reference_spacing[[axis]]
  inside <- max(clearance, footprint$inside %||% 0)
  outside <- footprint$outside %||% 0
  gaps <- max(1L, gaps)
  free <- max(0, panel - outside - gaps * inside)
  min(maximum * panel / gaps, inside + share * free / gaps)
}

ggchord_auto_row_gap <- function(plot) {
  ids <- plot$ggchord$sequence_layout$order
  if (isTRUE(plot$coordinates$ggchord_sankey)) {
    axis <- if (identical(plot$coordinates$sankey_axis, "x")) 1L else 2L
    rows <- sum(plot$ggchord$display_instances$side == "left")
    # Most of this axis is needed for the lengths of the stacked sequences.
    gap <- ggchord_auto_spacing_mm(plot, axis, rows - 1L, .065, .30, clearance = 4)
  } else {
    fitted <- ggchord_render_context()$bent_row_gap
    if (!is.null(fitted) && all(ids %in% names(fitted))) return(fitted[ids])
    segments <- plot$coordinates$collinear_segments
    rows <- if (is.null(segments)) length(ids) else
      length(unique(segments$row_id[segments$seq_id %in% ids]))
    axis <- if (identical(plot$coordinates$collinear_seq_axis, "vertical")) 1L else 2L
    share <- .32 + .06 * min(4L, max(0L, rows - 2L))
    gap <- ggchord_auto_spacing_mm(plot, axis, rows - 1L, share, .72)
  }
  setNames(rep(gap, length(ids)), ids)
}

# Measure how far a reference's own polygons, text boxes and leader ends
# extend beyond each end or side of its backbone, in final projected axes.
ggchord_reference_spacing <- function(layout) {
  paths <- layout$seq_arcs
  metric <- ggchord_annotation_metric(layout)
  pieces <- unlist(layout$layer_geometry, recursive = FALSE)
  pieces <- Filter(function(d) NROW(d) && all(c("seq_id", "x", "y") %in% names(d)), pieces)
  lapply(c("x", "y"), function(axis) {
    path <- vapply(paths, function(d) range(d[[axis]]), numeric(2))
    low <- high <- setNames(numeric(length(paths)), names(paths))
    for (d in pieces) {
      columns <- intersect(c(axis, paste0(axis, c("0", "1", "end"))), names(d))
      lower <- c(columns, intersect(paste0("bbox_", axis, "min"), names(d)))
      upper <- c(columns, intersect(paste0("bbox_", axis, "max"), names(d)))
      lo <- do.call(pmin, c(unname(as.list(d[lower])), list(na.rm = TRUE)))
      hi <- do.call(pmax, c(unname(as.list(d[upper])), list(na.rm = TRUE)))
      by_path <- split(seq_len(nrow(d)), as.character(d$seq_id))
      for (id in intersect(names(by_path), names(paths))) {
        at <- by_path[[id]]
        low[id] <- max(low[id], path[1L, id] - lo[at], na.rm = TRUE)
        high[id] <- max(high[id], hi[at] - path[2L, id], na.rm = TRUE)
      }
    }
    # Mirrored paths and multiple windows on one row share the same slot.
    group <- match(path[1L, ], sort(unique(path[1L, ])))
    negative <- as.numeric(tapply(low, group, max))
    positive <- as.numeric(tapply(high, group, max))
    inside <- max(c(0, head(positive, -1L) + tail(negative, -1L)))
    list(inside = unname(inside / metric[axis]),
      outside = unname((negative[1L] + tail(positive, 1L)) / metric[axis]),
      limits = range(path[1L, ] - low, path[2L, ] + high))
  })
}

ggchord_row_gap <- function(plot, layout, seqs) {
  if (!is.null(plot$ggchord$fusion_aligned_row_gaps_mm)) {
    axis <- if (identical(plot$coordinates$collinear_seq_axis, "vertical")) 1L else 2L
    gap <- unname(plot$ggchord$fusion_aligned_row_gaps_mm[seqs])
    return(gap * ggchord_layout_units_per_mm(axis) / 2)
  }
  coord <- plot$coordinates
  if (is.null(layout$row_gap)) return(rep(0, length(seqs)))
  axis <- if (identical(coord$collinear_seq_axis, "vertical")) 1L else 2L
  if (isTRUE(coord$ggchord_sankey)) axis <- if (identical(coord$sankey_axis, "x")) 1L else 2L
  gap <- layout$row_gap[seqs]
  # Parallel Collinear references reserve space for both neighbouring sides.
  if (!isTRUE(coord$ggchord_sankey)) {
    tracks <- Filter(function(layer) identical(layer$ggchord_type, "track"), plot$layers)
    ids <- unique(vapply(tracks, function(layer) layer$ggchord_params$track_id, character(1)))
    reserved <- 0
    for (id in ids) {
      band <- plot$ggchord$track_bands[[id]]
      if (is.null(band)) next
      dimensions <- ggchord_track_band_dimensions(band, seqs, plot)
      reserved <- reserved + dimensions$width$mm + dimensions$gap$mm
    }
    gap <- if (isTRUE(layout$auto_row_gap)) pmax(gap, reserved) else gap + reserved
  }
  gap * ggchord_layout_units_per_mm(axis) / 2
}

# Sequence allocation, references and track geometry.
ggchord_layout_sequence_step <- function(
    axisGap, axisMajLen, axisMinLen, circular, clockwise, geometry_cache, labelOffset, lens, orientation,
    rotation, seq_curvature, seq_gap, seqRadius, seqs, length_mode, ring, ring_settings,
    domain_type = NULL, seq_groups = NULL) {
  n <- length(seqs)

  # ====================================================================
  # Step 1: compute angle allocation
  # ====================================================================
  total_circ <- 2 * pi

  compute_weights <- function(members, mode) {
    if (identical(mode, "equal")) return(rep(1, length(members)))
    if (identical(mode, "group")) {
      if (is.null(seq_groups))
        ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by")
      g <- as.character(seq_groups[seqs[members]])
      if (anyNA(g)) ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by for all displayed sequences")
      ug <- unique(g)
      w <- numeric(length(members))
      for (gid in ug) {
        at_g <- which(g == gid)
        w[at_g] <- lens[members[at_g]] / sum(lens[members[at_g]])
      }
      return(w)
    }
    lens[members]
  }

  groups <- if (is.null(ring)) list(seq_len(n)) else split(seq_len(n), ring)
  starts <- ends <- setNames(numeric(n), seqs)
  for (members in groups) {
    gap <- seq_gap[members]
    available <- 1 - sum(gap)
    if (available <= 0)
      ggchord_stop("Reference gaps must leave drawable space in each ring")
    setting <- if (!is.null(ring_settings)) ring_settings[[ring[members[1L]]]]
    eff_mode <- setting$length_mode %||% length_mode
    weight <- compute_weights(members, eff_mode)
    span <- weight / sum(weight) * total_circ * available
    offsets <- c(0, head(cumsum(span + total_circ * gap), -1L))
    starts[members] <- offsets
    ends[members] <- offsets + span
  }
  if (clockwise) {
    original <- starts
    starts <- -ends
    ends <- -original
  }

  if (length(ring_settings)) for (id in names(ring_settings)) {
    members <- which(ring == id)
    if (!length(members)) next
    setting <- ring_settings[[id]]
    global <- rotation - 90
    offset <- if (!is.null(setting$start_angle)) (setting$start_angle - global) * pi / 180 else 0
    if (!is.null(setting$anchor)) {
      a <- setting$anchor
      key <- a$instance_id %||% a$seq_id
      at <- match(key, seqs)
      min_pos_a <- if (!is.na(at)) ggchord_domain_origin(seqs[at], domain_type) else 1
      if (is.na(at) || !at %in% members || a$pos < min_pos_a || a$pos > lens[at])
        ggchord_stop("Ring anchor must select one visible member and valid position")
      f <- ggchord_project_pos(a$pos, seqs[at], domain_type, "center") / lens[at]
      if (orientation[at] == -1) f <- 1 - f
      current <- starts[at] + f * (ends[at] - starts[at])
      target <- ((a$angle %||% global) - global) * pi / 180
      offset <- target - current
    }
    starts[members] <- starts[members] + offset
    ends[members] <- ends[members] + offset
  }

  # ====================================================================
  # Step 2: convert to radians
  # ====================================================================
  rot_rad <- rotation * pi / 180

  # ====================================================================
  # Step 3: generate reference paths and map_to_curve
  # ====================================================================
  nSeg <- 500
  nRef <- 2000

  # High-resolution reference path for each sequence
  reference_key <- list(
    seqs = seqs, starts = starts, ends = ends,
    radius = seqRadius, curvature = seq_curvature, circular = circular
  )
  if (!is.null(geometry_cache) &&
      identical(geometry_cache$reference_key, reference_key)) {
    seq_refs <- geometry_cache$seq_refs
  } else {
    seq_refs <- lapply(seqs, function(id) {
      path <- generate_curvature_path(
        starts[id], ends[id], seqRadius[id], seq_curvature[id], n_points = nRef
      )
      angles <- seq(starts[id], ends[id], length.out = nRef)
      list(path = path, angles = angles, r0 = seqRadius[id],
        circle = isTRUE(circular) && seq_curvature[id] == 1)
    })
    names(seq_refs) <- seqs
    if (!is.null(geometry_cache)) {
      geometry_cache$reference_key <- reference_key
      geometry_cache$seq_refs <- seq_refs
    }
  }

  gene_track_radius <- function(gene, sid, strand, angle)
    ggchord_arc_feature_radius(gene, sid, strand, angle, seqRadius, seq_refs)

  # ====================================================================
  # Step 4: generate sequence arcs (outer layer)
  # ====================================================================
  seq_arcs <- setNames(lapply(seqs, function(id) {
    path_data <- generate_curvature_path(
      starts[id], ends[id], seqRadius[id], seq_curvature[id], nSeg
    )
    path_data$seq_id <- id
    if (orientation[id] == -1) {
      path_data <- path_data[nrow(path_data):1, ]
    }
    attr(path_data, "ggchord_path_direction") <- unname(orientation[id])
    path_data
  }), seqs)

  axis_reference_x <- unlist(lapply(seq_arcs, `[[`, "x"), use.names = FALSE)
  axis_reference_y <- unlist(lapply(seq_arcs, `[[`, "y"), use.names = FALSE)
  axis_units_per_inch <- ggchord_device_units_per_inch(
    axis_reference_x, axis_reference_y
  )
  axisGap <- axisGap * axis_units_per_inch
  axisMajLen <- axisMajLen * axis_units_per_inch
  axisMinLen <- axisMinLen * axis_units_per_inch
  labelOffset <- labelOffset * axis_units_per_inch

  # ====================================================================
  list(n = n, starts = starts, ends = ends, rot_rad = rot_rad, nSeg = nSeg, seq_refs = seq_refs,
    gene_track_radius = gene_track_radius, seq_arcs = seq_arcs,
    axis_units_per_inch = axis_units_per_inch, axisGap = axisGap, axisMajLen = axisMajLen,
    axisMinLen = axisMinLen, labelOffset = labelOffset)
}

#' Suggest reference order and orientation from link evidence
#'
#' @param sequences A complete reference table.
#' @param links An interval relationship table supplying direction evidence.
#' @param order Optional complete display order.
#' @param reference Optional source accession to keep in the positive orientation.
#' @param weight Use aligned length, observation count, or a numeric input column.
#' @param min_support Minimum relative imbalance required to choose a direction.
#' @return A list of layout arguments, evidence and diagnostics.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' suggestion <- suggest_sequence_layout(seqs, links, weight = "count")
#' suggestion$evidence
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = links
#'   ) +
#'   do.call(layout_sequences, suggestion$layout) +
#'   coord_collinear()
suggest_sequence_layout <- function(sequences, links, order = NULL, reference = NULL,
    weight = "aligned_length", min_support = 0.1) {

  ggchord_check_argument_names(sys.call(), sys.function())
  caller <- "suggest_sequence_layout()"
  sequences <- ggchord_reference_table(sequences, caller)
  links <- as_ggchord_link(links)
  ids <- sort(sequences$seq_id, method = "radix")
  if (!is.null(order)) {
    ggchord_id_vector(order, "order")
    if (!setequal(order, ids)) ggchord_stop(caller, ": order must list all references")
  }
  if (!is.null(reference) && (length(reference) != 1L || !reference %in% ids))
    ggchord_stop(caller, ": reference must select one known accession")
  if (!is.numeric(min_support) || length(min_support) != 1L ||
      !is.finite(min_support) || min_support < 0 || min_support > 1)
    ggchord_stop(caller, ": min_support must be in [0, 1]")
  if (!is.character(weight) || length(weight) != 1L || is.na(weight))
    ggchord_stop(caller, ": weight must identify one weighting rule or column")
  ggchord_check_reference_ids(links, c("seq_id", "seq_id2"), ids, caller)
  dom <- setNames(sequences$domain_type %||% rep("cell", nrow(sequences)), sequences$seq_id)
  q <- links$seq_id
  s <- links$seq_id2
  aligned <- pmin(ggchord_interval_length(links$start, links$end, q, dom),
                  ggchord_interval_length(links$start2, links$end2, s, dom))
  if (weight == "aligned_length" && any(dom[q] != dom[s]))
    ggchord_stop(caller, ": aligned length requires comparable endpoint domains")
  values <- switch(weight, count = rep(1, nrow(links)), aligned_length = aligned, links[[weight]])
  if (!is.numeric(values) || any(!is.finite(values) | values < 0))
    ggchord_stop(caller, ": missing or invalid nonnegative link weights")
  direction <- ggchord_reference_direction(links, caller)
  q_index <- match(q, ids)
  s_index <- match(s, ids)
  edges <- which(q_index != s_index)
  incidents <- split(rep(edges, 2L),
    factor(c(q_index[edges], s_index[edges]), levels = seq_along(ids)))
  incidents <- lapply(incidents, sort)
  peers <- lapply(seq_along(ids), function(i) {
    rows <- incidents[[i]]
    ifelse(q_index[rows] == i, s_index[rows], q_index[rows])
  })
  dense_order <- function(adjacency, degree) {
    selected <- reference %||% ids[which.max(degree)]
    while (length(selected) < length(ids)) {
      remaining <- setdiff(ids, selected)
      selected <- c(selected, remaining[which.max(rowSums(adjacency[remaining, selected, drop = FALSE]))])
    }
    selected
  }
  ordinary <- !is.object(values) && is.null(dim(values))
  exact <- ordinary && all(values == floor(values)) && sum(values) <= 2^53 - 1
  if (exact) {
    degree <- setNames(vapply(incidents, function(rows) sum(values[rows]), numeric(1)), ids)
    if (is.null(order)) {
      order <- reference %||% ids[which.max(degree)]
      scores <- numeric(length(ids))
      visited <- rep(FALSE, length(ids))
      current <- match(order, ids)
      for (step in seq_len(length(ids) - 1L)) {
        visited[current] <- TRUE
        neighbours <- peers[[current]]
        if (length(neighbours)) {
          weights <- rowsum(as.double(values[incidents[[current]]]), neighbours, reorder = FALSE)
          at <- as.integer(rownames(weights))
          scores[at] <- scores[at] + weights[, 1L]
        }
        scores[visited] <- -Inf
        current <- which.max(scores)
        order <- c(order, ids[current])
      }
    }
  } else if (ordinary) {
    # Aggregate each unordered pair in source row order. For fractional
    # weights, preserve the former dense rowSums order: degree uses reference
    # order and each candidate score uses the order of selected references.
    # A new reference can change only the scores of its neighbours.
    adjacency <- lapply(seq_along(ids), function(i) {
      if (!length(peers[[i]])) return(list(peer = integer(), weight = numeric()))
      weights <- rowsum(as.double(values[incidents[[i]]]), peers[[i]], reorder = TRUE)
      list(peer = as.integer(rownames(weights)), weight = as.numeric(weights[, 1L]))
    })
    degree <- setNames(vapply(adjacency, function(row) sum(row$weight), numeric(1)), ids)
    if (is.null(order)) {
      cells <- as.double(length(ids))^2
      density <- sum(vapply(adjacency, function(row) length(row$peer), integer(1))) / cells
      # For small or dense fractional graphs, vectorised rowSums is
      # faster than per-neighbour R calls. Bound the dense allocation.
      dense <- cells <= 4e6 && (length(ids) <= 128L || density > .1)
      if (dense) {
        matrix_weights <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
        for (i in seq_along(adjacency))
          matrix_weights[i, adjacency[[i]]$peer] <- adjacency[[i]]$weight
        order <- dense_order(matrix_weights, degree)
      } else {
        order <- reference %||% ids[which.max(degree)]
        scores <- numeric(length(ids))
        visit_order <- integer(length(ids))
        current <- match(order, ids)
        for (step in seq_len(length(ids) - 1L)) {
          visit_order[current] <- step
          row <- adjacency[[current]]
          at <- which(visit_order[row$peer] == 0L & row$weight > 0)
          neighbours <- row$peer[at]
          for (i in neighbours) {
            candidate <- adjacency[[i]]
            ranks <- visit_order[candidate$peer]
            selected <- which(ranks > 0L)
            scores[i] <- sum(candidate$weight[selected[order(ranks[selected])]])
          }
          scores[current] <- -Inf
          current <- which.max(scores)
          order <- c(order, ids[current])
        }
      }
    }
  } else {
    adjacency <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    for (i in edges) {
      adjacency[q[i], s[i]] <- adjacency[q[i], s[i]] + values[i]
      adjacency[s[i], q[i]] <- adjacency[s[i], q[i]] + values[i]
    }
    degree <- rowSums(adjacency)
    if (is.null(order)) order <- dense_order(adjacency, degree)
  }
  reference <- reference %||% order[1L]
  orientation <- setNames(rep(1, length(ids)), ids)
  evidence <- data.frame(seq_id = order, forward_support = 0, reverse_support = 0,
    confidence = NA_real_, orientation = 1, status = "unresolved")
  evidence$status[order == reference] <- "reference"
  evidence$source_rows <- rep(list(integer()), length(ids))
  visited <- ids == reference
  for (id in setdiff(order, reference)) {
    at <- match(id, order)
    i <- match(id, ids)
    rows <- incidents[[i]]
    peer <- peers[[i]]
    keep <- visited[peer] & !is.na(direction[rows]) & values[rows] > 0
    rows <- rows[keep]
    vote <- direction[rows] * orientation[peer[keep]]
    forward <- sum(values[rows][vote > 0])
    reverse <- sum(values[rows][vote < 0])
    total <- forward + reverse
    confidence <- if (total > 0) abs(forward - reverse) / total else NA_real_
    evidence$source_rows[[at]] <- rows
    evidence[at, c("forward_support", "reverse_support", "confidence")] <-
      list(forward, reverse, confidence)
    if (forward != reverse && confidence >= min_support) {
      orientation[id] <- if (forward > reverse) 1 else -1
      evidence$status[at] <- "supported"
    }
    visited[i] <- TRUE
  }
  evidence$orientation <- unname(orientation[order])
  unresolved <- evidence[evidence$status == "unresolved", c("seq_id", "confidence")]
  unresolved$reason <- ifelse(degree[unresolved$seq_id] == 0, "isolated",
    ifelse(is.na(unresolved$confidence), "missing_direction", "insufficient_support"))
  list(layout = list(order = order, orientation = orientation[order]),
    evidence = evidence, diagnostics = unresolved)
}

ggchord_arc_feature_radius <- function(gene, sid, strand, angle, seqRadius, seq_refs) {
  signed_outward <- if (".normal_offset" %in% names(gene)) {
    as.numeric(gene[[".normal_offset"]])
  } else 0
  if (!is.finite(signed_outward) || signed_outward == 0) {
    return(unname(seqRadius[sid]))
  }
  ref <- seq_refs[[sid]]
  base <- map_to_curve(angle, seqRadius[sid], ref)
  plus <- map_to_curve(angle, seqRadius[sid] + 1e-5, ref)
  left_normal <- plus - base
  # Convert the stable signed-outward Position contract to the curve
  # mapper's left-normal radius convention at this exact genomic location.
  # This remains valid for signed and non-unit sequence curvature.
  radius_sign <- if (sum(left_normal * base) >= 0) 1 else -1
  unname(seqRadius[sid]) + radius_sign * signed_outward
}
