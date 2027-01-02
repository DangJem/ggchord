#' Query source, local and display positions
#' @param plot A ggchord plot, registered character plot, Fusion or the
#'   result of [measure_ggchord_layout()].
#' @param data Query rows with source_seq_id/source_position, seq_id/pos, or
#'   x/y in normalised panel coordinates, according to from. For a Matrix
#'   display query, only the selected `x` or `y` column is required.
#' @param from,to Coordinate spaces: source, local or display.
#' @param axis A required `"x"` or `"y"` selector in [coord_matrix()].
#' @param panel The target panel ID path in a Fusion.
#' @param instance Optional exact `instance_id` from the query result. For
#'   wrapped character rows, each displayed line has its own instance ID.
#' @param facet Named list of actual facet values. For display queries,
#'   matching panels are returned with their facet keys.
#' @inheritParams export_ggchord_layout
#' @return A correspondence table retaining all matching instances and recording
#'   reasons for unavailable positions.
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
#' map_ggchord_position(p_basic,
#'   data.frame(source_seq_id = "A", source_position = 150),
#'   width = 8, height = 5, device = "pdf")
map_ggchord_position <- function(plot, data, from = "source", to = "display",
    axis = NULL, panel = NULL, instance = NULL, width = NULL, height = NULL,
    units = "in", device = NULL, dpi = 300, facet = NULL) {

  caller <- "map_ggchord_position()"
  snapshot <- if (inherits(plot, "ggchord_measured_layout")) plot
  if (!is.null(snapshot)) plot <- snapshot$catalogue$plot
  ggchord_output_plot(plot, caller)
  spaces <- c("source", "local", "display")
  from <- ggchord_match_arg(from, spaces)
  to <- ggchord_match_arg(to, spaces)
  fields <- list(source = c("source_seq_id", "source_position"),
    local = c("seq_id", "pos"), display = c("x", "y"))
  request <- ggchord_output_request(width, height, units, device, dpi, caller)
  if (!is.null(snapshot)) request <- ggchord_check_measured_request(snapshot, request,
    !missing(device), !missing(dpi), caller)
  needs_display <- "display" %in% c(from, to)
  path <- character()
  facet_selector <- ggchord_fusion_facet(facet, caller)
  facet_number <- NULL
  leaf <- plot
  if (inherits(plot, "ggchord_fusion")) {
    ggchord_fusion_check_path(panel, caller)
    path <- unname(panel)
    leaf <- ggchord_fusion_leaf(plot, path, caller)
  } else if (!is.null(panel)) {
    if (!is.numeric(panel) || length(panel) != 1L || !is.finite(panel) ||
        panel < 1 || panel != trunc(panel)) ggchord_stop(caller, ": invalid panel number")
    facet_number <- panel
  }
  ggchord_output_plot(leaf, caller)
  if (inherits(leaf, "ggchord_fusion")) ggchord_stop(caller, ": select a leaf panel")
  if (!is.null(instance)) ggchord_check_layer_id(instance)
  matrix_coord <- isTRUE(leaf$coordinates$ggchord_matrix)
  if (matrix_coord && is.null(axis)) ggchord_stop(caller, ": supply a Matrix axis ('x' or 'y')")
  if (!matrix_coord && !is.null(axis)) ggchord_stop(caller, ": axis applies only to coord_matrix()")
  if (matrix_coord) {
    axis <- ggchord_match_arg(axis, c("x", "y"))
    fields$display <- axis
  }
  ggchord_require_columns(data, fields[[from]], caller)
  input_pos <- if (from == "display") fields$display else fields[[from]][2L]
  if (!all(vapply(data[input_pos], function(x)
      is.numeric(x) && all(is.finite(x) | is.na(x)), logical(1))))
    ggchord_stop(caller, ": query positions must be finite numbers or NA")
  failure <- NULL
  context <- NULL
  recorded_leaf <- NULL
  if (!is.null(snapshot)) {
    result <- snapshot$result
    recorded_leaf <- if (!length(path)) result$leaf else result$leaves[[ggchord_fusion_path_key(path)]]
  }
  if (is.null(snapshot) && needs_display && !is.null(request$size)) {
    # Build geometry before deriving the reference table so callback-supplied
    # layer data is evaluated exactly once per query.
    context <- tryCatch(ggchord_with_output_device(request, function() {
      on_error <- if (length(path)) function(panel_path, error, layer_id = NULL) {
        if (is.null(layer_id) && identical(head(path, length(panel_path)), panel_path))
          failure <<- conditionMessage(error)
      }
      result <- ggchord_output_build_geometry(ggchord_query_clone(plot), on_error,
        draw = ggchord_output_has_extension(plot), guides = FALSE)
      if (!length(path)) result$leaf else result$leaves[[ggchord_fusion_path_key(path)]]
    }), error = function(e) {
      failure <<- conditionMessage(e)
      NULL
    })
    if (!is.null(context) && !identical(context$context$status, "measured")) context <- NULL
  }
  reference <- if (!is.null(recorded_leaf)) {
    ggchord_scene_reference(recorded_leaf, axis)
  } else if (!is.null(context)) {
    ggchord_scene_reference(context, axis)
  } else {
    ggchord_query_reference(leaf, axis)
  }
  if (!is.null(instance) && !instance %in% reference$instance_id)
    ggchord_stop(caller, ": unknown instance '", instance, "'")
  if (!is.null(snapshot) && needs_display && !is.null(request$size)) {
    context <- recorded_leaf
    for (issue in snapshot$failures)
      if (is.null(issue$layer_id) && identical(head(path, length(issue$path)), issue$path))
        failure <- issue$message
    if (!is.null(context)) attr(context, "measurement_device") <- snapshot$actual
    if (!is.null(context) && !identical(context$context$status, "measured")) context <- NULL
  }
  if (is.null(snapshot) && isTRUE(context$layout$character))
    reference <- ggchord_query_character_reference(context$layout$character_data)
  grid_points <- NULL
  if (!is.null(context) && isTRUE(context$layout$character)) {
    cells <- context$layout$character_data
    # The measured reference normally contains precisely these cells in
    # this order. Keep the row index, marking ambiguous cell addresses as
    # unavailable just as the scalar lookup does.
    if (identical(as.character(reference$instance_id), as.character(cells$display_row)) &&
        identical(reference$pos, cells$column)) {
      addresses <- data.frame(row = cells$display_row, column = cells$column)
      ambiguous <- duplicated(addresses) | duplicated(addresses, fromLast = TRUE) |
        is.na(cells$display_row) | is.na(cells$column)
      reference$.query_cell_index <- seq_len(nrow(cells))
      reference$.query_cell_index[ambiguous] <- NA_integer_
      built <- context$built
      scales <- c(built$layout$panel_scales_x, built$layout$panel_scales_y)
      if (identical(class(built$layout$coord)[1L], "CoordGrid") &&
          inherits(built$plot$facet, "FacetNull") && nrow(built$layout$layout) == 1L &&
          all(vapply(scales, function(scale)
            identical(class(scale)[1L], "ScaleContinuousPosition") &&
            identical(scale$get_transformation()$transform,
              scales::transform_identity()$transform), logical(1))) &&
          (from == "display" || nrow(data) > 1L)) {
        # The native Cartesian Grid has affine, cell-independent position
        # transforms. Project its actual cell centres once per query.
        grid_points <- ggchord_query_transform(context,
          cbind(cells$display_column, cells$display_y), 1L)
      }
    }
  }
  # Match misses against the complete source dictionary before inspecting the
  # visible windows. Use the already resolved reference for unmeasured queries.
  scene <- recorded_leaf %||% context
  seq_tbl <- scene$references$source %||% scene$seq_data %||%
    attr(reference, "ggchord_query_source", exact = TRUE) %||% leaf$ggchord$data$seq_data
  query_bounds <- if (is.data.frame(seq_tbl) && all(c("seq_id", "length") %in% names(seq_tbl))) {
    source <- ggchord_focus_source(seq_tbl)
    ref_orig <- ggchord_domain_start(seq_tbl$seq_id, seq_tbl)
    ref_end <- ggchord_domain_end(seq_tbl$seq_id, seq_tbl)
    w_tbl <- ggchord_cell_width(seq_tbl$seq_id, seq_tbl)
    list(seq_id = as.character(seq_tbl$seq_id), length = seq_tbl$length,
      source_seq_id = source$seq_id, source_length = source$length,
      origin = ref_orig, end = ref_end,
      source_origin = source$origin, source_end = source$origin + source$length - w_tbl)
  }
  if (!is.null(instance))
    reference <- reference[reference$instance_id == instance, , drop = FALSE]
  measurement <- ggchord_output_measurement(request, !is.null(context), failure,
    actual = attr(context, "measurement_device"))
  empty <- data.frame(input_row = integer(), source_seq_id = character(),
    source_position = numeric(), seq_id = character(), pos = numeric(),
    x = numeric(), y = numeric(), instance_id = character(), PANEL = integer(),
    domain_type = character(), status = character(), reason = character(),
    panel_path = I(list()), facet_key = I(list()))
  if (matrix_coord) empty$axis <- character()
  # Character references contain a row per displayed cell. Resolve all
  # source/local queries against their row index once, preserving duplicate
  # display instances and input order. The regular path retains the full
  # reference model for interval and inverse-display queries.
  character_hits <- if (from != "display" && "is_gap" %in% names(reference))
    ggchord_query_character_hits(reference, data, from)
  result <- lapply(seq_len(nrow(data)), function(i) {
    input <- data[i, , drop = FALSE]
    miss <- function(reason, status = "unavailable") {
      row <- empty[NA_integer_, , drop = FALSE]
      for (name in fields[[from]]) row[[name]] <- input[[name]]
      row$instance_id <- instance %||% NA_character_
      row$status <- status
      row$reason <- reason
      row
    }
    any_display <- !is.null(context)
    if (needs_display && !any_display) {
      value <- miss(if (is.null(request$size)) "missing_dimensions" else
        if (is.null(failure)) "panel_measurement_unavailable" else failure,
        if (is.null(failure)) "unavailable" else "failed")
    } else {
      panel_number <- input[["PANEL"]] %||% facet_number
      candidates <- if (!is.null(character_hits))
        reference[character_hits[[i]], , drop = FALSE] else
        ggchord_query_match(reference, from, input)
      value <- if (any_display) {
        ggchord_query_project(candidates, context, from, input, axis, panel_number,
          facet_selector, grid_points)
      } else candidates
      if (!nrow(value)) {
        miss_reason <- if (from %in% c("source", "local")) {
          acc <- if (from == "source") input$source_seq_id else input$seq_id
          pos_q <- if (from == "source") input$source_position else input$pos
          from_source <- from == "source"
          ids <- if (from_source) reference$source_seq_id else reference$seq_id
          if ("is_gap" %in% names(reference) && !is.na(acc) && !acc %in% ids) {
            "unknown_reference"
          } else if (!is.null(query_bounds)) {
            bounds_ids <- if (from_source) query_bounds$source_seq_id else query_bounds$seq_id
            at <- match(acc, bounds_ids)
            lo_b <- if (from_source) query_bounds$source_origin[at] else query_bounds$origin[at]
            hi_b <- if (from_source) query_bounds$source_end[at] else query_bounds$end[at]
            if (!is.na(acc) && is.na(at)) "unknown_reference"
            else if (!is.na(at) && is.finite(pos_q) &&
                (pos_q < lo_b || (is.finite(hi_b) && pos_q > hi_b))) "out_of_range"
            else "clipped"
          } else if (!is.na(acc) && !acc %in% ids) "unknown_reference"
          else "clipped"
        } else "not_present"
        value <- miss(miss_reason)
      } else {
        gap <- if ("is_gap" %in% names(value)) to == "source" & value$is_gap else rep(FALSE, nrow(value))
        clipped <- rep(FALSE, nrow(value))
        if (from != "display" && any_display && !is.null(context$built) && all(c("x", "y", "PANEL") %in% names(value))) {
          # value$x and value$y are transformed panel coordinates in [0, 1].
          coord_obj <- context$built$layout$coord
          has_ux <- !is.null(coord_obj$user_xlim %||% coord_obj$limits$x)
          has_uy <- !is.null(coord_obj$user_ylim %||% coord_obj$limits$y)
          if (has_ux) clipped <- clipped | (is.finite(value$x) & (value$x < -1e-9 | value$x > 1 + 1e-9))
          if (has_uy) clipped <- clipped | (is.finite(value$y) & (value$y < -1e-9 | value$y > 1 + 1e-9))
        }
        value$status <- ifelse(gap | clipped, "unavailable", "available")
        value$reason <- ifelse(gap, "gap", ifelse(clipped, "clipped", NA_character_))
      }
    }
    value$input_row <- rep(i, nrow(value))
    value$panel_path <- rep(list(path), nrow(value))
    if (matrix_coord) value$axis <- rep(axis, nrow(value))
    for (name in setdiff(names(empty), names(value)))
      value[[name]] <- rep(empty[[name]][NA_integer_], nrow(value))
    value[names(empty)]
  })
  result <- if (length(result)) do.call(rbind, result) else empty
  rownames(result) <- NULL
  attr(result, "measurement") <- measurement
  result
}

ggchord_query_character_hits <- function(reference, data, from) {
  id <- if (from == "source") "source_seq_id" else "seq_id"
  position <- if (from == "source") "source_position" else "pos"
  # Preserve comparison methods for classed numeric inputs on the ordinary
  # path; match() here implements exact equality for native numeric cells.
  if (is.object(data[[position]]) || is.object(reference[[position]]) ||
      !is.null(dim(data[[position]])) || !is.null(dim(reference[[position]])) ||
      !is.numeric(reference[[position]]) ||
      is.object(data[[id]]) || is.object(reference[[id]]) ||
      !is.character(data[[id]]) || !is.character(reference[[id]])) return(NULL)
  hits <- vector("list", nrow(data))
  rows <- split(seq_len(nrow(reference)), reference[[id]])
  queries <- split(seq_len(nrow(data)), data[[id]])
  for (key in intersect(names(rows), names(queries))) {
    at <- queries[[key]]
    at <- at[!is.na(data[[position]][at])]
    if (!length(at)) next
    values <- unique(data[[position]][at])
    cell <- rows[[key]]
    code <- match(reference[[position]][cell], values)
    matched <- split(cell, factor(code, levels = seq_along(values)))
    hits[at] <- matched[match(data[[position]][at], values)]
  }
  hits
}

ggchord_query_clone <- function(plot) {
  if (inherits(plot, "ggchord_fusion")) {
    for (key in names(plot$panels))
      plot$panels[[key]]$plot <- ggchord_query_clone(plot$panels[[key]]$plot)
    return(plot)
  }
  if (ggchord_sequence_plot(plot)) return(ggchord_render_plot_copy(plot))
  plot
}

ggchord_query_character_reference <- function(data) data.frame(
  seq_id = as.character(data$seq_id), instance_id = data$display_row,
  source_seq_id = data$seq_id, source_position = data$pos,
  pos = data$column, domain_type = data$domain_type %||% rep("cell", nrow(data)), is_gap = data$is_gap)

ggchord_query_reference <- function(plot, axis, measured_cells = NULL) {
  if (!is.null(measured_cells)) return(ggchord_query_character_reference(measured_cells))
  cells <- ggchord_character_data(plot)
  if (!is.null(cells)) {
    cells$display_row <- as.character(cells$row_id)
    if (inherits(plot$coordinates, "CoordGrid")) {
      scale <- plot$scales$get_scales("seq_position") %||% scale_seq_discrete()
      domain <- ggchord_grid_domain(cells, plot$ggchord$grid_layout %||% layout_grid(), scale)
      cells <- cells[cells$row_id %in% domain$rows & cells$column %in% domain$columns, , drop = FALSE]
      cells$display_row <- ggchord_grid_addresses(domain, cells$row_id, cells$column)$instance
    }
    return(ggchord_query_character_reference(cells))
  }
  plot <- ggchord_configure_layout(ggchord_resolve_reference(plot))
  seqs <- plot$ggchord$data$seq_data
  layout <- plot$ggchord$sequence_layout
  windows <- layout$windows
  if (is.null(windows)) {
    ids <- layout$order %||% seqs$seq_id
    if (!is.null(axis)) {
      axis_layout <- plot$ggchord$matrix_layout
      win_cfg <- axis_layout[[paste0(axis, "_windows")]]
      if (!is.null(win_cfg)) {
        windows <- as.data.frame(win_cfg, stringsAsFactors = FALSE)
        ord <- axis_layout[[paste0(axis, "_order")]]
        if (!is.null(ord)) windows <- windows[match(ord, windows$instance_id), , drop = FALSE]
      } else {
        ids <- axis_layout[[paste0(axis, "_order")]] %||% ids
      }
    }
    if (is.null(windows)) {
      windows <- data.frame(seq_id = ids, instance_id = ids,
        start = ggchord_domain_start(ids, seqs),
        end = ggchord_domain_end(ids, seqs))
    }
  }
  if (isTRUE(plot$coordinates$ggchord_sankey)) {
    left <- right <- windows
    left$instance_id <- paste0("left:", left$instance_id)
    right$instance_id <- paste0("right:", right$instance_id)
    windows <- rbind(left, right)
  }
  at <- match(windows$seq_id, seqs$seq_id)
  original <- ggchord_focus_source(seqs)
  reference <- data.frame(seq_id = windows$seq_id, instance_id = windows$instance_id,
    source_seq_id = original$seq_id[at], source_origin = original$origin[at],
    ref_start = ggchord_domain_start(windows$seq_id, seqs),
    local_start = windows$start, local_end = windows$end,
    domain_type = (seqs$domain_type %||% rep("cell", nrow(seqs)))[at])
  attr(reference, "ggchord_query_source") <- seqs
  reference
}

ggchord_query_match <- function(reference, space, input) {
  if (space == "display") return(reference)
  characters <- "is_gap" %in% names(reference)
  from_source <- space == "source"
  accession <- if (from_source) input$source_seq_id else input$seq_id
  position <- if (from_source) input$source_position else input$pos
  if (is.na(accession) || is.na(position)) return(reference[FALSE, ])
  id <- if (from_source) reference$source_seq_id else reference$seq_id
  if (characters) {
    coordinates <- if (from_source) reference$source_position else reference$pos
    return(reference[which(id == accession & coordinates == position), , drop = FALSE])
  }
  ref_shift <- if ("ref_start" %in% names(reference)) reference$ref_start else
    ifelse(ggchord_is_point_domain(reference$domain_type), 0, 1)
  local <- if (from_source) position - reference$source_origin + ref_shift else rep(position, nrow(reference))
  keep <- which(id == accession & local >= reference$local_start & local <= reference$local_end)
  out <- reference[keep, , drop = FALSE]
  out$pos <- local[keep]
  out$source_position <- out$pos + out$source_origin - ref_shift[keep]
  out
}

ggchord_query_transform <- function(leaf, xy, panel, axis = NULL) {
  built <- leaf$built
  index <- built$layout$layout[match(panel, as.integer(built$layout$layout$PANEL)), , drop = FALSE]
  scales <- list(x = built$layout$panel_scales_x[[index$SCALE_X]],
    y = built$layout$panel_scales_y[[index$SCALE_Y]])
  transformed <- lapply(c("x", "y"), function(name) {
    if (!is.null(axis) && name != axis) return(rep(0, nrow(xy)))
    value <- xy[, if (name == "x") 1L else 2L]
    scale <- scales[[name]]
    if (isTRUE(scale$is_discrete())) scale$map(value) else scale$transform(as.numeric(value))
  })
  mapped <- built$layout$coord$transform(data.frame(x = transformed[[1L]], y = transformed[[2L]]),
    built$layout$panel_params[[panel]])
  value <- as.matrix(mapped[c("x", "y")])
  if (!is.null(axis)) value <- value[, axis, drop = FALSE]
  value
}

ggchord_query_project <- function(candidates, leaf, from, input, axis, facet, selector = NULL,
    grid_points = NULL) {
  built <- leaf$built
  layout <- leaf$layout
  panel_numbers <- as.integer(built$layout$layout$PANEL)
  if (!is.null(facet)) {
    if (!is.numeric(facet) || length(facet) != 1L || is.na(facet) || !facet %in% panel_numbers)
      ggchord_stop("map_ggchord_position(): facet panel does not exist")
    panel_numbers <- facet
  }
  grid <- built$layout$layout
  keys <- setdiff(names(grid), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y", "COORD"))
  facet_key <- function(panel) as.list(grid[match(panel, as.integer(grid$PANEL)), keys, drop = FALSE])
  if (!is.null(selector)) {
    panel_numbers <- panel_numbers[vapply(panel_numbers, function(panel)
      ggchord_fusion_facet_match(facet_key(panel), selector), logical(1))]
    if (!length(panel_numbers))
      ggchord_stop("map_ggchord_position(): no facet matches; available facets: ",
        paste(vapply(as.list(grid[keys]), function(x) paste(unique(x), collapse = "/"),
          character(1)), collapse = ", "))
  }
  inverse <- from == "display"
  if (inverse && !is.null(grid_points)) {
    xy <- grid_points[candidates$.query_cell_index, , drop = FALSE]
    # This is only a square bound around the old circular tolerance; the
    # original exact squared-distance check still decides a match.
    near <- which(abs(xy[, 1L] - input$x) <= 1e-8 + 1e-15 &
      abs(xy[, 2L] - input$y) <= 1e-8 + 1e-15)
    candidates <- candidates[near, , drop = FALSE]
  }
  parts <- lapply(panel_numbers, function(panel) {
    projected <- layout$panel_references[[panel]] %||% layout
    frame <- if (!is.null(axis)) {
      if (axis == "x") layout$x_frames[[panel]] else layout$y_frames[[panel]]
    }
    rows <- lapply(seq_len(nrow(candidates)), function(i) {
      candidate <- candidates[i, , drop = FALSE]
      id <- candidate$instance_id
      if (isTRUE(layout$character)) {
        at <- candidate$.query_cell_index %||% which(layout$character_data$display_row == id &
          layout$character_data$column == candidate$pos)
        if (length(at) != 1L || is.na(at)) return(NULL)
        cell <- layout$character_data[at, , drop = FALSE]
        row <- if (inherits(built$layout$coord, "CoordGrid")) cell$display_y else cell$display_row
        xy <- if (!is.null(grid_points)) grid_points[at, , drop = FALSE] else
          ggchord_query_transform(leaf, cbind(cell$display_column, row), panel)
        if (inverse && (!all(is.finite(c(input$x, input$y))) ||
            sum((c(input$x, input$y) - xy)^2) > 1e-16)) return(NULL)
      } else {
        key <- if (is.null(layout$display_instances)) id else
          layout$display_instances$key[match(id, layout$display_instances$instance_id)]
        if (is.na(key)) return(NULL)
        if (is.null(axis) && !key %in% projected$seqs) return(NULL)
        if (!is.null(axis) && !key %in% frame$instance_id) return(NULL)
        path <- if (is.null(axis)) ggchord_reference_path(projected, key)
        is_pt <- if (is.null(axis)) ggchord_cell_width(key, projected) == 0 else
          frame$cell_width[match(key, frame$instance_id)] == 0
        ref_shift <- if ("ref_start" %in% names(candidate)) candidate$ref_start else if (is_pt) 0 else 1
        project <- function(pos) {
          xy <- if (is.null(axis)) path$point(ggchord_residue_center(pos, continuous = is_pt)) else {
            value <- ggchord_matrix_project_1d(frame, rep(key, length(pos)), pos)
            if (axis == "x") cbind(value, 0) else cbind(0, value)
          }
          ggchord_query_transform(leaf, xy, panel, axis)
        }
        if (inverse) {
          limits <- if (is.null(axis)) {
            if (is_pt) c(0, candidate$local_end - candidate$local_start) else
              c(1, candidate$local_end - candidate$local_start + 1)
          } else c(candidate$local_start, candidate$local_end)
          point <- if (is.null(axis)) c(input$x, input$y) else input[[axis]]
          position <- NA_real_
          # Exact closed-form inverse for Matrix axes (handles windows,
          # interval_scale, length_mode, y_direction, and per-domain expand).
          if (!is.null(axis) && all(is.finite(point))) {
            row_p <- match(panel, as.integer(grid$PANEL))
            scale_a <- if (axis == "x") built$layout$panel_scales_x[[grid$SCALE_X[row_p]]] else
              built$layout$panel_scales_y[[grid$SCALE_Y[row_p]]]
            if (inherits(scale_a, "ScaleContinuousPosition") &&
                isTRUE(scale_a$get_transformation()$name %in% c("identity", "reverse"))) {
              r_idx <- match(key, frame$instance_id)
              d0 <- frame$data_min[r_idx]; d1 <- frame$data_max[r_idx]
              end_xy <- ggchord_query_transform(leaf,
                if (axis == "x") cbind(c(d0, d1), 0) else cbind(0, c(d0, d1)), panel, axis)
              span_n <- end_xy[2L, 1L] - end_xy[1L, 1L]
              if (is.finite(span_n) && abs(span_n) > 0) {
                frac <- (point[1L] - end_xy[1L, 1L]) / span_n
                if (is.finite(frac) && frac >= -1e-10 && frac <= 1 + 1e-10) {
                  layout_val <- d0 + max(0, min(1, frac)) * (d1 - d0)
                  est <- ggchord_matrix_project_1d(frame, key, layout_val, inverse = TRUE)
                  if (is.finite(est)) {
                    res_chk <- project(est) - point
                    if (isTRUE(sum(res_chk^2) <= 1e-12)) position <- est
                  }
                }
              }
            }
          }
          # Exact closed-form inverse for straight collinear paths (including
          # piecewise scaling): replaces 129-point sampling + stats::optimize().
          straight_collinear <- is.null(axis) && isTRUE(projected$collinear) &&
            !isTRUE(projected$curved_backbone) && !isTRUE(projected$radial_projected)
          if (straight_collinear && all(is.finite(point))) {
            vertical <- identical(projected$seq_axis, "vertical")
            row_p <- match(panel, as.integer(grid$PANEL))
            scale_a <- if (vertical) built$layout$panel_scales_y[[grid$SCALE_Y[row_p]]] else
              built$layout$panel_scales_x[[grid$SCALE_X[row_p]]]
            if (inherits(scale_a, "ScaleContinuousPosition") &&
                isTRUE(scale_a$get_transformation()$name %in% c("identity", "reverse"))) {
              ref_c <- projected$sequence_reference
              L_c <- unname(ref_c$lens[key])
              disp_len <- unname((ref_c$display_lens %||% ref_c$lens)[key])
              end_xy <- ggchord_query_transform(leaf, path$point(c(0, L_c)), panel)
              p0 <- end_xy[1L, ]; p1 <- end_xy[2L, ]
              dvec <- p1 - p0
              len2 <- sum(dvec^2)
              if (is.finite(len2) && len2 > 0) {
                frac <- sum((point - p0) * dvec) / len2
                if (is.finite(frac) && frac >= -1e-12 && frac <= 1 + 1e-12) {
                  proj_pt <- p0 + frac * dvec
                  if (sum((point - proj_pt)^2) <= 1e-16) {
                    d_val <- max(0, min(1, frac)) * disp_len
                    u_val <- if (!is.null(ref_c$piecewise)) {
                      ggchord_piecewise_inverse(d_val, key, ref_c$piecewise)
                    } else d_val
                    cand_pos <- ggchord_inverse_pos(u_val, key, ref_c, "center")
                    if (is.finite(cand_pos) && cand_pos >= limits[1L] - 1e-10 &&
                        cand_pos <= limits[2L] + 1e-10) {
                      cand_pos <- max(limits[1L], min(limits[2L], cand_pos))
                      if (sum((project(cand_pos) - point)^2) <= 1e-16) position <- cand_pos
                    }
                  }
                }
              }
            }
          }
          if (!straight_collinear) {
            samples <- if (!is.null(axis)) 2L else if (isTRUE(projected$collinear)) {
              if (isTRUE(projected$sequence_reference$curvature[[key]] != 0) ||
                  isTRUE(projected$piecewise_nonuniform)) 129L else 2L
            } else {
              max(2L, length(projected$sequence_reference$refs[[key]]$angles) + 2L)
            }
            # In these two views the bend moves the normal coordinate only.
            # Restrict the shortcut to affine position scales on the actual panel.
            along <- NULL
            if (is.null(axis) && samples > 2L && isTRUE(projected$collinear) &&
                !isTRUE(projected$radial_projected)) {
              vertical <- identical(projected$seq_axis, "vertical")
              row <- match(panel, as.integer(grid$PANEL))
              scale <- if (vertical) built$layout$panel_scales_y[[grid$SCALE_Y[row]]] else
                built$layout$panel_scales_x[[grid$SCALE_X[row]]]
              if (inherits(scale, "ScaleContinuousPosition") &&
                  isTRUE(scale$get_transformation()$name %in% c("identity", "reverse")))
                along <- if (vertical) 2L else 1L
            }
            if (is.null(axis) && samples > 2L && isTRUE(projected$collinear) &&
                isTRUE(projected$radial_projected) && limits[2L] > limits[1L]) {
              row <- match(panel, as.integer(grid$PANEL))
              scales <- list(built$layout$panel_scales_x[[grid$SCALE_X[row]]],
                built$layout$panel_scales_y[[grid$SCALE_Y[row]]])
              if (all(vapply(scales, function(scale) inherits(scale, "ScaleContinuousPosition") &&
                  isTRUE(scale$get_transformation()$name %in% c("identity", "reverse")), logical(1)))) {
                # Transform the actual frame normal into this panel. Its
                # perpendicular removes the bend even on a non-square panel.
                backbone <- ggchord_panel_backbone_frame(projected, key,
                  ggchord_residue_center(mean(limits), continuous = is_pt))
                pair <- ggchord_query_transform(leaf,
                  rbind(backbone$xy, backbone$xy + backbone$normal), panel)
                delta <- pair[2L, ] - pair[1L, ]
                size <- sqrt(sum(delta^2))
                if (is.finite(size) && size > sqrt(.Machine$double.eps))
                  along <- unname(c(-delta[2L], delta[1L]) / size)
              }
            }
            position <- ggchord_query_inverse(point, limits, samples, project, along)
          }
          if (!is.finite(position)) return(NULL)
          origin_shift <- if (is_pt) 0 else 1
          candidate$pos <- if (is.null(axis)) candidate$local_start + position - origin_shift else position
          candidate$source_position <- candidate$pos + candidate$source_origin - ref_shift
        }
        xy <- project(if (is.null(axis)) candidate$pos - candidate$local_start + if (is_pt) 0 else 1 else candidate$pos)
      }
      if (any(!is.finite(xy) | xy < -1e-10 | xy > 1 + 1e-10)) return(NULL)
      candidate$x <- if (identical(axis, "y")) NA_real_ else xy[1L]
      candidate$y <- if (identical(axis, "x")) NA_real_ else xy[length(xy)]
      candidate$PANEL <- panel
      candidate$facet_key <- list(facet_key(panel))
      candidate
    })
    ggchord_rbind_fill(rows)
  })
  ggchord_rbind_fill(parts) %||% data.frame()
}

ggchord_query_inverse <- function(point, limits, samples, project, along = NULL) {
  if (any(!is.finite(point))) return(NA_real_)
  if (limits[1L] == limits[2L]) return(if
    (sum((project(limits[1L]) - point)^2) <= 1e-16) limits[1L] else NA_real_)
  positions <- seq(limits[1L], limits[2L], length.out = samples)
  path <- project(positions)
  if (!is.null(along)) {
    radial <- length(along) == 2L
    value <- if (radial) function(x) as.numeric(x %*% along) else function(x) x[, along]
    values <- value(path)
    span <- values[samples] - values[1L]
    if (all(is.finite(values)) && is.finite(span) && span != 0) {
      fraction <- (value(matrix(point, nrow = 1L)) - values[1L]) / span
      tolerance <- 32 * .Machine$double.eps * max(1, abs(values))
      if (is.finite(fraction) && fraction >= 0 && fraction <= 1 &&
          (!radial || all(sign(span) * diff(values) > tolerance)) &&
          max(abs(values - seq(values[1L], values[samples], length.out = samples))) <= tolerance) {
        estimate <- limits[1L] + diff(limits) * fraction
        residual <- project(estimate) - point
        if (isTRUE(abs(value(residual)) <= tolerance && sum(residual^2) <= 1e-16))
          return(estimate)
      }
    }
  }
  a <- path[-nrow(path), , drop = FALSE]
  b <- path[-1L, , drop = FALSE]
  toward <- sweep(a, 2L, point, function(x, y) y - x)
  direction <- b - a
  squared <- rowSums(direction^2)
  fractions <- pmax(0, pmin(1, rowSums(toward * direction) /
    ifelse(squared > 0, squared, 1)))
  distances <- rowSums((toward - direction * fractions)^2)
  if (!any(is.finite(distances))) return(NA_real_)
  at <- which.min(distances)
  position <- positions[at] + fractions[at] * (positions[at + 1L] - positions[at])
  error <- function(pos) sum((project(pos) - point)^2)
  if (length(point) == 1L) {
    # Bracket the selected Matrix axis only. A visually small interpolation
    # error on a long, nonlinear axis can still span many source positions.
    residual <- path[, 1L] - point
    if (!all(is.finite(residual)) || min(residual) > 0 || max(residual) < 0)
      return(NA_real_)
    if (isTRUE(error(position) == 0)) return(position)
    root <- stats::uniroot(function(pos) project(pos)[1L] - point, interval = limits,
      f.lower = residual[1L], f.upper = residual[2L], tol = 1e-10)$root
    return(if (isTRUE(error(root) <= 1e-16)) root else NA_real_)
  }
  if (isTRUE(error(position) <= 1e-16)) return(position)
  if (samples > 2L) {
    bounds <- positions[c(max(1L, at - 1L), min(length(positions), at + 2L))]
    fraction <- stats::optimize(function(t) error(bounds[1L] + diff(bounds) * t),
      c(0, 1), tol = 1e-12)
    if (fraction$objective <= 1e-16) return(bounds[1L] + diff(bounds) * fraction$minimum)
  }
  NA_real_
}
