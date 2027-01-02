# A render-local measurement context. It is restored after nested builds and
# never stored in global R options or reused by another plot/device.
.ggchord_render_state <- new.env(parent = emptyenv())
ggchord_render_context <- function() {
  scope <- .ggchord_render_state$context
  if (!is.null(scope) && identical(scope$device, dev.cur())) scope$metrics
}

ggchord_render_cache_key <- function() {
  context <- ggchord_render_context()
  list(
    status = context$status %||% "estimated",
    units_per_mm = context$units_per_mm,
    panel_mm = context$panel_mm,
    available_panel_mm = context$available_panel_mm,
    available_canvas_mm = context$available_canvas_mm,
    canvas_mm = ggchord_render_dimensions(),
    device = dev.cur(),
    device_name = if (dev.cur() == 1L) "none" else unname(names(dev.cur()))
  )
}

ggchord_cache_layout <- function(plot, layout) {
  plot$ggchord$ref$layout <- layout
  plot$ggchord$ref$context_key <- ggchord_render_cache_key()
  layout
}

ggchord_with_render_context <- function(context, expr) {
  previous <- .ggchord_render_state$context
  # A user callback can draw an independent plot on another device.
  .ggchord_render_state$context <- list(device = dev.cur(), metrics = context)
  on.exit(.ggchord_render_state$context <- previous, add = TRUE)
  force(expr)
}

ggchord_render_plot_copy <- function(plot) {
  plot <- ggchord_register_layers(plot)
  plot$ggchord$ref <- new.env(parent = emptyenv())
  plot$ggchord$layout <- NULL
  plot$scales <- plot$scales$clone()
  plot
}

ggchord_render_dimensions <- function() {
  available <- ggchord_render_context()$available_canvas_mm
  if (length(available) == 2L && all(is.finite(available))) return(available)
  if (dev.cur() == 1L) return(c(width = NA_real_, height = NA_real_))
  value <- tryCatch(dev.size("in") * 25.4,
    error = function(e) c(NA_real_, NA_real_))
  setNames(value, c("width", "height"))
}

ggchord_estimated_render_context <- function(layout = NULL) {
  unit <- layout$text_units_per_inch %||% NA_real_
  list(status = if (is.finite(unit)) "estimated" else "unavailable",
    panel_mm = c(width = NA_real_, height = NA_real_),
    canvas_mm = ggchord_render_dimensions(),
    units_per_inch = unit, axis_units_per_inch = c(x = unit, y = unit),
    units_per_mm = c(x = unit, y = unit) / 25.4,
    geometry_metric_status = "estimated", converged = NA,
    device = if (dev.cur() == 1L) "none" else names(dev.cur()),
    font_conditions = "Font fallback and embedding have not been inspected",
    basis = "Layout-only estimate; actual panel has not been measured")
}

ggchord_panel_context <- function(table, built) {
  layout <- built$plot$ggchord$ref$layout
  unavailable <- ggchord_estimated_render_context(layout)
  if (dev.cur() == 1L) return(unavailable)
  panel <- which(grepl("^panel($|[-.])", table$layout$name))
  if (!length(panel)) return(unavailable)
  if (length(panel) > 1L) {
    grid <- built$layout$layout
    entries <- table$layout[panel, , drop = FALSE]
    rows <- match(entries$t, sort(unique(entries$t)))
    cols <- match(entries$l, sort(unique(entries$l)))
    slots <- match(paste(grid$ROW, grid$COL), paste(rows, cols))
    if (anyNA(slots)) return(unavailable)
    contexts <- lapply(seq_len(nrow(grid)), function(i) {
      panel <- as.integer(grid$PANEL[i])
      context <- ggchord_measure_panel(table, entries[slots[i], ], built$layout$panel_params[[panel]], unavailable)
      context$reference_spacing <- layout$panel_references[[panel]]$reference_spacing
      context
    })
    if (any(vapply(contexts, function(x) x$status != "measured", logical(1)))) return(unavailable)
    sizes <- do.call(rbind, lapply(contexts, `[[`, "units_per_mm"))
    bounds <- cbind(grid, do.call(rbind, lapply(contexts, `[[`, "panel_bounds_mm")))
    if (is.null(built$plot$ggchord$ref$layout$facet_layout) &&
        max(abs(sweep(sizes, 2L, sizes[1L, ], "/") - 1)) > 1e-6) {
      unavailable$facet_panels_mm <- bounds
      unavailable$basis <- "The shared geometry has distinct physical panel scales"
      return(unavailable)
    }
    common <- contexts[[1L]]
    common$facet_contexts <- contexts
    common$facet_units_per_mm <- sizes
    common$facet_panels_mm <- bounds
    common$panel_bounds_mm <- NULL
    return(common)
  }
  context <- ggchord_measure_panel(table, table$layout[panel, ], built$layout$panel_params[[1L]], unavailable)
  context$reference_spacing <- layout$reference_spacing
  context$adaptive_layout <- built$plot$ggchord$adaptive_report
  if (isTRUE(layout$matrix)) {
    context$matrix_axis_pad_mm <- layout$matrix_axis_pad_mm
    context$matrix_solved_units <- layout$matrix_solved_units
  }
  refinement <- built$plot$ggchord$grid_refinement
  if (!is.null(refinement) && identical(context$status, "measured")) {
    context$refinement_passes <- if (refinement$status == "not_required") 0L else refinement$iterations
    context$geometry_metric_status <- switch(refinement$status,
      not_required = "measured_positions", refinement$status)
    context$converged <- if (refinement$status == "not_required") NA else refinement$status == "measured"
    context$refinement_residual <- refinement$residual
  }
  context
}

ggchord_measure_panel <- function(table, entry, range, unavailable) {
  xr <- range$x.range %||% range$x$continuous_range
  yr <- range$y.range %||% range$y$continuous_range
  if (length(xr) != 2L || length(yr) != 2L || any(!is.finite(c(xr, yr)))) return(unavailable)
  result <- tryCatch({
    pushViewport(viewport(layout = grid::grid.layout(
      length(table$heights), length(table$widths), widths = table$widths,
      heights = table$heights, respect = table$respect)))
    on.exit(popViewport(), add = TRUE)
    pushViewport(viewport(layout.pos.row = seq.int(entry$t, entry$b),
      layout.pos.col = seq.int(entry$l, entry$r)))
    on.exit(popViewport(), add = TRUE)
    size <- c(width = convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE),
      height = convertHeight(unit(1, "npc"), "mm", valueOnly = TRUE))
    lower <- grid::deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
    upper <- grid::deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
    # Also measure unconstrained available panel space (chrome-subtracted budget
    # before respect = TRUE shrinks one dimension for fixed aspect ratio).
    avail <- if (isTRUE(table$respect)) {
      local({
        popViewport(2L)
        on.exit({
          pushViewport(viewport(layout = grid::grid.layout(
            length(table$heights), length(table$widths), widths = table$widths,
            heights = table$heights, respect = table$respect)))
          pushViewport(viewport(layout.pos.row = seq.int(entry$t, entry$b),
            layout.pos.col = seq.int(entry$l, entry$r)))
        }, add = TRUE)
        pushViewport(viewport(layout = grid::grid.layout(
          length(table$heights), length(table$widths), widths = table$widths,
          heights = table$heights, respect = FALSE)))
        on.exit(popViewport(), add = TRUE)
        pushViewport(viewport(layout.pos.row = seq.int(entry$t, entry$b),
          layout.pos.col = seq.int(entry$l, entry$r)))
        on.exit(popViewport(), add = TRUE)
        c(width = convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE),
          height = convertHeight(unit(1, "npc"), "mm", valueOnly = TRUE))
      })
    } else size
    list(size = size, avail = avail, bounds = c(xmin = lower$x, xmax = upper$x,
      ymin = lower$y, ymax = upper$y) * 25.4)
  }, error = function(e) NULL)
  if (is.null(result) || any(!is.finite(result$size)) || any(result$size <= 0)) return(unavailable)
  units <- c(x = abs(unname(diff(xr))) / result$size[["width"]],
    y = abs(unname(diff(yr))) / result$size[["height"]])
  list(status = "measured", panel_mm = result$size,
    available_panel_mm = result$avail,
    respect = isTRUE(table$respect),
    canvas_mm = ggchord_render_dimensions(), panel_bounds_mm = result$bounds,
    available_canvas_mm = ggchord_render_context()$available_canvas_mm,
    x_range = xr, y_range = yr, units_per_mm = units,
    axis_units_per_inch = units * 25.4, units_per_inch = max(units) * 25.4,
    geometry_metric_status = "estimated", converged = FALSE,
    device = names(dev.cur()),
    font_conditions = "Metrics use the selected device; font fallback and embedding remain unchecked",
    basis = "Resolved gtable grid.layout panel, including null units and aspect constraints")
}

ggchord_matrix_physical_requested <- function(plot) {
  if (!isTRUE(plot$coordinates$ggchord_matrix)) return(FALSE)
  cfg <- plot$ggchord$matrix_layout
  has_phys_gap <- !is.null(cfg) && any(vapply(
    list(cfg$x_gap, cfg$y_gap, cfg$x_group_gap, cfg$y_group_gap),
    grid::is.unit, logical(1L)
  ))
  has_outer_axes <- !is.null(cfg) && identical(cfg$axis_display, "outer")
  has_tracks <- any(vapply(plot$layers, function(l) identical(l$ggchord_type, "track"), logical(1L)))
  has_grp_lbl <- any(vapply(plot$layers, function(l) identical(l$ggchord_type, "seq_group_label"), logical(1L)))
  has_phys_gap || has_outer_axes || has_tracks || has_grp_lbl
}

ggchord_physical_requested <- function(plot) {
  if (isTRUE(plot$coordinates$ggchord_matrix)) {
    return(ggchord_matrix_physical_requested(plot))
  }
  any(vapply(plot$layers, function(layer) {
    if (isTRUE(layer$ggchord_backbone_residue)) return(TRUE)
    params <- layer$ggchord_params
    if (is.null(params)) return(FALSE)
    params$type %in% c("seq", "track") || isTRUE(params$physical_layout) ||
      identical(params$gene_label_fit, "shrink") || identical(params$feature_label_fit, "shrink")
  }, logical(1)))
}

ggchord_base_gtable <- function(built, frame_only = FALSE) {
  class(built) <- setdiff(class(built), "ggchord_built")
  if (frame_only) {
    # FacetNull sizes its panel from the coordinate aspect and null units.
    # Axis, legend and margin grobs still use the original trained plot.
    # The genomic paths, text and leader grobs do not size any table cell.
    built$data <- rep(list(data.frame()), length(built$data))
    return(ggplot_gtable(ggchord_fusion_hide_guides(built)))
  }
  # Split only already-trained drawing data: retain each layer's mapping,
  # scale results, fixed styles and source ownership. Text keeps user order.
  # The original built object remains intact for diagnostics and exports.
  leaders <- list(); leader_layers <- list()
  for (i in seq_along(built$plot$layers)) {
    layer <- built$plot$layers[[i]]
    if (!identical(layer$ggchord_params$label_segment_layer, "below")) next
    data <- built$data[[i]]
    if (!is.data.frame(data) || !".component" %in% names(data)) next
    if (identical(layer$ggchord_type, "domain_label")) {
      parts <- lapply(which(lengths(data$.label_leaders) > 0L), function(j) {
        line <- data$.label_leaders[[j]]
        rows <- data[rep(j, nrow(line)), , drop = FALSE]
        rows[names(line)] <- line
        rows$.component <- line$.component %||% "leader"
        rows
      })
      lines <- ggchord_rbind_fill(parts)
      if (NROW(lines)) {
        leaders[[length(leaders) + 1L]] <- lines
        leader_layers[[length(leader_layers) + 1L]] <- layer
      }
      next
    }
    at <- data$.component %in% c("segment", "repeat_bracket", "leader")
    if (!any(at)) next
    leaders[[length(leaders) + 1L]] <- data[at, , drop = FALSE]
    leader_layers[[length(leader_layers) + 1L]] <- layer
    built$data[[i]] <- data[!at, , drop = FALSE]
  }
  if (length(leaders)) {
    built$data <- c(leaders, built$data)
    built$plot$layers <- c(leader_layers, built$plot$layers)
  }
  ggplot_gtable(ggchord_fusion_hide_guides(built))
}

ggchord_render_table <- function(built, force = FALSE, keep_built = TRUE,
    measure_provisional = TRUE) {
  previous_metrics <- .ggchord_render_state$text_metrics
  on.exit(.ggchord_render_state$text_metrics <- previous_metrics, add = TRUE)
  .ggchord_render_state$text_metrics <- ggchord_render_text_cache()
  source <- attr(built, "ggchord_source_plot")
  if (is.null(source)) source <- built$plot
  inputs <- attr(built, "ggchord_refinement_inputs")
  capacity_enabled <- FALSE
  rebuild <- function(value) {
    attr(value, "ggchord_internal_pass0_probe") <- NULL
    value$ggchord$contour_capacity_enabled <- capacity_enabled
    if (!is.null(inputs) && identical(inputs$canvas, ggchord_render_dimensions()))
      return(ggchord_build_projected(
        if (isTRUE(value$ggchord$pass0_inner_coarse)) value else NULL, value, inputs))
    ggplot_build(ggchord_render_plot_copy(value))
  }
  physical <- isTRUE(force) || !is.null(source$ggchord$layout_policy) || ggchord_physical_requested(source)
  # The native sequence coordinates size a FacetNull panel by its trained
  # ranges, aspect and table units. Skip constructing heavy panel grobs on
  # intermediate measurement passes and assemble the full gtable once at the end.
  adaptive_guides <- identical(source$ggchord$layout_policy$mode, "adaptive")
  frame_only <- physical && dev.cur() > 1L && identical(class(source$facet)[1L], "FacetNull") &&
    !adaptive_guides &&
    all(vapply(source$layers, function(layer) !is.null(layer$ggchord_type), logical(1)))
  table_context <- ggchord_render_context()
  guide_cache <- if (adaptive_guides) new.env(parent = emptyenv()) else NULL
  guided <- function(value) {
    if (adaptive_guides)
      ggchord_guide_joint_layout(value, source, candidate_cache = guide_cache)
    else list(built = value, table = ggchord_base_gtable(value, frame_only))
  }
  annotation_state <- function(built) {
    records <- built$plot$ggchord$ref$layout$annotation_positions
    if (!NROW(records)) return(NULL)
    fields <- c("PANEL", "request_id", "selected_region", "renderer", "fit_applied", "status")
    records[order(records$PANEL, records$request_id), fields, drop = FALSE]
  }
  result <- guided(built)
  built <- result$built; table <- result$table %||% ggchord_base_gtable(built)
  context <- ggchord_panel_context(table, built)
  initial <- built$plot$ggchord$ref$layout
  front_layers <- if (isTRUE(built$plot$ggchord$sequence_layout$auto_row_gap) &&
      inherits(source$coordinates, "CoordCollinear") &&
      is.null(source$coordinates$user_xlim) && is.null(source$coordinates$user_ylim) &&
      is.null(source$coordinates$collinear_segments) && ggchord_has_component(initial, "ribbon", "ribbon_polys") &&
      (isTRUE(initial$curved_backbone) || any(vapply(initial$panel_references,
        function(p) isTRUE(p$curved_backbone), logical(1))))) {
    # Only ordinary front pairs. Shared trunks, decorative tips and
    # deliberately shifted endpoints have different physical contracts.
    eligible <- Filter(function(layer) {
      p <- layer$ggchord_params
      identical(layer$ggchord_type, "ribbon") && identical(p$tip, "none") &&
        identical(p$link_branch, "none") && is.null(p$feature_position$strategy)
    }, built$plot$layers)
    vapply(eligible, function(l) l$ggchord_layer_id, character(1))
  }
  previous_was_skip <- isTRUE(built$plot$ggchord$pass0_skip_labels)
  previous_was_inner_coarse <- isTRUE(built$plot$ggchord$pass0_inner_coarse)
  initial <- NULL
  provisional_origin <- NULL
  fitted_rows <- NULL
  passes <- 0L
  evaluations <- 0L
  history <- list()
  acceleration <- list(attempted = FALSE, accepted = FALSE)
  if (physical && identical(context$status, "measured")) {
    ink <- ggchord_render_ink(built)
    frame <- ggchord_shifted_chord_frame(built, source, context, ink)
    if (!is.null(frame)) {
      context$x_range <- frame$limits$xlim
      context$y_range <- frame$limits$ylim
      context$units_per_mm <- context$units_per_mm * frame$zoom
      context$axis_units_per_inch <- context$units_per_mm * 25.4
      context$units_per_inch <- max(context$axis_units_per_inch)
    }
    relaxed_conv <- ggchord_opt("opt_relaxed_convergence", TRUE)
    tol_rel <- if (relaxed_conv) 0.01 else 0.005
    passes_allowed <- if (relaxed_conv) 5L else 10L
    # A coarse interior pass already supplies the complete outer queue
    # for sizing a plasmid panel. When it reports blocked inner lanes,
    # measure that queue before the expensive final joint search. The
    # full search below still runs at the resulting physical scale and
    # retains the ordinary measured-convergence and fallback budget.
    if (measure_provisional && previous_was_inner_coarse && !is.null(inputs) && !adaptive_guides &&
        identical(inputs$canvas, ggchord_render_dimensions()) &&
        isTRUE(source$coordinates$ggchord_circular) && is.null(context$facet_contexts) &&
        identical(ggchord_annotation_policy(source)$scenario, "plasmid") &&
        NROW(built$plot$ggchord$ref$layout$plasmid_gap_feedback)) {
      origin <- built
      # A crowded perimeter alone does not justify changing the layout.
      # Try the capacity search only when the ordinary coarse layout also
      # reports a blocked inner lane. Reuse the collected plot inputs at
      # the original measurement scale before probing the improved queue.
      if (isTRUE(built$plot$ggchord$ref$layout$contour_capacity_needed)) {
        capacity_enabled <- TRUE
        coarse <- source
        coarse$ggchord$pass0_inner_coarse <- TRUE
        evaluations <- evaluations + 1L
        candidate <- tryCatch({
          candidate_built <- ggchord_with_render_context(table_context, rebuild(coarse))
          candidate_result <- ggchord_with_render_context(table_context, guided(candidate_built))
          candidate_built <- candidate_result$built
          candidate_table <- candidate_result$table %||% ggchord_base_gtable(candidate_built)
          list(built = candidate_built, result = candidate_result, table = candidate_table,
            context = ggchord_panel_context(candidate_table, candidate_built))
        }, error = function(e) NULL)
        if (!is.null(candidate) && identical(candidate$context$status, "measured") &&
            isTRUE(candidate$built$plot$ggchord$ref$layout$contour_capacity_adjusted)) {
          built <- candidate$built; result <- candidate$result; table <- candidate$table
          context <- candidate$context
          provisional_origin <- origin
        } else capacity_enabled <- FALSE
      }
      last_input <- last_output <- NA_real_
      last_capacity <- FALSE
      for (prepass in seq_len(2L)) {
        proposed <- ggchord_ink_context(context, ink)
        coarse <- source
        coarse$ggchord$pass0_inner_coarse <- TRUE
        evaluations <- evaluations + 1L
        probe <- tryCatch({
          probe_built <- ggchord_with_render_context(proposed, rebuild(coarse))
          probe_result <- ggchord_with_render_context(proposed, guided(probe_built))
          probe_built <- probe_result$built
          probe_table <- probe_result$table %||% ggchord_base_gtable(probe_built)
          list(built = probe_built, result = probe_result, table = probe_table,
            context = ggchord_panel_context(probe_table, probe_built))
        }, error = function(e) NULL)
        if (is.null(probe) || !identical(probe$context$status, "measured")) break
        provisional_origin <- origin
        probe_context <- probe$context
        relative <- max(abs(probe_context$units_per_mm / proposed$units_per_mm - 1))
        built <- probe$built; result <- probe$result; table <- probe$table
        table_context <- proposed
        context <- probe_context
        # For a small measured correction, use the first corrected scale.
        # If the provisional queue is still contracting substantially,
        # test a second measurement and start the full search between the
        # last two scales. The subsequent ordinary measured pass accepts
        # the candidate only when its own physical residual converges.
        if (prepass == 1L && is.finite(relative) && relative <= 3 * tol_rel) break
        if (prepass == 2L && is.finite(relative) && relative > tol_rel &&
            all(is.finite(proposed$units_per_mm)) && all(proposed$units_per_mm > 0)) {
          capacity <- isTRUE(probe_built$plot$ggchord$ref$layout$contour_capacity_adjusted)
          current <- max(context$units_per_mm)
          input <- max(proposed$units_per_mm)
          delta <- input - last_input
          slope <- if (is.finite(delta) && abs(delta) > 1e-12)
            (current - last_output) / delta else NA_real_
          predicted <- if (is.finite(slope) && slope >= 0 && slope < .9)
            (current - slope * input) / (1 - slope) else NA_real_
          context$units_per_mm <- (context$units_per_mm + proposed$units_per_mm) / 2
          context$basis <- "Intermediate scale between two measured provisional queues"
          # Only extrapolate a contracting capacity-adjusted queue on a
          # circular physical scale. The ordinary final residual still
          # determines whether the proposed scale is accepted.
          if (capacity && last_capacity && is.finite(predicted) &&
              predicted >= current * .8 && predicted <= current * 1.25 &&
              diff(range(proposed$units_per_mm)) / input < 1e-6) {
            context$units_per_mm <- setNames(rep(predicted, 2L), c("x", "y"))
            context$basis <- "Extrapolated scale from two measured provisional queues"
          }
          context$axis_units_per_inch <- context$units_per_mm * 25.4
          context$units_per_inch <- max(context$axis_units_per_inch)
          context$geometry_metric_status <- "estimated"
        }
        last_input <- max(proposed$units_per_mm)
        last_output <- max(probe_context$units_per_mm)
        last_capacity <- isTRUE(probe_built$plot$ggchord$ref$layout$contour_capacity_adjusted)
      }
    }
    for (pass in seq_len(passes_allowed)) {
      # Try one scalar extrapolation only for an observed circular contraction.
      if (isTRUE(source$coordinates$ggchord_circular) && is.null(context$facet_contexts) && !acceleration$attempted &&
          is.null(acceleration$skipped_reason) &&
          length(history) >= 2L && length(context$units_per_mm) == 2L &&
          all(is.finite(context$units_per_mm)) && all(context$units_per_mm > 0) &&
          abs(diff(context$units_per_mm))/max(context$units_per_mm) < 1e-6) {
        h0 <- history[[length(history)-1L]]; h1 <- history[[length(history)]]
        delta <- h1[['input']]-h0[['input']]
        slope <- if (abs(delta) > 1e-12) (h1[['output']]-h0[['output']])/delta else NA_real_
        predicted <- if (is.finite(slope) && slope >= 0 && slope < .95)
          (h1[['output']]-slope*h1[['input']])/(1-slope) else NA_real_
        current <- max(context$units_per_mm)
        # A change of label region/renderer means the two measurements
        # straddle different layouts. When the extrapolated jump exceeds
        # the last measured step, continue with measured panel sizes.
        if (is.finite(predicted) && !stable_annotations &&
            abs(predicted - current) > abs(h1[["output"]] - h1[["input"]])) {
          acceleration$skipped_reason <- "annotation_change_beyond_measured_step"
          predicted <- NA_real_
        }
        if (is.finite(predicted) && predicted > 0 && predicted >= current*.5 && predicted <= current*3) {
          acceleration$attempted <- TRUE
          proposed <- ggchord_ink_context(context, ink)
          proposed$units_per_mm <- setNames(rep(predicted, 2L), c('x', 'y'))
          proposed$axis_units_per_inch <- proposed$units_per_mm*25.4
          proposed$units_per_inch <- predicted*25.4
          proposed$geometry_metric_status <- 'estimated'
          proposed$basis <- 'Extrapolated scale candidate; actual panel must be rebuilt and measured'
          evaluations <- evaluations+1L
          trial <- tryCatch({
            trial_built <- ggchord_with_render_context(proposed, rebuild(source))
            trial_result <- ggchord_with_render_context(proposed, guided(trial_built))
            trial_built <- trial_result$built
            trial_table <- trial_result$table %||% ggchord_base_gtable(trial_built)
            trial_context <- ggchord_panel_context(trial_table, trial_built)
            error <- if (identical(trial_context$status, 'measured'))
              max(abs(trial_context$units_per_mm/proposed$units_per_mm-1)) else Inf
            list(built = trial_built, result = trial_result, table = trial_table,
              context = trial_context, relative = error)
          }, error = function(e) list(relative = Inf, message = conditionMessage(e)))
          accepted <- is.finite(trial$relative) && trial$relative <= tol_rel &&
            identical(annotation_state(trial$built), annotation_state(built)) &&
            !identical(trial$result$report$status, 'insufficient_space')
          acceleration$accepted <- accepted
          acceleration$proposed_units_per_mm <- predicted
          acceleration$measured_relative <- trial$relative
          if (!is.null(trial$message)) acceleration$failure_message <- trial$message
          if (accepted) {
            built <- trial$built; result <- trial$result; table <- trial$table
            table_context <- proposed
            context <- trial$context
            context$refinement_residual <- trial$relative
            context$converged <- TRUE; context$geometry_metric_status <- 'measured'
            passes <- evaluations
            break
          }
        }
      }
      input <- ggchord_ink_context(context, ink)
      if (length(fitted_rows)) {
        if (length(input$facet_contexts)) {
          for (j in seq_along(fitted_rows)) input$facet_contexts[[j]]$bent_row_gap <- fitted_rows[[j]]
        } else input$bent_row_gap <- fitted_rows[[1L]]
      }
      # Discrete callout slots can alternate between two tight viewports.
      # After the measured residual changes sign, retain space that fits the
      # labels. The next measured gtable must still meet the usual tolerance.
      if (isTRUE(source$coordinates$ggchord_circular) &&
          identical(source$coordinates$fit, "labels") && is.null(input$facet_contexts) &&
          is.null(source$coordinates$user_xlim) && is.null(source$coordinates$user_ylim) &&
          length(history) >= 2L) {
        residual <- vapply(history, function(h) h[["output"]] - h[["input"]], numeric(1))
        input$contain_panel <- any(residual > 0) && any(residual < 0)
      }
      previous_annotations <- annotation_state(built)
      next_plot <- source
      if (!is.null(frame)) next_plot$ggchord$measured_chord_frame <- frame$limits
      # Native expansion is added after limit selection. Do not feed it back
      # into the next pass as additional spare space on the transverse axis.
      if (inherits(built$plot$coordinates, "CoordCollinear") &&
          any(built$plot$coordinates$expand))
        input$unexpanded_limits <- built$plot$coordinates$limits
      table_context <- input
      built <- tryCatch(ggchord_with_render_context(input, rebuild(next_plot)),
        ggchord_body_position_error = identity)
      if (inherits(built, "ggchord_body_position_error")) {
        if (is.null(provisional_origin)) ggchord_rethrow(built)
        # The provisional scale can enter a branch where the bodies cannot
        # fit. Retry the ordinary measured sequence from the original queue
        # with the same collected inputs and the unmodified full-search budget.
        return(ggchord_render_table(provisional_origin, force, keep_built,
          measure_provisional = FALSE))
      }
      result <- ggchord_with_render_context(input, guided(built))
      built <- result$built; table <- result$table %||% ggchord_base_gtable(built)
      context <- ggchord_panel_context(table, built)
      evaluations <- evaluations+1L
      passes <- evaluations
      if (!identical(context$status, "measured")) break
      metric <- context$facet_units_per_mm %||% context$units_per_mm
      previous <- if (isTRUE(source$coordinates$ggchord_matrix) &&
          length(context$matrix_solved_units) == 2L && all(is.finite(context$matrix_solved_units))) {
        context$matrix_solved_units
      } else {
        input$facet_units_per_mm %||% input$units_per_mm
      }
      relative <- if (identical(dim(metric), dim(previous))) max(abs(metric / previous - 1)) else Inf
      stable_annotations <- identical(previous_annotations, annotation_state(built))
      if (pass == 1L && previous_was_skip && !isTRUE(source$coordinates$ggchord_matrix)) {
        stable_annotations <- FALSE
      } else if (pass == 1L && previous_was_inner_coarse &&
          is.finite(relative) && relative <= tol_rel) {
        stable_annotations <- TRUE
      }
      # If the first measured pass returns the exact same physical render
      # context that it received, a second pass would receive identical inputs
      # and deterministically produce the identical layout and annotations.
      if (!stable_annotations && pass == 1L && !is.null(inputs) &&
          is.null(input$facet_contexts) && !adaptive_guides) {
        next_check <- ggchord_ink_context(context, ink)
        if (inherits(built$plot$coordinates, "CoordCollinear") &&
            any(built$plot$coordinates$expand))
          next_check$unexpanded_limits <- built$plot$coordinates$limits
        fp_fields <- c("status", "panel_mm", "canvas_mm", "panel_bounds_mm",
          "available_canvas_mm", "x_range", "y_range", "units_per_mm",
          "axis_units_per_inch", "units_per_inch", "layer_ink",
          "unexpanded_limits", "bent_row_gap", "contain_panel")
        if (identical(input[fp_fields], next_check[fp_fields]))
          stable_annotations <- TRUE
      }
      context$refinement_residual <- relative
      context$converged <- is.finite(relative) && relative <= tol_rel && stable_annotations
      context$geometry_metric_status <- if (isTRUE(context$converged)) "measured" else "estimated"
      if (length(context$facet_contexts)) {
        for (i in seq_along(context$facet_contexts)) {
          ok <- stable_annotations && identical(dim(metric), dim(previous)) && all(abs(metric[i, ] / previous[i, ] - 1) <= tol_rel)
          context$facet_contexts[[i]]$refinement_residual <-
            if (identical(dim(metric), dim(previous))) max(abs(metric[i, ] / previous[i, ] - 1)) else Inf
          context$facet_contexts[[i]]$converged <- ok
          context$facet_contexts[[i]]$geometry_metric_status <- if (ok) "measured" else "estimated"
        }
      }
      history <- c(history, list(c(input = max(input$units_per_mm), output = max(context$units_per_mm))))
      if (isTRUE(context$converged)) {
        if (!length(front_layers)) break
        fitted_rows <- ggchord_bent_ribbon_fit(built$plot$ggchord$ref$layout, context,
          front_layers, pass < passes_allowed, fitted_rows)
        if (!length(fitted_rows)) break
        context$converged <- FALSE
        context$geometry_metric_status <- "estimated"
      }
    }
  }
  if (length(front_layers) && identical(context$status, "measured") && !isTRUE(context$converged))
    ggchord_bent_ribbon_fit(built$plot$ggchord$ref$layout, context, front_layers,
      FALSE, fitted_rows)
  if (!physical && identical(context$status, "measured") &&
      is.null(built$plot$ggchord$grid_refinement)) {
    context$geometry_metric_status <- "not_required"
    context$converged <- NA
    if (length(context$facet_contexts)) {
      for (i in seq_along(context$facet_contexts)) {
        context$facet_contexts[[i]]$geometry_metric_status <- "not_required"
        context$facet_contexts[[i]]$converged <- NA
      }
    }
  }
  if (frame_only) table <- ggchord_with_render_context(table_context, ggchord_base_gtable(built))
  context$refinement_passes <- passes
  context$refinement_acceleration <- acceleration
  if (physical && identical(context$status, 'measured') && !isTRUE(context$converged)) warning(
    'ggchord(): physical geometry did not converge within the bounded refinement budget; geometry measurements remain estimates. Inspect diagnose_ggchord() and consider a larger canvas or revised label/guide settings.',
    call. = FALSE)
  context$adaptive_layout <- built$plot$ggchord$adaptive_report
  context$guide_layout <- result$report
  if (identical(result$report$status,"insufficient_space")) warning(
    "render_policy(): guides cannot fit the canvas and panel budget under the supplied constraints; increase width/height or revise explicit guide layout. See guide_layout diagnostics.",call.=FALSE)
  layout <- built$plot$ggchord$ref$layout
  if (!is.null(layout)) {
    layout$render_context <- context
    layout$adaptive_layout <- context$adaptive_layout
    layout$guide_layout <- context$guide_layout
    tryCatch(ggchord_annotation_finish(layout, ggchord_annotation_policy(source)),
      ggchord_annotation_error = function(error) {
        error$positions <- ggchord_panel_position_records(layout, context,
          built$layout, names(dev.cur()))
        ggchord_rethrow(error)
      })
    if (is.data.frame(layout$track_registry) && nrow(layout$track_registry)) {
      layout$track_registry$measurement_status <- context$geometry_metric_status
      if (length(context$facet_contexts) && !is.null(layout$track_registry$PANEL))
        layout$track_registry$measurement_status <- vapply(context$facet_contexts,
          `[[`, character(1), "geometry_metric_status")[layout$track_registry$PANEL]
    }
  }
  attr(table, "ggchord_render_context") <- context
  attr(table, "ggchord_render_layout") <- layout
  attr(built, "ggchord_refinement_inputs") <- NULL
  if (keep_built) attr(table, "ggchord_render_scene") <- ggchord_scene(built, layout, context)
  # Diagnostics and Fusion consume the refined build. A drawable gtable
  # need not retain the source plot, callbacks and their environments.
  if (keep_built) attr(table, "ggchord_render_built") <- built
  if (is.null(ggchord_render_context()$available_canvas_mm)) ggchord_warn_composite_keys(table)
  table
}


#' @export
#' @importFrom ggplot2 ggplot_gtable
ggplot_gtable.ggchord_built <- function(data) {

  ggchord_output_render_stage(ggchord_render_table(data, keep_built = FALSE), data)
}
