# Render once inside final panel containers; never freeze a previous-size image.
ggchord_fusion_clone_layers <- function(plot) {
  plot$layers <- lapply(plot$layers,function(layer) {
    copy <- ggproto(NULL,layer)
    copy$geom <- ggproto(NULL,layer$geom)
    copy$stat <- ggproto(NULL,layer$stat)
    copy$position <- ggproto(NULL,layer$position)
    copy
  })
  plot
}

ggchord_fusion_native_table <- function(plot, limit = NULL) {
  built <- ggchord_fusion_build_leaf(plot)
  cells <- built$plot$ggchord_alignment
  layout <- if (!is.null(cells)) ggchord_alignment_layout(built, cells)
  table <- ggchord_output_render_stage(ggplot_gtable(ggchord_fusion_hide_guides(built)))
  context <- ggchord_panel_context(table, built)
  compact <- ggchord_magnify_compact_cells(table, built, context, limit)
  if (!is.null(compact)) {
    table <- compact
    context <- ggchord_panel_context(table, built)
  }
  if (is.null(built$plot$ggchord$grid_refinement) && identical(context$status, "measured")) {
    context$geometry_metric_status <- "measured_positions; glyph_fit_at_draw"
    context$converged <- TRUE
  }
  attr(table, "ggchord_render_context") <- context
  attr(table, "ggchord_render_layout") <- layout
  attr(table, "ggchord_render_built") <- built
  table
}

ggchord_build_fusion_core <- function(x, on_error = NULL, root = NULL) {
  canvas <- c(width=convertWidth(unit(1,"npc"),"mm",TRUE),
    height=convertHeight(unit(1,"npc"),"mm",TRUE))
  origin <- grid::deviceLoc(unit(0,"npc"),unit(0,"npc"),valueOnly=TRUE)
  origin <- c(origin$x,origin$y)*25.4
  registered <- x
  collected <- list(boxes=list())
  if (identical(x$fusion_guides,"collect")) {
    collected <- ggchord_fusion_collect_guides(x, partial = !is.null(on_error))
    x <- collected$plot
  }
  for (scope in x$scope_scales) {
    if (any(!scope$layers %in% names(x$ribbons)))
      ggchord_stop("Fusion: scale_for() must select root ribbon layers")
  }
  ribbon_mapped <- root$mapped %||% lapply(x$ribbons, function(layer) {
    tryCatch(ggchord_fusion_input(layer), error = function(e)
      ggchord_fusion_layer_error(layer, "mapped", e, on_error))
  })
  originals <- x
  x <- ggchord_fusion_subset_ribbons(originals, names(Filter(Negate(is.null), ribbon_mapped)))
  styles <- if (!is.null(root)) {
    root$styles
  } else if (is.null(on_error)) {
    ggchord_fusion_build_styles(x)
  } else {
    tryCatch(ggchord_fusion_build_styles(x), error = identity)
  }
  if (inherits(styles, "error")) {
    # Retry only after a joint build fails. Keep the layers that still train
    # together so valid ribbons retain their shared scale and guides.
    selected <- character()
    styles <- ggchord_fusion_build_styles(ggchord_fusion_subset_ribbons(originals, selected))
    for (id in names(x$ribbons)) {
      trial <- ggchord_fusion_subset_ribbons(originals, c(selected, id))
      built <- tryCatch(ggchord_fusion_build_styles(trial), error = identity)
      if (inherits(built, "error")) {
        ggchord_fusion_layer_error(x$ribbons[[id]], "mapped", built, on_error)
      } else {
        selected <- c(selected, id)
        styles <- built
      }
    }
    x <- ggchord_fusion_subset_ribbons(originals, selected)
  }
  ribbon_mapped <- ribbon_mapped[names(x$ribbons)]
  # A residue-level alternative changes child panels, not the root Link
  # declarations or their trained styles. Re-measure shared guide allocation,
  # but retain the mapped endpoints and native style build.
  root <- list(mapped = ribbon_mapped, styles = styles)
  styles <- ggchord_fusion_measure_styles(x, styles)
  styles <- ggchord_fusion_shared_guides(styles,collected$boxes,x,canvas)
  styles$report$local_guides <- collected$retained
  guide_size <- if (styles$side == "none") c(0, 0) else if (styles$side != "multiple")
    styles$sizes[styles$side, ] else apply(styles$sizes, 2, max)
  budget <- ggchord_fusion_guide_budget(canvas, styles$sizes)
  area <- budget$area; shift <- budget$shift
  guide_boxes <- lapply(names(styles$guides), function(side) {
    size <- styles$sizes[side, ]
    xy <- switch(side, right = c(canvas[1]-size[1]/2, shift[2]+area[2]/2),
      left = c(size[1]/2, shift[2]+area[2]/2),
      top = c(shift[1]+area[1]/2, canvas[2]-size[2]/2),
      bottom = c(shift[1]+area[1]/2, size[2]/2))
    data.frame(side = side, xmin = xy[1]-size[1]/2, xmax = xy[1]+size[1]/2,
      ymin = xy[2]-size[2]/2, ymax = xy[2]+size[2]/2, width_mm = size[1], height_mm = size[2])
  })
  guide_boxes <- ggchord_rbind_fill(guide_boxes) %||% data.frame()
  tolerance <- sqrt(.Machine$double.eps) * max(canvas)
  if (min(area) <= 0 || (nrow(guide_boxes) && any(
      guide_boxes$xmin < -tolerance | guide_boxes$ymin < -tolerance |
      guide_boxes$xmax > canvas[1] + tolerance | guide_boxes$ymax > canvas[2] + tolerance))) ggchord_stop(
    "Fusion: canvas cannot contain required cross-panel guides; increase width/height or set explicit guide layout")
  if (nrow(guide_boxes) > 1L) for (i in seq_len(nrow(guide_boxes))) for (j in seq_len(i-1L)) {
    a <- guide_boxes[i, ]; b <- guide_boxes[j, ]
    if (min(a$xmax, b$xmax) > max(a$xmin, b$xmin) && min(a$ymax, b$ymax) > max(a$ymin, b$ymin))
      ggchord_stop("Fusion: cross-panel guide boxes overlap under the explicit layout; enlarge the canvas or revise guide layout")
  }
  styles$report$candidate_bounds <- styles$report$bounds
  styles$report$bounds <- if (!nrow(guide_boxes)) data.frame() else data.frame(
    guide = paste0("guide-box-", guide_boxes$side), xmin_mm = guide_boxes$xmin,
    xmax_mm = guide_boxes$xmax, ymin_mm = guide_boxes$ymin, ymax_mm = guide_boxes$ymax,
    overflow = FALSE)
  rectangles <- ggchord_fusion_rectangles(x, area)
  chosen <- ggchord_fusion_residue_levels(registered, rectangles, area, shift)
  if (chosen$changed) return(ggchord_build_fusion_core(chosen$plot, on_error, root))
  x$zooms <- chosen$plot$zooms
  # A short overview and detail share a physical scale constraint. Measure
  # automatic character details first when needed, keeping each built table
  # for drawing in the original stacking order and for coordinate export.
  tables <- new.env(parent = emptyenv())
  native_table <- function(id) {
    if (!exists(id, tables, inherits = FALSE)) {
      view <- x$panels[[id]]$plot
      targets <- Filter(function(zoom) identical(zoom$mode, "auto") &&
        identical(zoom$from_key, id) && ggchord_character_plot(x$panels[[zoom$to_key]]$plot), x$zooms)
      limit <- NULL
      coord <- view$coordinates
      default_grid <- inherits(view, "ggchord_grid_plot") && identical(coord$ratio, 1) &&
        is.null(coord$limits$x) && is.null(coord$limits$y) &&
        isFALSE(coord$expand) && identical(coord$clip, "on")
      if (length(targets) && ggchord_character_plot(view) &&
          (default_grid || isTRUE(coord$default))) {
        widths <- vapply(targets, function(zoom) {
          child <- tryCatch(native_table(zoom$to_key), error = function(e) NULL)
          if (is.null(child)) return(Inf)
          ctx <- attr(child, "ggchord_render_context")
          abs(ctx$panel_mm[[1L]] / diff(ctx$x_range))
        }, numeric(1))
        if (any(is.finite(widths))) limit <- min(widths) * .75
      }
      rect <- rectangles[[id]]
      dimensions <- c(diff(rect[1:2]), diff(rect[3:4])) * area
      center <- c(mean(rect[1:2]), mean(rect[3:4])) * area + shift
      pushViewport(grid::viewport(x = center[1], y = center[2], width = dimensions[1],
        height = dimensions[2], default.units = "mm"))
      on.exit(popViewport())
      tables[[id]] <- tryCatch(ggchord_with_render_context(list(available_canvas_mm = dimensions),
        ggchord_fusion_native_table(ggchord_fusion_clone_layers(view), limit)), error = identity)
    }
    table <- tables[[id]]
    if (inherits(table, "error")) ggchord_rethrow(table)
    table
  }
  panels <- list(); panel_rows <- list(); instances <- list(); diagnostics <- list()
  backgrounds <- list(); foregrounds <- list(); nested_results <- list(); sources <- list()
  measured_leaves <- list()
  render_events <- list(); connection_grobs <- list(); overlay_grobs <- list(); obstacle_parts <- list()
  for (id in names(rectangles)) {
    panel_path <- ggchord_fusion_path_ids(id)
    spec <- x$panels[[id]]; rect <- rectangles[[id]]
    dimensions <- c(diff(rect[1:2]),diff(rect[3:4]))*area
    center <- c(mean(rect[1:2]),mean(rect[3:4]))*area+shift
    viewport <- grid::viewport(x=center[1],y=center[2],width=dimensions[1],height=dimensions[2],
      default.units="mm",clip="off",name=paste0("fusion-",id))
    panel_error <- function(e) {
      if (is.null(on_error)) {
        if (inherits(e, "ggchord_annotation_error") && NROW(e$positions))
          e$positions$view_path <- lapply(e$positions$view_path, function(path)
            c(panel_path, path))
        ggchord_rethrow(e)
      }
      on_error(panel_path, e)
      NULL
    }
    if (inherits(spec$plot, "ggchord_fusion")) {
      child_error <- if (!is.null(on_error)) function(path, error, layer_id = NULL)
        on_error(c(panel_path, path), error, layer_id)
      nested <- tryCatch(local({
        pushViewport(viewport)
        on.exit(popViewport())
        ggchord_build_fusion(spec$plot, child_error, nested = TRUE)
      }), error = panel_error)
      if (is.null(nested)) next
      offset <- center - dimensions / 2
      child <- ggchord_fusion_nested_export(nested$export, id, offset)
      nested_results[[id]] <- list(export = child)
      obstacle_parts[[id]] <- child$routing_obstacles[child$routing_obstacles$kind != "container", , drop = FALSE]
      for (key in names(nested$panel_registry)) {
        full <- paste0(id, "/", key)
        if (full %in% names(panels) || full %in% names(x$panels)) ggchord_stop("Fusion: nested panel path collision: ", full)
        panel <- nested$panel_registry[[key]]
        panel$context$panel_bounds_mm <- panel$context$panel_bounds_mm + rep(offset, each = 2L)
        panels[[full]] <- panel
      }
      container <- data.frame(panel_id = id, side = "area", coordinate = "fusion", is_container = TRUE,
        container_xmin = offset[1], container_xmax = offset[1] + dimensions[1],
        container_ymin = offset[2], container_ymax = offset[2] + dimensions[2],
        panel_xmin = offset[1], panel_xmax = offset[1] + dimensions[1],
        panel_ymin = offset[2], panel_ymax = offset[2] + dimensions[2],
        measurement = "measured_nested_composition", geometry_metric_status = "nested", converged = TRUE)
      panel_rows[[id]] <- ggchord_rbind_fill(list(container, child$panels))
      instances[[id]] <- child$instances
      diagnostics[[id]] <- list(panel_id = id, canvas_mm = dimensions, nested = TRUE,
        guide_layout = child$metadata$guide_layout, panel_layout = child$metadata$panel_layout,
        plot_decoration = child$metadata$plot_decoration, content_bounds_mm = child$metadata$content_bounds_mm,
        composition_guide_bounds_mm = child$metadata$guide_bounds_mm)
      for (key in names(child$diagnostics)) {
        diagnostic <- child$diagnostics[[key]]
        diagnostic$panel_id <- paste0(id, "/", key)
        if (!is.null(diagnostic$render_context$panel_bounds_mm))
          diagnostic$render_context$panel_bounds_mm <- diagnostic$render_context$panel_bounds_mm + rep(offset, each = 2L)
        diagnostics[[paste0(id, "/", key)]] <- diagnostic
      }
      sources[[id]] <- nested$export$source_data
      for (event in nested$render_events) {
        if (!is.null(event$panel_id)) event$panel_id <- paste0(id, "/", event$panel_id)
        event$background <- grobTree(event$background, vp = viewport)
        event$foreground <- grobTree(event$foreground, vp = viewport)
        if (!is.null(event$bounds)) event$bounds <- event$bounds + rep(offset, each = 2L)
        if (!is.null(event$container_bounds)) event$container_bounds <- event$container_bounds + rep(offset, each = 2L)
        render_events[[length(render_events) + 1L]] <- event
      }
      connection_viewport <- viewport; connection_viewport$clip <- grid::viewport(clip = "inherit")$clip
      connection_grobs <- c(connection_grobs, lapply(nested$connection_grobs, function(g) grobTree(g, vp = connection_viewport)))
      for (j in seq_along(nested$overlay_grobs)) overlay_grobs <- c(overlay_grobs,
        setNames(list(grobTree(nested$overlay_grobs[[j]], vp = viewport)),
          paste0(id, "/", names(nested$overlay_grobs)[j])))
      next
    }
    if (!is.null(spec$plot$ggchord$magnify_scale_failure)) next
    if (id %in% names(panels)) ggchord_stop("Fusion: nested panel path collision: ", id)
    # Clone build-local ggproto state without serializing quosure/data-function
    # environments: a teaching environment can contain many unrelated plots.
    character_panel <- ggchord_character_plot(spec$plot)
    genomic_panel <- ggchord_sequence_plot(spec$plot)
    plot <- if (genomic_panel) ggchord_render_plot_copy(spec$plot) else spec$plot
    table <- tryCatch(if (!genomic_panel) native_table(id) else local({
      pushViewport(viewport)
      on.exit(popViewport())
      plot <- ggchord_fusion_clone_layers(plot)
      ggchord_with_render_context(list(available_canvas_mm = dimensions), {
        prev_p0 <- .ggchord_render_state$pass0_probe
        .ggchord_render_state$pass0_probe <- TRUE
        on.exit(.ggchord_render_state$pass0_probe <- prev_p0, add = TRUE)
        built <- ggplot_build(plot)
        .ggchord_render_state$pass0_probe <- prev_p0
        ggchord_output_render_stage(ggchord_render_table(built), built)
      })
    }), error = panel_error)
    if (is.null(table)) next
    # Guide bounds are measured while the actual child viewport is active.
    local({
      pushViewport(viewport)
      on.exit(popViewport())
      obstacle_parts[[id]] <<- ggchord_fusion_guide_obstacles(table, id, origin)
    })
    context <- attr(table,"ggchord_render_context")
    if (!identical(context$status, "measured")) {
      panel_error(simpleError(paste0("Fusion panel '", id, "': actual panel measurement unavailable")))
      next
    }
    if (is.null(context$panel_bounds_mm) && length(context$facet_contexts)) {
      b <- do.call(rbind, lapply(context$facet_contexts, `[[`, "panel_bounds_mm"))
      context$panel_bounds_mm <- c(min(b[, 1L]), max(b[, 2L]), min(b[, 3L]), max(b[, 4L]))
    }
    context$device_panel_bounds_mm <- context$panel_bounds_mm
    context$panel_bounds_mm <- context$panel_bounds_mm - rep(origin, each = 2L)
    layout <- attr(table,"ggchord_render_layout")
    built <- attr(table,"ggchord_render_built")
    attr(table, "ggchord_render_built") <- NULL
    ggchord_output_capture_build(plot, built, layout)
    panels[[id]] <- ggchord_scene(built, layout, context)
    panels[[id]]$seq_data <- panels[[id]]$seq_data %||% spec$plot$ggchord$data$seq_data
    panels[[id]]$guides <- ggchord_diagnostic_guides(table, dimensions)
    panels[[id]]$magnify_scale_status <- spec$plot$ggchord$magnify_scale_status
    attr(table, "ggchord_render_scene") <- NULL
    measured_leaves[[id]] <- panels[[id]]
    if (!is.null(layout))
      obstacle_parts[[paste0(id, "/text")]] <- ggchord_fusion_text_obstacles(panels[[id]], id)
    sources[[id]] <- built$plot$ggchord_alignment %||% spec$plot$ggchord$sources
    backgrounds[[id]] <- grobTree(ggchord_canvas_background(plot),
      ggchord_fusion_partition(ggchord_clear_table_paper(table), TRUE), vp = viewport)
    foregrounds[[id]] <- grobTree(ggchord_fusion_partition(table,FALSE),vp=viewport)
    bounds <- context$panel_bounds_mm
    render_events[[length(render_events) + 1L]] <- list(panel_id = id, background = backgrounds[[id]],
      foreground = foregrounds[[id]], bounds = bounds,
      container_bounds = c(center[1]-dimensions[1]/2, center[1]+dimensions[1]/2,
        center[2]-dimensions[2]/2, center[2]+dimensions[2]/2))
    panel_rows[[id]] <- data.frame(panel_id=id,side="area",
      coordinate=if(character_panel) "alignment" else if (!genomic_panel) "cartesian" else
        if (isTRUE(layout$dotplot)) "dotplot" else if(isTRUE(layout$sankey_projected)) "sankey" else
        if(isTRUE(layout$radial_projected)) "radial" else if(isTRUE(spec$plot$coordinates$ggchord_circular)) "circular" else
        if(isTRUE(layout$collinear)) "collinear" else "chord",
      container_xmin=center[1]-dimensions[1]/2,container_xmax=center[1]+dimensions[1]/2,
      container_ymin=center[2]-dimensions[2]/2,container_ymax=center[2]+dimensions[2]/2,
      panel_xmin=bounds[1],panel_xmax=bounds[2],panel_ymin=bounds[3],panel_ymax=bounds[4],
      measurement=context$status,geometry_metric_status=context$geometry_metric_status,
      converged=context$converged,stringsAsFactors=FALSE)
    d <- layout$display_instances
    if (is.null(d)) d <- data.frame(instance_id = layout$seqs %||% character(),
      seq_id = layout$seqs %||% character(), key = layout$seqs %||% character())
    d$panel_id <- rep(id, nrow(d))
    instances[[id]] <- d
    # Report actual gtable guide bounds without claiming arbitrary label collision coverage.
    guide_at <- which(grepl("^guide-box",table$layout$name) &
      !vapply(table$grobs,inherits,logical(1),"zeroGrob"))
    guide_bounds <- lapply(guide_at,function(at) {
      g <- table$grobs[[at]]
      c(width=convertWidth(grobWidth(g),"mm",TRUE),height=convertHeight(grobHeight(g),"mm",TRUE))
    })
    oversized <- any(vapply(guide_bounds,function(size) any(size>dimensions),logical(1)))
    if (oversized) panel_error(simpleError(
      paste0("Fusion panel '", id, "': guides exceed its container")))
    diagnostics[[id]] <- list(panel_id=id,canvas_mm=dimensions,render_context=context,
      adaptive_layout=context$adaptive_layout,guide_layout=context$guide_layout,
      label_fit=ggchord_label_fit_diagnostics(layout),label_visibility=ggchord_label_visibility(layout),
      guide_sizes_mm=guide_bounds,guide_overflow=oversized,collision_status="not globally measured")
  }
  # Align single-sequence marginal collinear tracks directly to a dotplot panel
  # sharing the same grid column (horizontal track) or row (vertical track).
  if (inherits(x$fusion_areas, "ggchord_fusion_grid") && !length(x$ribbons) && !length(x$zooms)) {
    dot_ids <- Filter(function(id) {
      p <- panels[[id]]
      id %in% names(rectangles) && !is.null(p) && isTRUE(p$layout$dotplot) &&
        is.null(p$layout$facet_layout) && !any(unlist(p$layout$free_axes))
    }, names(panels))
    for (col_id in intersect(names(panels), names(rectangles))) {
      col_panel <- panels[[col_id]]
      if (is.null(col_panel) || !isTRUE(col_panel$layout$collinear) ||
          !is.null(col_panel$layout$facet_layout) || isTRUE(col_panel$layout$curved_backbone) ||
          length(col_panel$layout$seqs) != 1L) next
      spec_plot <- x$panels[[col_id]]$plot
      if (!is.null(spec_plot$coordinates$ratio)) next
      seq_axis <- col_panel$layout$seq_axis %||% spec_plot$coordinates$collinear_seq_axis %||% "horizontal"
      horizontal <- identical(seq_axis, "horizontal")
      vertical <- identical(seq_axis, "vertical")
      if (!horizontal && !vertical) next
      if (horizontal && !is.null(spec_plot$coordinates$user_xlim)) next
      if (vertical && !is.null(spec_plot$coordinates$user_ylim)) next
      col_rect <- rectangles[[col_id]]
      target_axis <- if (horizontal) "x" else "y"
      matched_dot <- NULL
      for (dot_id in dot_ids) {
        dot_rect <- rectangles[[dot_id]]
        same_span <- if (horizontal) {
          abs(col_rect[1L] - dot_rect[1L]) < 1e-6 && abs(col_rect[2L] - dot_rect[2L]) < 1e-6
        } else {
          abs(col_rect[3L] - dot_rect[3L]) < 1e-6 && abs(col_rect[4L] - dot_rect[4L]) < 1e-6
        }
        if (!same_span) next
        dot_axis <- panels[[dot_id]]$layout$axis_layout
        dot_axis <- dot_axis[dot_axis$axis == target_axis, , drop = FALSE]
        if (nrow(dot_axis) != 1L) next
        if (identical(dot_axis$seq_id[1L], col_panel$layout$seqs[1L]) &&
            isTRUE(dot_axis$length[1L] == unname(col_panel$layout$sequence_reference$lens[1L])) &&
            isTRUE(dot_axis$orientation[1L] == unname(col_panel$layout$sequence_reference$orientation[1L]))) {
          matched_dot <- list(id = dot_id, axis = dot_axis)
          break
        }
      }
      if (is.null(matched_dot)) next
      dot_panel <- panels[[matched_dot$id]]
      dot_axis <- matched_dot$axis
      idx <- if (horizontal) 1:2 else 3:4
      d_range <- if (horizontal) dot_panel$context$x_range else dot_panel$context$y_range
      d_bounds <- dot_panel$context$panel_bounds_mm[idx]
      t1 <- d_bounds[1L] + (dot_axis$min[1L] - d_range[1L]) / diff(d_range) * diff(d_bounds)
      t2 <- d_bounds[1L] + (dot_axis$max[1L] - d_range[1L]) / diff(d_range) * diff(d_bounds)
      arc <- col_panel$layout$seq_arcs[[1L]]
      b_span <- range(arc[[target_axis]], na.rm = TRUE)
      mp <- col_panel$context$panel_bounds_mm[idx]
      u1 <- (t1 - mp[1L]) / diff(mp)
      u2 <- (t2 - mp[1L]) / diff(mp)
      if (!all(is.finite(c(u1, u2, b_span))) || u1 <= 0.005 || u2 >= 0.995 ||
          (u2 - u1) <= 0.1 || diff(b_span) <= 0) next
      data_per_u <- diff(b_span) / (u2 - u1)
      new_lim <- c(b_span[1L] - u1 * data_per_u, b_span[1L] + (1 - u1) * data_per_u)
      aligned_plot <- ggchord_render_plot_copy(spec_plot)
      orig_coord <- aligned_plot$coordinates
      aligned_coord <- new_ggchord_coord(
        CoordCollinear,
        rotation = orig_coord$rotation %||% 0,
        ratio = orig_coord$ratio,
        xlim = if (horizontal) new_lim else orig_coord$limits$x,
        ylim = if (vertical) new_lim else orig_coord$limits$y,
        expand = orig_coord$expand %||% FALSE,
        clip = "off",
        fit = orig_coord$fit %||% "geometry",
        user_xlim = if (horizontal) new_lim else orig_coord$user_xlim,
        user_ylim = if (vertical) new_lim else orig_coord$user_ylim
      )
      aligned_coord$ggchord_collinear <- TRUE
      for (field in c("collinear_align", "collinear_anchor", "collinear_segments",
          "collinear_segment_gap_mm", "collinear_seq_axis", "geometry_options"))
        aligned_coord[[field]] <- orig_coord[[field]]
      aligned_plot$coordinates <- aligned_coord
      dimensions <- c(diff(col_rect[1:2]), diff(col_rect[3:4])) * area
      center <- c(mean(col_rect[1:2]), mean(col_rect[3:4])) * area + shift
      viewport <- grid::viewport(x = center[1L], y = center[2L], width = dimensions[1L],
        height = dimensions[2L], default.units = "mm", clip = "off", name = paste0("fusion-", col_id))
      rebuilt_table <- tryCatch(local({
        pushViewport(viewport)
        on.exit(popViewport())
        p_copy <- ggchord_fusion_clone_layers(aligned_plot)
        ggchord_with_render_context(list(available_canvas_mm = dimensions), {
          prev_p0 <- .ggchord_render_state$pass0_probe
          .ggchord_render_state$pass0_probe <- TRUE
          on.exit(.ggchord_render_state$pass0_probe <- prev_p0, add = TRUE)
          b_obj <- ggplot_build(p_copy)
          .ggchord_render_state$pass0_probe <- prev_p0
          ggchord_output_render_stage(ggchord_render_table(b_obj), b_obj)
        })
      }), error = function(e) NULL)
      if (is.null(rebuilt_table)) next
      new_ctx <- attr(rebuilt_table, "ggchord_render_context")
      if (!identical(new_ctx$status, "measured")) next
      new_ctx$device_panel_bounds_mm <- new_ctx$panel_bounds_mm
      new_ctx$panel_bounds_mm <- new_ctx$panel_bounds_mm - rep(origin, each = 2L)
      new_layout <- attr(rebuilt_table, "ggchord_render_layout")
      new_built <- attr(rebuilt_table, "ggchord_render_built")
      attr(rebuilt_table, "ggchord_render_built") <- NULL
      panels[[col_id]] <- ggchord_scene(new_built, new_layout, new_ctx)
      panels[[col_id]]$seq_data <- panels[[col_id]]$seq_data %||% spec_plot$ggchord$data$seq_data
      panels[[col_id]]$guides <- ggchord_diagnostic_guides(rebuilt_table, dimensions)
      measured_leaves[[col_id]] <- panels[[col_id]]
      obstacle_parts[[paste0(col_id, "/text")]] <- ggchord_fusion_text_obstacles(panels[[col_id]], col_id)
      backgrounds[[col_id]] <- grobTree(ggchord_canvas_background(aligned_plot),
        ggchord_fusion_partition(ggchord_clear_table_paper(rebuilt_table), TRUE), vp = viewport)
      foregrounds[[col_id]] <- grobTree(ggchord_fusion_partition(rebuilt_table, FALSE), vp = viewport)
      new_bounds <- new_ctx$panel_bounds_mm
      ev_idx <- which(vapply(render_events, function(e) identical(e$panel_id, col_id), logical(1)))
      if (length(ev_idx) == 1L) {
        render_events[[ev_idx]]$background <- backgrounds[[col_id]]
        render_events[[ev_idx]]$foreground <- foregrounds[[col_id]]
        render_events[[ev_idx]]$bounds <- new_bounds
      }
      panel_rows[[col_id]]$panel_xmin <- new_bounds[1L]
      panel_rows[[col_id]]$panel_xmax <- new_bounds[2L]
      panel_rows[[col_id]]$panel_ymin <- new_bounds[3L]
      panel_rows[[col_id]]$panel_ymax <- new_bounds[4L]
      diagnostics[[col_id]]$render_context <- new_ctx
    }
  }
  # Align external ggplot2 panel row centers in physical millimetres to a
  # horizontal coord_collinear() reference panel (G08).
  if (inherits(x$fusion_areas, "ggchord_fusion_grid") && !is.null(x$fusion_areas$align_rows)) {
    align_map <- x$fusion_areas$align_rows
    ggchord_check_fusion_align_rows(align_map, names(x$panels))
    # A successful row alignment requires a single straight reference frame
    # and a single external Cartesian panel whose row centres are identifiable.
    alignment_skip <- function(target_id, ref_id, reason) {
      warning("Fusion align_rows: cannot align '", target_id, "' to '", ref_id,
        "': ", reason, call. = FALSE)
      diagnostics[[target_id]]$alignment_status <<- "skipped"
      diagnostics[[target_id]]$alignment_reason <<- reason
      FALSE
    }
    eligible <- vapply(names(align_map), function(target_id) {
      ref_id <- unname(align_map[[target_id]])
      ref_panel <- panels[[ref_id]]
      target_panel <- panels[[target_id]]
      if (is.null(ref_panel) || is.null(target_panel) ||
          !target_id %in% names(rectangles) || !ref_id %in% names(rectangles))
        return(alignment_skip(target_id, ref_id, "panel measurements are unavailable"))
      if (!isTRUE(ref_panel$layout$collinear) || isTRUE(ref_panel$layout$curved_backbone) ||
          !is.null(ref_panel$layout$facet_layout) ||
          !identical(ref_panel$layout$seq_axis %||%
            x$panels[[ref_id]]$plot$coordinates$collinear_seq_axis %||% "horizontal", "horizontal"))
        return(alignment_skip(target_id, ref_id, "reference must use un-faceted straight horizontal sequences"))
      if (inherits(x$panels[[target_id]]$plot, "ggchord") ||
          length(target_panel$context$facet_contexts) ||
          length(target_panel$built$layout$panel_params) != 1L)
        return(alignment_skip(target_id, ref_id, "target must be a single external ggplot2 panel"))
      coord <- x$panels[[target_id]]$plot$coordinates
      # A fixed aspect or a transformed/reversed y coordinate can make a
      # simple vertical range incompatible with the requested row positions.
      if (!identical(class(coord)[1L], "CoordCartesian") || !is.null(coord$ratio) ||
          (coord$reverse %||% "none") %in% c("y", "xy") ||
          !is.null(coord$limits$y))
        return(alignment_skip(target_id, ref_id, "target y coordinate or fixed aspect cannot be changed safely"))
      seqs <- ref_panel$layout$seqs
      if (length(seqs) < 2L)
        return(alignment_skip(target_id, ref_id, "reference must contain at least two rows"))
      sc <- target_panel$built$layout$panel_scales_y[[1L]]
      if (is.null(sc))
        return(alignment_skip(target_id, ref_id, "target has no y scale"))
      if (inherits(sc, "ScaleDiscretePosition")) {
        if (length(setdiff(sc$get_limits(), seqs)))
          return(alignment_skip(target_id, ref_id, "target contains categories absent from reference"))
      } else {
        if (!identical(sc$get_transformation()$name, "identity"))
          return(alignment_skip(target_id, ref_id, "target uses a non-identity y scale"))
        centres <- unlist(lapply(target_panel$built$data, function(d)
          c(d$y, d$yend)), use.names = FALSE)
        centres <- centres[is.finite(centres)]
        if (!all(vapply(seq_along(seqs), function(y) any(abs(centres - y) < 1e-8), logical(1))))
          return(alignment_skip(target_id, ref_id, "numeric target must contain row centres 1 through the reference row count"))
      }
      TRUE
    }, logical(1))
    align_map <- align_map[eligible]
    # First harmonize reference panel top/bottom margins when a target panel has
    # taller x-axis labels or headers, so reference rows always fit inside every
    # target panel's inner plot region.
    ref_groups <- split(names(align_map), unname(align_map))
    for (ref_id in names(ref_groups)) {
      ref_panel <- panels[[ref_id]]
      if (is.null(ref_panel) || !ref_id %in% names(rectangles) ||
          !isTRUE(ref_panel$layout$collinear) || isTRUE(ref_panel$layout$curved_backbone) ||
          !is.null(ref_panel$layout$facet_layout)) next
      tgt_ids <- intersect(ref_groups[[ref_id]], names(panels))
      if (!length(tgt_ids)) next
      ref_pb <- ref_panel$context$panel_bounds_mm[3:4]
      tgt_pbs <- do.call(rbind, lapply(tgt_ids, function(tid) panels[[tid]]$context$panel_bounds_mm[3:4]))
      common_bot <- max(c(ref_pb[1L], tgt_pbs[, 1L]), na.rm = TRUE)
      common_top <- min(c(ref_pb[2L], tgt_pbs[, 2L]), na.rm = TRUE)
      extra_b <- max(0, common_bot - ref_pb[1L])
      extra_t <- max(0, ref_pb[2L] - common_top)
      if ((extra_b > 0.3 || extra_t > 0.3) && (common_top - common_bot) > 10) {
        ref_spec <- x$panels[[ref_id]]$plot
        ref_copy <- ggchord_render_plot_copy(ref_spec)
        attr(ref_copy, "ggchord_collected_inputs") <- NULL
        cur_m <- ggchord_theme_element(ref_copy, "plot.margin")
        m_mm <- if (inherits(cur_m, "unit") && length(cur_m) == 4L) {
          vapply(seq_len(4L), function(k) grid::convertUnit(cur_m[k], "mm", valueOnly = TRUE), numeric(1))
        } else c(2, 2, 2, 2)
        ref_copy <- ref_copy + ggplot2::theme(
          plot.margin = ggplot2::margin(m_mm[1L] + extra_t, m_mm[2L], m_mm[3L] + extra_b, m_mm[4L], unit = "mm")
        )
        ref_rect <- rectangles[[ref_id]]
        ref_dims <- c(diff(ref_rect[1:2]), diff(ref_rect[3:4])) * area
        ref_ctr  <- c(mean(ref_rect[1:2]), mean(ref_rect[3:4])) * area + shift
        ref_vp   <- grid::viewport(x = ref_ctr[1L], y = ref_ctr[2L], width = ref_dims[1L],
          height = ref_dims[2L], default.units = "mm", clip = "off",
          name = paste0("fusion-", ref_id))
        rebuilt_ref <- tryCatch(local({
          pushViewport(ref_vp)
          on.exit(popViewport())
          p_copy <- ggchord_fusion_clone_layers(ref_copy)
          ggchord_with_render_context(list(available_canvas_mm = ref_dims), {
            prev_p0 <- .ggchord_render_state$pass0_probe
            .ggchord_render_state$pass0_probe <- TRUE
            on.exit(.ggchord_render_state$pass0_probe <- prev_p0, add = TRUE)
            b_obj <- ggplot_build(p_copy)
            .ggchord_render_state$pass0_probe <- prev_p0
            ggchord_output_render_stage(ggchord_render_table(b_obj), b_obj)
          })
        }), error = function(e) NULL)
        if (!is.null(rebuilt_ref)) {
          rc <- attr(rebuilt_ref, "ggchord_render_context")
          if (identical(rc$status, "measured")) {
            rc$device_panel_bounds_mm <- rc$panel_bounds_mm
            rc$panel_bounds_mm <- rc$panel_bounds_mm - rep(origin, each = 2L)
            rl <- attr(rebuilt_ref, "ggchord_render_layout")
            rb <- attr(rebuilt_ref, "ggchord_render_built")
            attr(rebuilt_ref, "ggchord_render_built") <- NULL
            panels[[ref_id]] <- ggchord_scene(rb, rl, rc)
            panels[[ref_id]]$seq_data <- panels[[ref_id]]$seq_data %||% ref_spec$ggchord$data$seq_data
            panels[[ref_id]]$guides <- ggchord_diagnostic_guides(rebuilt_ref, ref_dims)
            measured_leaves[[ref_id]] <- panels[[ref_id]]
            obstacle_parts[[paste0(ref_id, "/text")]] <- ggchord_fusion_text_obstacles(panels[[ref_id]], ref_id)
            backgrounds[[ref_id]] <- grobTree(ggchord_canvas_background(ref_copy),
              ggchord_fusion_partition(ggchord_clear_table_paper(rebuilt_ref), TRUE), vp = ref_vp)
            foregrounds[[ref_id]] <- grobTree(ggchord_fusion_partition(rebuilt_ref, FALSE), vp = ref_vp)
            nb <- rc$panel_bounds_mm
            ev_idx <- which(vapply(render_events, function(e) identical(e$panel_id, ref_id), logical(1)))
            if (length(ev_idx) == 1L) {
              render_events[[ev_idx]]$background <- backgrounds[[ref_id]]
              render_events[[ev_idx]]$foreground <- foregrounds[[ref_id]]
              render_events[[ev_idx]]$bounds <- nb
            }
            panel_rows[[ref_id]]$panel_xmin <- nb[1L]
            panel_rows[[ref_id]]$panel_xmax <- nb[2L]
            panel_rows[[ref_id]]$panel_ymin <- nb[3L]
            panel_rows[[ref_id]]$panel_ymax <- nb[4L]
            diagnostics[[ref_id]]$render_context <- rc
          }
        }
      }
    }
    for (target_id in names(align_map)) {
      ref_id <- unname(align_map[[target_id]])
      ref_panel <- panels[[ref_id]]
      target_panel <- panels[[target_id]]
      seqs <- ref_panel$layout$seqs
      n_seq <- length(seqs)
      y_data <- unname(ref_panel$layout$sequence_reference$y[seqs])
      ref_yr <- ref_panel$context$y_range
      ref_pb <- ref_panel$context$panel_bounds_mm[3:4]
      if (!all(is.finite(c(y_data, ref_yr, ref_pb))) || diff(ref_yr) <= 0 || diff(ref_pb) <= 0) {
        alignment_skip(target_id, ref_id, "reference row measurements are unavailable")
        next
      }
      row_mm <- ref_pb[1L] + (y_data - ref_yr[1L]) / diff(ref_yr) * diff(ref_pb)
      # Verify uniform linear spacing across rows so a Cartesian y-axis can match every row
      lin_mm <- seq(row_mm[1L], row_mm[n_seq], length.out = n_seq)
      if (max(abs(row_mm - lin_mm)) > 0.25) {
        alignment_skip(target_id, ref_id, "reference rows are not uniformly spaced")
        next
      }
      tgt_pb <- target_panel$context$panel_bounds_mm[3:4]
      if (!all(is.finite(tgt_pb)) || diff(tgt_pb) <= 0) {
        alignment_skip(target_id, ref_id, "target row measurements are unavailable")
        next
      }
      u_top <- (row_mm[1L] - tgt_pb[1L]) / diff(tgt_pb)
      u_bot <- (row_mm[n_seq] - tgt_pb[1L]) / diff(tgt_pb)
      if (!all(is.finite(c(u_top, u_bot))) || abs(u_top - u_bot) < 1e-4) {
        alignment_skip(target_id, ref_id, "reference row span cannot be measured in target")
        next
      }
      if (u_bot < -0.02 || u_top > 1.02) {
        alignment_skip(target_id, ref_id, "reference rows fall outside the target inner plot region")
        next
      }
      y_lo <- 1
      y_hi <- as.numeric(n_seq)
      slope <- (y_hi - y_lo) / (u_top - u_bot)
      ylim_new <- c(y_lo - u_bot * slope, y_lo + (1 - u_bot) * slope)
      spec_plot <- x$panels[[target_id]]$plot
      aligned_plot <- ggchord_fusion_clone_layers(spec_plot)
      aligned_plot$scales <- aligned_plot$scales$clone()
      tgt_y_scale <- target_panel$built$layout$panel_scales_y[[1L]]
      is_disc <- inherits(tgt_y_scale, "ScaleDiscretePosition")
      if (is_disc) {
        new_y_sc <- if (aligned_plot$scales$has_scale("y")) {
          sc_y <- aligned_plot$scales$get_scales("y")$clone()
          sc_y$limits <- rev(seqs)
          sc_y$expand <- c(0, 0)
          sc_y
        } else {
          ggplot2::scale_y_discrete(limits = rev(seqs), expand = c(0, 0))
        }
        aligned_plot$scales$add(new_y_sc)
      } else {
        new_y_sc <- if (aligned_plot$scales$has_scale("y")) {
          sc_y <- aligned_plot$scales$get_scales("y")$clone()
          sc_y$expand <- c(0, 0)
          sc_y
        } else {
          ggplot2::scale_y_continuous(expand = c(0, 0))
        }
        aligned_plot$scales$add(new_y_sc)
      }
      # Keep the target's declared x limits, reversal, clipping and expansion
      # when assigning the measured y limits.
      orig_coord <- aligned_plot$coordinates
      aligned_plot$coordinates <- ggplot2::coord_cartesian(
        xlim = orig_coord$limits$x, ylim = ylim_new,
        expand = orig_coord$expand %||% TRUE, clip = orig_coord$clip %||% "on",
        reverse = orig_coord$reverse %||% "none")
      tgt_rect <- rectangles[[target_id]]
      dimensions <- c(diff(tgt_rect[1:2]), diff(tgt_rect[3:4])) * area
      center <- c(mean(tgt_rect[1:2]), mean(tgt_rect[3:4])) * area + shift
      viewport <- grid::viewport(x = center[1L], y = center[2L], width = dimensions[1L],
        height = dimensions[2L], default.units = "mm", clip = "off",
        name = paste0("fusion-", target_id))
      rebuilt_table <- tryCatch(local({
        pushViewport(viewport)
        on.exit(popViewport())
        ggchord_with_render_context(list(available_canvas_mm = dimensions),
          ggchord_fusion_native_table(aligned_plot))
      }), error = function(e) NULL)
      if (is.null(rebuilt_table)) {
        alignment_skip(target_id, ref_id, "target rebuild failed")
        next
      }
      new_ctx <- attr(rebuilt_table, "ggchord_render_context")
      if (!identical(new_ctx$status, "measured")) {
        alignment_skip(target_id, ref_id, "target panel could not be measured")
        next
      }
      new_ctx$device_panel_bounds_mm <- new_ctx$panel_bounds_mm
      new_ctx$panel_bounds_mm <- new_ctx$panel_bounds_mm - rep(origin, each = 2L)
      new_layout <- attr(rebuilt_table, "ggchord_render_layout")
      new_built <- attr(rebuilt_table, "ggchord_render_built")
      # Check actual rendered row positions after the final table was measured.
      # A changed axis or panel size can invalidate the initial affine estimate.
      aligned_scale <- new_built$layout$panel_scales_y[[1L]]
      row_y <- if (is_disc) aligned_scale$map(seqs) else rev(seq_len(n_seq))
      projected <- new_built$plot$coordinates$transform(
        data.frame(x = rep(mean(new_ctx$x_range), n_seq), y = row_y),
        new_built$layout$panel_params[[1L]])
      pb <- new_ctx$panel_bounds_mm[3:4]
      actual_mm <- pb[1L] + projected$y * diff(pb)
      if (!all(is.finite(actual_mm)) || max(abs(actual_mm - row_mm)) > .25) {
        alignment_skip(target_id, ref_id, "final measured row centres do not align")
        next
      }
      attr(rebuilt_table, "ggchord_render_built") <- NULL
      panels[[target_id]] <- ggchord_scene(new_built, new_layout, new_ctx)
      panels[[target_id]]$guides <- ggchord_diagnostic_guides(rebuilt_table, dimensions)
      measured_leaves[[target_id]] <- panels[[target_id]]
      backgrounds[[target_id]] <- grobTree(ggchord_canvas_background(aligned_plot),
        ggchord_fusion_partition(ggchord_clear_table_paper(rebuilt_table), TRUE), vp = viewport)
      foregrounds[[target_id]] <- grobTree(ggchord_fusion_partition(rebuilt_table, FALSE), vp = viewport)
      new_bounds <- new_ctx$panel_bounds_mm
      ev_idx <- which(vapply(render_events, function(e) identical(e$panel_id, target_id), logical(1)))
      if (length(ev_idx) == 1L) {
        render_events[[ev_idx]]$background <- backgrounds[[target_id]]
        render_events[[ev_idx]]$foreground <- foregrounds[[target_id]]
        render_events[[ev_idx]]$bounds <- new_bounds
      }
      panel_rows[[target_id]]$panel_xmin <- new_bounds[1L]
      panel_rows[[target_id]]$panel_xmax <- new_bounds[2L]
      panel_rows[[target_id]]$panel_ymin <- new_bounds[3L]
      panel_rows[[target_id]]$panel_ymax <- new_bounds[4L]
      diagnostics[[target_id]]$render_context <- new_ctx
      diagnostics[[target_id]]$aligned_to <- ref_id
      diagnostics[[target_id]]$alignment_status <- "aligned"
    }
  }
  containers <- lapply(render_events, function(e) {
    if (is.null(e$panel_id) || is.null(e$container_bounds)) return(NULL)
    b <- e$container_bounds
    data.frame(panel_id = e$panel_id, kind = "container", xmin = b[1], xmax = b[2],
      ymin = b[3], ymax = b[4], measurement = "resolved_container")
  })
  if (nrow(guide_boxes)) obstacle_parts[["composition-guide"]] <- data.frame(panel_id = "",
    kind = "guide", guide_boxes[c("xmin", "xmax", "ymin", "ymax")], measurement = "composition_guide")
  obstacles <- unique(ggchord_rbind_fill(c(containers, obstacle_parts))) %||% data.frame()
  connection_rows <- list()
  fronts <- list()
  paths <- list()
  ribbons <- list()
  grid_lines <- list()
  # The measured leaf registry is fixed from here through root links.
  endpoint_lookup <- new.env(parent = emptyenv())
  for (i in seq_along(x$ribbons)) {
    layer <- x$ribbons[[i]]
    input <- ribbon_mapped[[layer$id]]
    if (!is.null(layer$capture)) {
      layer$capture$mapped <- input
      layer$capture$statistic <- input
    }
    incomplete <- ggchord_fusion_incomplete(input, layer$required)
    if (any(incomplete) && !layer$na.rm)
      warning("Fusion layer '", layer$id, "': omitted ", sum(incomplete), " incomplete relationship row(s)", call. = FALSE)
    for (row in seq_len(nrow(input))) {
      record <- input[row, , drop = FALSE]
      report <- record
      report$panel_path <- list(ggchord_fusion_selector(record, "panel_path"))
      report$panel_path2 <- list(ggchord_fusion_selector(record, "panel_path2"))
      report$layer_id <- layer$id
      report$composition_id <- ""
      source_row <- (record[[".source_row"]] %||% record[["source_row"]] %||% row)[1L]
      report$source_row <- source_row
      report$link_geom <- layer$kind
      report$component_type <- "relationship"
      if (!"source_members" %in% names(report)) report$source_members <- list(source_row)
      if (incomplete[row]) {
        selected <- tryCatch({
          for (side in c("q", "s")) {
            selector <- ggchord_fusion_endpoint_selectors(record, side, "Fusion link")
            if (!is.null(selector$panel) && !selector$panel %in% names(panels))
              ggchord_stop("Fusion link: unknown leaf panel '", selector$panel, "'")
            required <- layer$required[endsWith(layer$required, "2") == (side == "s")]
            if (!ggchord_fusion_incomplete(record, required))
              ggchord_fusion_endpoint(panels, record, side, layer$id, source_row, layer$kind,
                if (side == "q") layer$location_type else layer$location_type2,
                lookup = endpoint_lookup)
          }
          TRUE
        }, error = function(e) ggchord_fusion_layer_error(layer, "geometry", e, on_error))
        report$retained <- FALSE
        report$reason <- if (isTRUE(selected)) "missing_input" else "geometry_failed"
        connection_rows[[length(connection_rows) + 1L]] <- report
        next
      }
      connection <- tryCatch({
        q <- ggchord_fusion_endpoint(panels, record, "q", layer$id, source_row, layer$kind,
          layer$location_type, lookup = endpoint_lookup)
        s <- ggchord_fusion_endpoint(panels, record, "s", layer$id, source_row, layer$kind,
          layer$location_type2, lookup = endpoint_lookup)
        if (q$panel == s$panel) ggchord_stop("Fusion: links require distinct panels")
        if (!is.null(record$domain_type) && !is.na(record$domain_type) &&
            !identical(as.character(record$domain_type), q$domain_type))
          ggchord_stop("Fusion link: domain_type disagrees with query panel domain_type")
        if (!is.null(record$domain_type2) && !is.na(record$domain_type2) &&
            !identical(as.character(record$domain_type2), s$domain_type))
          ggchord_stop("Fusion link: domain_type2 disagrees with subject panel domain_type")
        ggchord_check_character_origin(q, s, "Fusion link")
        if (identical(q$entity, s$entity))
          ggchord_fusion_reference_match(q, s, "Fusion link")
        if (layer$kind == "ribbon") {
          record$strand <- q$strand
          record$strand2 <- s$strand
          direction <- ggchord_reference_direction(record, "Fusion ribbon")
          q_dir <- if (q$start != q$end) sign(q$end - q$start) else if (identical(q$strand, "-")) -1 else 1
          s_dir <- if (s$start != s$end) sign(s$end - s$start) else if (identical(s$strand, "-")) -1 else 1
          if (is.finite(direction) && q_dir * s_dir != direction) {
            if (!s$strand %in% c("+", "-")) s[c("start", "end")] <- s[c("end", "start")]
            else if (!q$strand %in% c("+", "-")) q[c("start", "end")] <- q[c("end", "start")]
          }
          report$strand <- q$strand
          report$strand2 <- s$strand
          report$reference_direction <- direction
        }
        qf <- ggchord_fusion_front(panels[[q$panel]], q)
        sf <- ggchord_fusion_front(panels[[s$panel]], s)
        query <- ggchord_alignment_facing_front(qf, sf, panels[[q$panel]])
        sf <- ggchord_alignment_facing_front(sf, qf, panels[[s$panel]])
        qf <- query
        path <- if (layer$kind == "link") ggchord_fusion_point_path(qf, sf, layer$route, layer$curvature) else
          ggchord_fusion_path(qf, sf, if (layer$route == "straight") 0 else layer$curvature)
        style <- styles$data[[i]][row, , drop = FALSE]
        normals <- attr(path, "endpoint_normals")
        row_fronts <- lapply(c("q", "s"), function(prefix) {
          endpoint <- if (prefix == "q") q else s
          front <- if (prefix == "q") qf else sf
          front$endpoint <- prefix
          front$panel_id <- endpoint$panel
          front$instance_id <- endpoint$instance
          front$seq_id <- endpoint$entity
          front$layer_id <- layer$id
          front$composition_id <- ""
          front$source_row <- source_row
          front$facet_key <- rep(list(endpoint$facet_key), nrow(front))
          front$units <- "mm"
          front$domain_type <- endpoint$domain_type
          front$control_normal_x <- normals[prefix, 1L]
          front$control_normal_y <- normals[prefix, 2L]
          front
        })
        d <- data.frame(x = path[, 1L], y = path[, 2L], fill = style$fill %||% NA_character_,
          colour = style$colour, alpha = style$alpha, linewidth = style$linewidth,
          linetype = style$linetype, layer_id = layer$id, composition_id = "",
          source_row = source_row, units = "mm", component_type = "relationship",
          link_geom = layer$kind)
        gp <- gpar(fill = alpha(d$fill[1L], style$alpha),
          col = alpha(style$colour, style$alpha), lwd = style$linewidth * ggplot2::.pt,
          lty = style$linetype, lineend = layer$fixed$lineend %||%
            if (layer$kind == "link") "round" else "butt",
          linejoin = layer$fixed$linejoin %||% "round", linemitre = layer$fixed$linemitre %||% 10)
        grob <- if (layer$kind == "link")
          grid::linesGrob(d$x, d$y, default.units = "mm", gp = gp, arrow = layer$fixed$arrow) else
          grid::pathGrob(d$x, d$y, default.units = "mm", rule = layer$fixed$rule %||% "evenodd", gp = gp)
        report$route <- layer$route
        report$qpanel <- q$panel
        report$spanel <- s$panel
        report$instance_id <- q$instance
        report$instance_id2 <- s$instance
        report$panel_path <- list(ggchord_fusion_path_ids(q$panel))
        report$panel_path2 <- list(ggchord_fusion_path_ids(s$panel))
        report$facet <- list(q$facet_key)
        report$facet2 <- list(s$facet_key)
        report$domain_type <- q$domain_type
        report$domain_type2 <- s$domain_type
        report$retained <- TRUE
        report$reason <- NA_character_
        list(fronts = row_fronts, path = d, grob = grob, report = report)
      }, error = function(e) ggchord_fusion_layer_error(layer, "geometry", e, on_error))
      if (is.null(connection)) {
        report$retained <- FALSE
        report$reason <- "geometry_failed"
      } else {
        fronts <- c(fronts, connection$fronts)
        paths[[length(paths) + 1L]] <- connection$path
        ribbons[[length(ribbons) + 1L]] <- connection$grob
        if (layer$kind == "link") for (front in connection$fronts) {
          # A vertical exit has already left the source row. Do not reveal
          # the connection through a different or repeated display row.
          if (is.null(front$cell_half_height_mm) || front$normal_y != 0) next
          id <- front$panel_id
          trace <- list(grob = connection$grob, edge = c(front$x, front$y),
            direction = front$normal_x, row = front$local_y, half = front$cell_half_height_mm)
          grid_lines[[id]] <- c(grid_lines[[id]], list(trace))
        }
        report <- connection$report
      }
      connection_rows[[length(connection_rows) + 1L]] <- report
    }
  }
  zooms <- do.call(c, unname(lapply(x$zooms, function(layer) {
    if (identical(layer$mode, "auto")) {
      target <- panels[[layer$to_key]]
      layer$omitted_observations <- target$layout$instance_omissions
      layer$scale_inheritance <- target$magnify_scale_status
    }
    tryCatch({
      parts <- ggchord_render_zoom(layer, panels, endpoint_lookup)
      if (!is.null(layer$capture))
        layer$capture$mapped <- ggchord_rbind_fill(lapply(parts, `[[`, "region"))
      parts
    }, error = function(e) {
      if (is.null(on_error)) ggchord_rethrow(e)
      if (!is.null(layer$capture)) layer$capture$geometry_error <- conditionMessage(e)
      on_error(character(), e, layer$id)
      NULL
    })
  })))
  guide_grobs <- lapply(seq_len(nrow(guide_boxes)), function(i) {
    b <- guide_boxes[i, ]
    grobTree(styles$guides[[b$side]], vp = grid::viewport(
      x = mean(c(b$xmin, b$xmax)), y = mean(c(b$ymin, b$ymax)),
      width = b$width_mm, height = b$height_mm, default.units = "mm"))
  })
  guide <- do.call(grobTree, guide_grobs)
  overlaps <- list()
  ids <- names(rectangles)
  for (i in seq_along(ids)) for (j in seq_len(i - 1L)) {
    a <- rectangles[[i]]; b <- rectangles[[j]]
    box <- c(max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]), min(a[4], b[4]))
    if (box[1] >= box[2] || box[3] >= box[4]) next
    box <- box * rep(area, each = 2L) + rep(shift, each = 2L)
    overlaps[[length(overlaps) + 1L]] <- data.frame(under = ids[j], over = ids[i],
      xmin = box[1], xmax = box[2], ymin = box[3], ymax = box[4], units = "mm",
      policy = "explicit_allow; later panel paints over earlier panel")
  }
  connection_grobs <- c(ribbons, lapply(zooms, `[[`, "grob"), connection_grobs)
  overlay_grobs <- c(overlay_grobs, do.call(c, unname(lapply(zooms, `[[`, "overlay"))))
  render_events[[length(render_events) + 1L]] <- list(panel_id = NULL,
    background = nullGrob(), foreground = guide, bounds = NULL)
  overlap_mode <- isTRUE(x$allow_overlap) || any(vapply(nested_results,
    function(n) nrow(n$export$overlaps) > 0L, logical(1)))
  if (length(grid_lines) && !overlap_mode) render_events <- ggchord_fusion_grid_lines(render_events, grid_lines)
  grob <- ggchord_fusion_render_events(render_events, connection_grobs, overlay_grobs, canvas, overlap_mode)
  bind <- function(rows) if(length(rows)) ggchord_rbind_fill(rows) else data.frame()
  child_tables <- function(name) lapply(nested_results, function(n) n$export[[name]])
  combine <- function(rows, name) bind(c(rows, child_tables(name)))
  export <- list(
    panels = bind(panel_rows), instances = bind(instances), overlaps = combine(overlaps, "overlaps"),
    connections = combine(connection_rows, "connections"), fronts = combine(fronts, "fronts"),
    paths = combine(paths, "paths"),
    residue_cells = combine(lapply(names(panels)[!names(panels) %in%
      unlist(lapply(nested_results, function(n) n$export$panels$panel_id))], function(id) {
      cells <- panels[[id]]$layout$character_data
      if (!NROW(cells)) return(NULL)
      cells$panel_id <- id
      cells$panel_path <- rep(list(ggchord_fusion_path_ids(id)), nrow(cells))
      cells
    }), "residue_cells"), zoom_regions = combine(lapply(zooms, `[[`, "region"), "zoom_regions"),
    zoom_paths = combine(lapply(zooms, `[[`, "path"), "zoom_paths"), diagnostics = diagnostics,
    source_layouts = lapply(panels, `[[`, "layout"), source_data = sources,
    routing_obstacles = obstacles,
    metadata = list(canvas_mm = canvas, panel_layout = x$fusion_areas,
      coordinate_space = "composition", units = "mm",
      guide_side = styles$side, guide_size_mm = guide_size, guide_sizes_mm = styles$sizes,
      guide_bounds_mm = guide_boxes, guide_layout = styles$report, measurement = "measured",
      shared_scales = c(x$fusion_trained_scales,
        unlist(lapply(nested_results, function(n) n$export$metadata$shared_scales), recursive = FALSE)),
      allow_overlap = isTRUE(x$allow_overlap), device = names(dev.cur()),
      font_conditions = "Selected device metrics; fallback and embedding have not been inspected"))
  list(grob = grob, export = export, panel_registry = panels, measured_leaves = measured_leaves,
    ribbon_mapped = ribbon_mapped, nested = nested_results,
    render_events = render_events, connection_grobs = connection_grobs, overlay_grobs = overlay_grobs)
}
