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
  base_margins_mm <- list(); panel_bounds_top <- list(); panel_meta_top <- list()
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
        event$owner_id <- id
        event$background <- grobTree(event$background, vp = viewport)
        event$foreground <- grobTree(event$foreground, vp = viewport)
        if (!is.null(event$bounds)) event$bounds <- event$bounds + rep(offset, each = 2L)
        if (!is.null(event$container_bounds)) event$container_bounds <- event$container_bounds + rep(offset, each = 2L)
        render_events[[length(render_events) + 1L]] <- event
      }
      connection_viewport <- viewport; connection_viewport$clip <- grid::viewport(clip = "inherit")$clip
      connection_grobs <- c(connection_grobs, lapply(nested$connection_grobs, function(g) {
        res <- grobTree(g, vp = connection_viewport)
        attr(res, "ggchord_owner_id") <- id
        res
      }))
      for (j in seq_along(nested$overlay_grobs)) overlay_grobs <- c(overlay_grobs,
        setNames(list(grobTree(nested$overlay_grobs[[j]], vp = viewport)),
          paste0(id, "/", names(nested$overlay_grobs)[j])))
      env_b <- ggchord_fusion_nested_envelope(child)
      panel_bounds_top[[id]] <- env_b %||% c(offset[1L], offset[1L] + dimensions[1L],
        offset[2L], offset[2L] + dimensions[2L])
      panel_meta_top[[id]] <- list(is_nested = TRUE,
        container_bounds = c(offset[1L], offset[1L] + dimensions[1L],
          offset[2L], offset[2L] + dimensions[2L]),
        respect = FALSE,
        panel_mm = c(width = diff(panel_bounds_top[[id]][1:2]), height = diff(panel_bounds_top[[id]][3:4])),
        avail_mm = c(width = diff(panel_bounds_top[[id]][1:2]), height = diff(panel_bounds_top[[id]][3:4])))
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
    base_margins_mm[[id]] <- ggchord_fusion_built_margin_mm(built)
    panel_bounds_top[[id]] <- bounds
    panel_meta_top[[id]] <- list(is_nested = FALSE,
      container_bounds = c(center[1L] - dimensions[1L] / 2, center[1L] + dimensions[1L] / 2,
        center[2L] - dimensions[2L] / 2, center[2L] + dimensions[2L] / 2),
      respect = isTRUE(context$respect),
      panel_mm = context$panel_mm,
      avail_mm = context$available_panel_mm %||% context$panel_mm)
    render_events[[length(render_events) + 1L]] <- list(panel_id = id, owner_id = id,
      background = backgrounds[[id]], foreground = foregrounds[[id]], bounds = bounds,
      container_bounds = c(center[1]-dimensions[1]/2, center[1]+dimensions[1]/2,
        center[2]-dimensions[2]/2, center[2]+dimensions[2]/2))
    panel_rows[[id]] <- data.frame(panel_id=id,side="area",
      coordinate=if(character_panel) "alignment" else if (!genomic_panel) "cartesian" else
        if (isTRUE(layout$matrix)) "matrix" else if(isTRUE(layout$sankey_projected)) "sankey" else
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
  # Pack 3B: L2 panel inner-boundary alignment followed by L3/L5 entity alignment.
  # Fast path: skip completely with 0 extra rebuilds when align_panels == "none"
  # and neither align_rows nor align_cols is requested.
  panel_alignment_report <- list(mode = "none", iterations = 0L, max_residual_mm = 0, converged = TRUE)
  entity_alignment_report <- list()
  rebuild_counts <- setNames(integer(length(rectangles)), names(rectangles))
  if (inherits(x$fusion_areas, "ggchord_fusion_grid")) {
    ap_mode <- x$fusion_areas$align_panels %||% "none"
    ar_spec <- x$fusion_areas$align_rows
    ac_spec <- x$fusion_areas$align_cols
    needs_align <- !identical(ap_mode, "none") ||
      (!is.null(ar_spec) && nrow(ar_spec) > 0L) ||
      (!is.null(ac_spec) && nrow(ac_spec) > 0L)
    if (needs_align) {
      top_ids <- vapply(names(x$panels), function(k) ggchord_fusion_path_ids(k)[1L], character(1L))
      grid_cells <- ggchord_fusion_grid_cells(x$fusion_areas, top_ids)
      grid_cells <- grid_cells[grid_cells$key %in% names(panel_bounds_top), , drop = FALSE]
      align_state <- new.env(parent = emptyenv())
      align_state$x <- x
      align_state$rectangles <- rectangles
      align_state$area <- area
      align_state$shift <- shift
      align_state$origin <- origin
      align_state$on_error <- on_error
      align_state$panels <- panels
      align_state$measured_leaves <- measured_leaves
      align_state$backgrounds <- backgrounds
      align_state$foregrounds <- foregrounds
      align_state$render_events <- render_events
      align_state$panel_rows <- panel_rows
      align_state$diagnostics <- diagnostics
      align_state$obstacle_parts <- obstacle_parts
      align_state$nested_results <- nested_results
      align_state$instances <- instances
      align_state$sources <- sources
      align_state$connection_grobs <- connection_grobs
      align_state$overlay_grobs <- overlay_grobs
      align_state$working_plots <- setNames(lapply(names(x$panels), function(k) x$panels[[k]]$plot), names(x$panels))
      align_state$base_margins_mm <- base_margins_mm
      align_state$extra_margins_mm <- setNames(rep(list(c(0, 0, 0, 0)), length(panel_bounds_top)), names(panel_bounds_top))
      align_state$panel_bounds <- panel_bounds_top
      align_state$panel_meta <- panel_meta_top
      align_state$rebuild_counts <- rebuild_counts

      # Step 1: L2 inner panel boundary coordination (before L5 measurement; re-solves Pack 3A Matrix!)
      panel_alignment_report <- ggchord_fusion_align_panels(align_state, ap_mode, grid_cells)
      # Step 2: L3/L5 entity & reference-domain alignment
      entity_alignment_report <- ggchord_fusion_align_entities(align_state, ar_spec, ac_spec, grid_cells, ap_mode)

      panels <- align_state$panels
      measured_leaves <- align_state$measured_leaves
      backgrounds <- align_state$backgrounds
      foregrounds <- align_state$foregrounds
      render_events <- align_state$render_events
      panel_rows <- align_state$panel_rows
      diagnostics <- align_state$diagnostics
      obstacle_parts <- align_state$obstacle_parts
      nested_results <- align_state$nested_results
      instances <- align_state$instances
      sources <- align_state$sources
      connection_grobs <- align_state$connection_grobs
      overlay_grobs <- align_state$overlay_grobs
      rebuild_counts <- align_state$rebuild_counts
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
      panel_alignment = panel_alignment_report,
      entity_alignment = entity_alignment_report,
      panel_rebuilds = rebuild_counts,
      allow_overlap = isTRUE(x$allow_overlap), device = names(dev.cur()),
      font_conditions = "Selected device metrics; fallback and embedding have not been inspected"))
  list(grob = grob, export = export, panel_registry = panels, measured_leaves = measured_leaves,
    ribbon_mapped = ribbon_mapped, nested = nested_results,
    render_events = render_events, connection_grobs = connection_grobs, overlay_grobs = overlay_grobs)
}
