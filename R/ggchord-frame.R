#' Set the fixed coordinate system from the layout extremes
#' @noRd
set_ggchord_coord <- function(plot, layout, axis_labels = NULL) {
  coord <- plot$coordinates
  if (!isTRUE(coord$ggchord_coord) || !length(layout$seqs)) return(plot)

  lim <- plot$ggchord$measured_chord_frame %||% switch(
    coord$fit %||% "labels",
    labels = ggchord_adaptive_limits(layout, axis_labels),
    geometry = ggchord_geometry_limits(layout),
    manual = list(xlim = coord$user_xlim, ylim = coord$user_ylim)
  )
  # Allow room for the final feature outlines, text boxes and leaders. Add a
  # modest margin along the paths so terminal annotations have breathing room.
  if (!is.null(layout$reference_spacing) && !identical(coord$fit, "manual")) {
    panels <- layout$panel_references %||% list(layout)
    along <- if (identical(layout$seq_axis, "vertical")) 2L else 1L
    for (i in 1:2) {
      key <- c("xlim", "ylim")[i]
      boxes <- unlist(lapply(panels, function(p) p$reference_spacing[[i]]$limits))
      lim[[key]] <- range(lim[[key]], boxes)
      if (i == along && isTRUE(plot$ggchord$sequence_layout$auto_row_gap))
        lim[[key]] <- lim[[key]] + c(-.04, .04) * diff(lim[[key]])
    }
  }
  # On a linear layout the transverse spacing is set in millimetres.
  # Once everything fits, keep the spare panel space: fitting this axis
  # tightly again only rescales its arbitrary native units on every rebuild.
  if (inherits(coord, "CoordCollinear") && is.null(coord$ratio) &&
      coord$collinear_seq_axis %in% c("horizontal", "vertical", "sankey") &&
      !identical(coord$fit, "manual")) {
    vertical <- identical(coord$collinear_seq_axis, "vertical") || identical(coord$sankey_axis, "y")
    axis <- if (vertical) "x" else "y"
    key <- paste0(axis, "lim")
    context <- ggchord_render_context()
    span <- unname(context$units_per_mm[axis] * context$panel_mm[if (vertical) "width" else "height"])
    if (!is.null(context$unexpanded_limits[[axis]])) span <- diff(context$unexpanded_limits[[axis]])
    if (length(span) == 1L && is.finite(span) && span > diff(lim[[key]]))
      lim[[key]] <- mean(lim[[key]]) + c(-.5, .5) * span
  }
  if (isTRUE(ggchord_render_context()$contain_panel) && isTRUE(coord$ggchord_circular)) {
    context <- ggchord_render_context()
    span <- unname(context$units_per_mm * context$panel_mm)
    if (span[1L] > diff(lim$xlim)) lim$xlim <- mean(lim$xlim) + c(-.5, .5) * span[1L]
    if (span[2L] > diff(lim$ylim)) lim$ylim <- mean(lim$ylim) + c(-.5, .5) * span[2L]
  }
  residues <- Filter(function(l) isTRUE(l$ggchord_backbone_residue) && nrow(l$data) > 0L,
    plot$layers)
  if (length(residues) && !identical(coord$fit, "manual")) {
    # A rotated tile extends up to half its diagonal beyond a point on the
    # backbone. This also gives two opposite radial spokes a drawable height.
    units <- (ggchord_render_context() %||% ggchord_estimated_render_context(layout))$units_per_mm
    size <- max(6, unlist(lapply(residues, function(l) l$aes_params$size)), na.rm = TRUE)
    margin <- units * (1.55 * size / sqrt(2))
    if (inherits(coord, "CoordCollinear") && is.null(coord$ratio)) {
      vertical <- identical(coord$collinear_seq_axis, "vertical") || identical(coord$sankey_axis, "y")
      # Fit against actual backbone centres, not the already expanded panel:
      # adding the same padding to spare space on every pass cannot converge.
      normal <- if (vertical) 1L else 2L
      key <- c("xlim", "ylim")[normal]
      axis <- c("x", "y")[normal]
      paths <- unlist(lapply(layout$panel_references %||% list(layout),
        function(panel) lapply(panel$seq_arcs, function(path) path[[axis]])))
      paths <- paths[is.finite(paths)]
      if (length(paths)) lim[[key]] <- range(lim[[key]], range(paths) + c(-1, 1) * margin[normal])
      margin[normal] <- 0
    }
    lim$xlim <- lim$xlim + c(-1, 1) * margin[1L]
    lim$ylim <- lim$ylim + c(-1, 1) * margin[2L]
  }
  xlim <- coord$user_xlim %||% lim$xlim
  ylim <- coord$user_ylim %||% lim$ylim

  resolved <- new_coord_chord(
    rotation = coord$rotation %||% 45,
    ratio = coord$ratio %||% 1,
    xlim = xlim,
    ylim = ylim,
    expand = coord$expand %||% TRUE,
    clip = coord$clip %||% "off",
    fit = coord$fit %||% "labels",
    user_xlim = coord$user_xlim,
    user_ylim = coord$user_ylim
  )
  if (isTRUE(coord$ggchord_circular)) {
    resolved <- new_ggchord_coord(
      CoordCircular,
      rotation = coord$rotation %||% 90,
      ratio = coord$ratio %||% 1,
      xlim = xlim, ylim = ylim,
      expand = coord$expand %||% FALSE,
      clip = coord$clip %||% "off",
      fit = coord$fit %||% "labels",
      user_xlim = coord$user_xlim,
      user_ylim = coord$user_ylim
    )
    resolved$ggchord_circular <- TRUE
    resolved$circular_gap <- coord$circular_gap
    resolved$circular_direction <- coord$circular_direction
  }
  if (isTRUE(coord$ggchord_collinear)) {
    resolved <- new_ggchord_coord(
      CoordCollinear, rotation = 0, ratio = coord$ratio,
      xlim = xlim, ylim = ylim, expand = coord$expand %||% FALSE,
      clip = coord$clip %||% "off", fit = coord$fit %||% "labels",
      user_xlim = coord$user_xlim, user_ylim = coord$user_ylim
    )
    resolved$ggchord_collinear <- TRUE
    for (field in c("collinear_align", "collinear_anchor",
        "collinear_segments", "collinear_segment_gap_mm", "collinear_seq_axis",
        "ggchord_sankey", "sankey_column_gap_mm", "sankey_self_links", "sankey_axis",
        "ggchord_radial", "radial_start_angle", "radial_clockwise", "radial_inner_radius")) resolved[[field]] <- coord[[field]]
  }
  plot$coordinates <- resolved
  plot
}

#' Compute tight coordinate limits for geometry only
#' @noRd
ggchord_geometry_limits <- function(layout) {
  ext <- layout$extremes
  if (is.null(ext) || !all(is.finite(c(ext$x_min, ext$x_max,
                                        ext$y_min, ext$y_max)))) {
    return(list(xlim = c(-1, 1), ylim = c(-1, 1)))
  }
  x_pad <- 0.02 * max(ext$x_max - ext$x_min, 1)
  y_pad <- 0.02 * max(ext$y_max - ext$y_min, 1)
  list(
    xlim = c(ext$x_min - x_pad, ext$x_max + x_pad),
    ylim = c(ext$y_min - y_pad, ext$y_max + y_pad)
  )
}

#' Compute coordinate limits that fit the rendered text boxes
#'
#' Instead of adding one global text-width pad on every side, this helper
#' measures the actual gene, sequence and axis label boxes and expands only
#' the sides that need it. x and y are fitted independently: `coord_fixed()`
#' preserves equal physical units without requiring a square data range. This
#' lets wide or tall rendered content use the available panel more efficiently.
#' @noRd
ggchord_adaptive_padding <- function() c(x = .05, y = .035)

ggchord_adaptive_limits <- function(layout, axis_labels = NULL) {
  ext <- layout$extremes
  if (is.null(ext) || !all(is.finite(c(ext$x_min, ext$x_max,
                                        ext$y_min, ext$y_max)))) {
    return(list(xlim = c(-1, 1), ylim = c(-1, 1)))
  }

  units_per_inch <- layout$text_units_per_inch
  if (is.null(units_per_inch) || length(units_per_inch) != 1L ||
      !is.finite(units_per_inch) || units_per_inch <= 0) {
    units_per_inch <- ggchord_device_units_per_inch(
      c(ext$x_min, ext$x_max), c(ext$y_min, ext$y_max)
    )
  }

  x_lim <- c(ext$x_min, ext$x_max)
  y_lim <- c(ext$y_min, ext$y_max)

  add_boxes <- function(b) {
    if (is.null(b) || nrow(b) == 0) return(invisible(NULL))
    x_lim <<- range(c(x_lim, b$xmin, b$xmax), na.rm = TRUE)
    y_lim <<- range(c(y_lim, b$ymin, b$ymax), na.rm = TRUE)
    invisible(NULL)
  }

  gene_labels <- ggchord_collect_gene_labels(layout)
  if (nrow(gene_labels) > 0) {
    add_boxes(ggchord_text_boxes(
      gene_labels,
      x_col = "text_x", y_col = "text_y", text_col = "text",
      angle_col = "text_angle", size_col = "size",
      hjust_col = "hjust", vjust_col = "vjust",
      units_per_inch = units_per_inch, box_padding = 0.03
    ))
  }
  seq_labels <- ggchord_layout_table(layout, "seq_labels_df", "seq_label")
  if (nrow(seq_labels) > 0) {
    add_boxes(ggchord_text_boxes(
      seq_labels,
      x_col = "text_x", y_col = "text_y", text_col = "label",
      angle_col = "text_angle", size_col = "size",
      hjust_col = "hjust", vjust_col = "vjust",
      units_per_inch = units_per_inch, box_padding = 0.03
    ))
  }
  restriction <- ggchord_layout_table(layout, "restriction_sites", "restriction_site")
  if (!is.null(restriction) && nrow(restriction) > 0L &&
      all(c(".component", "label") %in% names(restriction))) {
    restriction <- restriction[
      restriction$.component == "label" & !is.na(restriction$label),,
      drop = FALSE
    ]
    if (nrow(restriction)) {
      add_boxes(ggchord_text_boxes(
        restriction,
        x_col = "x", y_col = "y", text_col = "label",
        angle_col = "angle", size_col = "size",
        hjust_col = "hjust", vjust_col = "vjust",
        units_per_inch = units_per_inch, box_padding = 0.03
      ))
    }
  }
  if (isTRUE(layout$show_axis) && nrow(layout$axis_ticks) > 0) {
    if (is.null(axis_labels)) {
      ticks <- layout$axis_ticks
      axis_labels <- ggchord_axis_label_geometry(layout, ticks[!is.na(ticks$label), , drop = FALSE])
    }
    if (nrow(axis_labels) > 0) {
      add_boxes(ggchord_text_boxes(
        axis_labels,
        x_col = "label_x", y_col = "label_y", text_col = "label",
        angle_col = "label_angle", size_col = "size",
        hjust_col = "label_hjust", vjust_col = "label_vjust",
        units_per_inch = units_per_inch, box_padding = 0.03
      ))
    }
  }

  for (owner in layout$layer_geometry) {
    labels <- owner$domain_label
    if (!NROW(labels)) next
    labels <- labels[labels$.component == "text", , drop = FALSE]
    if (all(c("bbox_xmin", "bbox_xmax", "bbox_ymin", "bbox_ymax") %in% names(labels))) {
      add_boxes(data.frame(xmin = labels$bbox_xmin, xmax = labels$bbox_xmax,
        ymin = labels$bbox_ymin, ymax = labels$bbox_ymax))
    }
  }

  resources <- layout$circular_annotation_registry
  for (entry in list(list(data = layout$track_axes, size = 2.2),
      list(data = ggchord_layout_table(layout, "sequence_scales", "seq_scale"), size = 3))) {
    text <- entry$data
    if (!is.data.frame(text) || !nrow(text) || !"label" %in% names(text)) next
    text <- text[!is.na(text$label) & nzchar(as.character(text$label)), , drop = FALSE]
    if (!nrow(text)) next
    if (".axis_hidden" %in% names(text)) text <- text[!text$.axis_hidden, , drop = FALSE]
    for (name in c("size", "family", "fontface", "angle", "lineheight", "hjust", "vjust"))
      if (paste0(".axis_", name) %in% names(text)) text[[name]] <- text[[paste0(".axis_", name)]]
    text$text_angle <- text$angle %||% 0
    text$size <- text$size %||% entry$size
    text$hjust <- text$hjust %||% .5; text$vjust <- text$vjust %||% .5
    add_boxes(ggchord_text_boxes(text, x_col = "x", y_col = "y", text_col = "label",
      units_per_inch = units_per_inch, box_padding = .03))
  }
  if (is.data.frame(resources) && nrow(resources) &&
      all(c("side", "bbox_xmin", "bbox_xmax", "bbox_ymin",
        "bbox_ymax") %in% names(resources))) {
    outer <- resources[resources$side %in% "outer" &
      is.finite(resources$bbox_xmin) &
      is.finite(resources$bbox_xmax) &
      is.finite(resources$bbox_ymin) &
      is.finite(resources$bbox_ymax), , drop = FALSE]
    if (nrow(outer)) add_boxes(data.frame(
      xmin = outer$bbox_xmin, xmax = outer$bbox_xmax,
      ymin = outer$bbox_ymin, ymax = outer$bbox_ymax
    ))
  }

  # Rounded feature callouts and bold enzyme fragments extend slightly beyond
  # the bare text metrics. Keep a modest physical-looking safety margin so a
  # dense annotation perimeter shrinks the map instead of clipping its last row.
  padding <- ggchord_adaptive_padding()
  x_pad <- padding[["x"]] * max(diff(x_lim), 1)
  y_pad <- padding[["y"]] * max(diff(y_lim), 1)

  list(
    xlim = c(x_lim[1] - x_pad, x_lim[2] + x_pad),
    ylim = c(y_lim[1] - y_pad, y_lim[2] + y_pad)
  )
}

#' Fully prepare a ggchord plot and return it (compute layout, rename ribbon
#' mappings, attach scales, set coordinates). The layout is cached on the plot
#' (and on the shared reference environment) during preparation. Used by the
#' callers that need a fully prepared ggplot object.
#' @noRd
prepare_ggchord_plot <- function(plot, prepared_inputs = FALSE) {
  if (!prepared_inputs) {
    ggchord_validate_annotation_policy(plot)
    ggchord_check_theme_elements(plot$theme)
  }
  if (isTRUE(plot$coordinates$ggchord_dotplot)) return(ggchord_prepare_dotplot(plot))
  if (!prepared_inputs) plot <- ggchord_prepare_geometry_inputs(plot)
  layout <- compute_chord_geometry_prepared(plot)
  new_layers <- plot$layers
  track_axes <- list()
  for (i in seq_along(plot$layers)) {
    lyr <- plot$layers[[i]]
    if (is.null(lyr$ggchord_type)) next
    lyr$ggchord_resolved_input <- ggchord_restore_instance_data(
      layout$layer_inputs[[lyr$ggchord_layer_id]][[lyr$ggchord_type]], layout$display_instances)
    geometry <- extract_ggchord_layer_data(lyr, layout)
    if (identical(lyr$ggchord_type, "domain_label")) {
      lyr$ggchord_params$label_segment_layer <- "below"
      geometry <- geometry[!geometry$.component %in% c("leader", "repeat_bracket"), , drop = FALSE]
    }
    if (identical(lyr$ggchord_type, "track")) {
      axis <- geometry$.component %in% c("track_axis_line", "track_axis_tick", "track_axis_text", "track_axis_title")
      if (any(axis)) {
        track_axes[[lyr$ggchord_layer_id]] <- geometry[axis, , drop = FALSE]
        geometry <- geometry[!axis, , drop = FALSE]
      }
    }
    if (isTRUE(lyr$ggchord_params$user_feature_fill)) geometry$feature_fill_explicit <- NULL
    flow <- ggchord_ribbon_flow(lyr, geometry, layout, plot)
    lyr <- flow$layer; geometry <- flow$data
    if (identical(lyr$ggchord_type, "gene_poly") && nrow(geometry)) {
      for (field in c(".shape_part", ".shape_paint")) {
        if (is.null(geometry[[field]])) geometry[[field]] <- rep(NA_character_, nrow(geometry))
      }
    }
    # An absent component can have no column prototype in the public layout.
    # Draw its empty build-local layer without evaluating nonexistent x/text
    # mappings. Keep the source layer and exported component unchanged.
    empty <- is.data.frame(geometry) && !nrow(geometry)
    new_layers[[i]] <- if (empty) reconstruct_layer(lyr, geometry, mapping = aes()) else
      ggchord_draw_layer(lyr, geometry, lyr$ggchord_resolved_input)
    if (lyr$ggchord_type %in% c("gene_poly", "restriction_site")) {
      fields <- c(names(lyr$aes_params), names(lyr$ggchord_input_mapping))
      aliases <- lyr$ggchord_key_aliases
      new_layers[[i]]$geom_params$body_style_explicit <-
        intersect(c("fill", "colour"), c(fields, names(aliases)[aliases %in% fields]))
    }
    if (!empty && identical(lyr$ggchord_type, "gene_poly") &&
        ggchord_circular_arrow_band(isTRUE(plot$coordinates$ggchord_circular),
          lyr$ggchord_params$feature_role)) {
      new_layers[[i]]$geom_params$arrow_key$fixed_body_width <- TRUE
    }
    if (empty) new_layers[[i]]$inherit.aes <- FALSE
    # Domain geometry already owns its final panel, including explicit repeats.
    if (!is.null(layout$facet_keys)) new_layers[[i]]$layout <- NULL

  }
  plot$layers <- new_layers
  if (!is.null(layout$facet_keys)) {
    plot$facet <- ggchord_precomputed_facet(plot$facet, layout$facet_layout)
  }
  has_feature <- any(vapply(plot$layers, function(x) {
    "feature_fill" %in% names(x$mapping)
  }, logical(1)))
  has_feature_shape <- any(vapply(plot$layers, function(x) {
    "feature_shape" %in% names(ggchord_effective_mapping(x))
  }, logical(1)))
  has_gene <- any(vapply(plot$layers, function(x) {
    "gene_fill" %in% names(x$mapping)
  }, logical(1)))
  has_ribbon <- any(vapply(plot$layers, function(x) {
    "ribbon_fill" %in% names(x$mapping)
  }, logical(1)))
  sc <- make_ggchord_scales(layout,
                            has_seq = any(vapply(plot$layers, function(x)
                              "seq_colour" %in% names(x$mapping), logical(1))),
                            has_gene = has_gene,
                            has_feature = has_feature,
                            has_feature_shape = has_feature_shape,
                            has_ribbon = has_ribbon,
                            plot = plot,
                            legend_text_size = ggchord_theme_point_size(
                              plot, "legend.text", 8
                            ),
                            legend_title_size = ggchord_theme_point_size(
                              plot, "legend.title", 9
                            ))
  sc$scales <- ggchord_infer_visual_scales(plot, layout, sc$scales)
  plot <- attach_ggchord_scales(plot, sc$scales)
  plot <- ggchord_add_link_scales(plot)
  axis_labels <- NULL
  if (isTRUE(layout$show_axis) &&
      (nrow(layout$axis_lines %||% data.frame()) > 0L ||
       nrow(layout$axis_ticks %||% data.frame()) > 0L || NROW(layout$axis_heading) > 0L)) {
    axis_data <- ggchord_axis_geometry(layout)
    axis_labels <- axis_data[axis_data$.component %in% c("text", "title"), , drop = FALSE]
    feature_layers <- which(vapply(plot$layers, function(layer)
      identical(layer$ggchord_type, "gene_poly"), logical(1)))
    if (length(feature_layers)) {
      # Automatic marks are background decoration. Keep the user's layers in
      # their declared order, but let features cover ticks that meet them.
      marks <- ggchord_axis_layer(layout, data = axis_data, components = c("line", "major_tick", "minor_tick"))
      if (nrow(marks$data)) plot$layers <- append(
        plot$layers, list(marks), after = feature_layers[1L] - 1L)
      # Text has its own measured clearance and remains in the foreground.
      text <- ggchord_axis_layer(layout, c("text", "title"), data = axis_data)
      if (nrow(text$data)) plot$layers[[length(plot$layers) + 1L]] <- text
    } else {
      plot$layers[[length(plot$layers) + 1L]] <- ggchord_axis_layer(layout, data = axis_data)
    }
  }
  plot <- set_ggchord_coord(plot, layout, axis_labels)
  plot$theme <- plot$theme + theme(axis.title.x = element_blank(),
    axis.title.y = element_blank())
  plot <- ggchord_apply_theme_styles(plot)
  # Axes use the owner's resolved theme and draw immediately above its marks.
  # They contain no observations with which to train data scales or guides.
  if (length(track_axes)) {
    for (i in rev(seq_along(plot$layers))) {
      owner <- plot$layers[[i]]
      id <- owner$ggchord_layer_id
      if (is.null(id) || is.null(track_axes[[id]])) next
      axis <- ggchord_track_axis_layer(owner, track_axes[[id]])
      plot$layers <- append(plot$layers, list(axis), after = i)
    }
  }
  layout$render_context <- ggchord_render_context() %||% ggchord_estimated_render_context(layout)
  plot$ggchord$ref$layout <- layout
  plot
}

#' @export
print.ggchord <- function(x, newpage = is.null(vp), vp = NULL, ...) {

  if (newpage) grid::grid.newpage()
  if (!is.null(vp)) {
    if (is.character(vp)) grid::seekViewport(vp) else grid::pushViewport(vp)
    on.exit(grid::upViewport(), add = TRUE)
  }
  paper <- ggchord_canvas_background(x)
  if (!inherits(paper, "null")) {
    grid::grid.draw(paper)
    original <- x
    on.exit(set_last_plot(original), add = TRUE)
    x$theme <- x$theme + theme(plot.background = element_rect(fill = NA))
  }
  if (dev.cur() > 1L && ggchord_physical_requested(x)) {
    prev_p0 <- .ggchord_render_state$pass0_probe
    .ggchord_render_state$pass0_probe <- TRUE
    on.exit(.ggchord_render_state$pass0_probe <- prev_p0, add = TRUE)
    attr(x, "ggchord_internal_pass0_probe") <- TRUE
  }
  NextMethod("print", newpage = FALSE, vp = NULL)
}

#' @export
print.ggchord_alignment_plot <- print.ggchord

# Hand only a projected copy to the parent builder. Calling the generic on
# the domain plot here would start a second top-level build.
ggchord_build_native <- function(plot) {
  ggplot_build(S7::convert(plot, ggplot2::class_ggplot))
}

#' @export
ggplot_build.ggchord_alignment_plot <- function(plot, ...) {
  if (inherits(plot$coordinates, "CoordGrid")) return(ggchord_build_grid(plot))
  plot <- ggchord_frame_facets(plot)
  NextMethod()
}

# Resolve the source before projection. Grid owns its domain and must never
# enter continuous reference or sequence-track preparation.
ggchord_build_context <- function(plot) {
  grid <- inherits(plot$coordinates, "CoordGrid")
  source <- if (grid) ggchord_grid_inputs(plot) else ggchord_render_track_source(ggchord_render_inputs(plot))
  list(source = source, styled = ggchord_apply_adaptive_styles(source))
}

# The prepared input graph is independent of a panel's measured metric.
# Keep it only inside this build and clone mutable layer/scale objects for
# each projection. Native extension layers and mapped physical size scales
# can perform additional training during preparation and use the full path.
ggchord_refinement_inputs <- function(plot) {
  if (dev.cur() == 1L || isTRUE(plot$coordinates$ggchord_dotplot) ||
      (is.null(plot$ggchord$layout_policy) && !ggchord_physical_requested(plot)) ||
      !all(vapply(plot$layers, function(layer) {
    params <- layer$ggchord_params
    !is.null(layer$ggchord_type) &&
      is.null(params$source_stat) &&
      !(layer$ggchord_type %in% c("domain_label", "restriction_site") &&
        (!is.null(layer$ggchord_input_mapping$size) ||
          (isTRUE(layer$inherit.aes) && !is.null(plot$mapping$size))))
  }, logical(1)))) return(NULL)
  ggchord_validate_annotation_policy(plot)
  ggchord_check_theme_elements(plot$theme)
  list(plot = ggchord_prepare_geometry_inputs(plot), canvas = ggchord_render_dimensions())
}

ggchord_refinement_copy <- function(inputs, source) {
  plot <- ggchord_fusion_clone_layers(inputs$plot)
  plot$ggchord$ref <- new.env(parent = emptyenv())
  plot$scales <- plot$scales$clone()
  plot$ggchord$measured_chord_frame <- source$ggchord$measured_chord_frame
  plot$ggchord$contour_capacity_enabled <- source$ggchord$contour_capacity_enabled
  plot$ggchord_fusion_omit_guides <- source$ggchord_fusion_omit_guides
  plot
}

ggchord_build_projected <- function(plot, source, inputs = NULL) {
  if (is.null(inputs)) {
    plot <- prepare_ggchord_plot(plot)
  } else {
    copy_p <- ggchord_refinement_copy(inputs, source)
    if (isTRUE(plot$ggchord$pass0_skip_labels)) copy_p$ggchord$pass0_skip_labels <- TRUE
    if (isTRUE(plot$ggchord$pass0_inner_coarse)) copy_p$ggchord$pass0_inner_coarse <- TRUE
    plot <- prepare_ggchord_plot(copy_p, prepared_inputs = TRUE)
  }
  plot$ggchord$ref$layout$adaptive_layout <- plot$ggchord$adaptive_report
  scopes <- ggchord_drawing_scopes(plot)
  user_scales <- Filter(function(scale) !isTRUE(scale$ggchord_managed), plot$scales$scales)
  user_scopes <- Filter(function(scope) !isTRUE(scope$automatic), scopes)
  explicit_aes <- c(unlist(lapply(user_scales, `[[`, "aesthetics"), use.names = FALSE),
    unlist(lapply(user_scopes, `[[`, "aliases"), use.names = FALSE))
  plot <- ggchord_apply_scoped_scales(plot, scopes)
  plot <- ggchord_track_mapping_titles(plot)
  plot <- ggchord_add_visual_scales(plot, explicit_aes)
  built <- ggchord_branch_built(ggchord_build_native(plot))
  ggchord_cache_layout(source, built$plot$ggchord$ref$layout)
  attr(built, "ggchord_source_plot") <- source
  attr(built, "ggchord_refinement_inputs") <- inputs
  class(built) <- unique(c("ggchord_built", class(built)))
  built
}

#' @export
ggplot_build.ggchord <- function(plot, ...) {

  if (is.null(.ggchord_render_state$text_metrics)) {
    .ggchord_render_state$text_metrics <- ggchord_render_text_cache()
    on.exit(.ggchord_render_state$text_metrics <- NULL, add = TRUE)
  }
  if (is.null(plot$ggchord)) {
    ggchord_stop("Not a valid ggchord object: no data stored on the plot. ",
         "Please build the plot with ggchord().")
  }
  if (inherits(plot$coordinates, "CoordGrid"))
    return(ggchord_build_grid(ggchord_build_context(plot)$styled))
  for (layer in plot$layers) {
    params <- layer$ggchord_params
    if (!is.null(params$grid_link_space)) ggchord_stop("geom_link_line(): space requires coord_grid()")
    if (!is.null(params$grid_ribbon_space)) ggchord_stop("geom_link_ribbon(): space requires coord_grid()")
  }
  if (!is.null(plot$ggchord$grid_layout)) ggchord_stop("layout_grid() requires coord_grid()")
  if (any(vapply(plot$layers, function(l) identical(l$ggchord_character_space, "alignment") ||
      !is.null(l$grid_logo) || !is.null(l$ggchord_params$grid_arc_space), logical(1))))
    ggchord_stop("Grid layers require coord_grid()")
  is_pass0_probe <- isTRUE(attr(plot, "ggchord_internal_pass0_probe")) ||
    isTRUE(.ggchord_render_state$pass0_probe)
  .ggchord_render_state$pass0_probe <- FALSE
  collected <- attr(plot, "ggchord_collected_inputs")
  attr(plot, "ggchord_collected_inputs") <- NULL
  context <- ggchord_build_context(plot)
  source <- context$source
  plot <- ggchord_frame_facets(context$styled)
  plot$ggchord$ref <- new.env(parent = emptyenv())
  inputs <- if (is.null(collected)) ggchord_refinement_inputs(plot) else {
    # Collection and final projection have different viewports, but these
    # input declarations do not adapt to canvas size. Their physical
    # geometry has not been retained from the guide probe.
    collected$canvas <- ggchord_render_dimensions()
    collected
  }
  # Never skip labels during public ggplot_build(plot); only ggchord_render_table()
  # may opt into an internal chrome-only probe pass when a measured rebuild follows.
  if (is_pass0_probe &&
      !isTRUE(plot$ggchord$probe_scales_only) &&
      !identical(plot$ggchord$layout_policy$mode, "adaptive") &&
      ggchord_physical_requested(plot)) {
    if (identical(plot$coordinates$fit, "labels")) {
      # Keep outer labels accurate for fit="labels" limits, but skip expensive
      # interior-disk polishing (corridor/detour/gap retry) that Pass 1 reruns.
      plot$ggchord$pass0_inner_coarse <- TRUE
    } else {
      plot$ggchord$pass0_skip_labels <- TRUE
    }
  }
  ggchord_build_projected(plot, source, inputs)
}

# Closed-form bound for a measured, guide-free Chord made only of simple paths.
# At a common zoom s a point is b/s + d millimetres from panel centre:
# b is the original unshifted position and d the physical displacement.
# Solve both signed edge inequalities once, before the measured rebuild.
ggchord_shifted_chord_frame <- function(built, source, context, ink) {
  coord <- source$coordinates
  if (!inherits(coord, "CoordChord") || any(coord$expand) ||
      identical(coord$fit, "manual") || !is.null(coord$user_xlim) || !is.null(coord$user_ylim) ||
      !is.null(source$ggchord$layout_policy) || !is.null(context$facet_contexts) ||
      !inherits(source$facet, "FacetNull") || !is.null(context$available_canvas_mm) ||
      !is.null(ggchord_render_context())) return(NULL)
  layout <- built$plot$ggchord$ref$layout
  if (!identical(layout$show_axis, FALSE) || length(layout$panel_references) ||
      !length(ink) || !length(layout$seq_arcs)) return(NULL)
  layers <- built$plot$layers
  if (!all(vapply(layers, function(l) identical(l$ggchord_type, "seq") &&
      identical(l$ggchord_params$seq_style, "single"), logical(1)))) return(NULL)
  bounds <- list(xlim = context$x_range, ylim = context$y_range)
  centre <- vapply(bounds, mean, numeric(1))
  half <- unname(context$panel_mm) / 2
  edge <- rbind(half, half)
  if (identical(coord$clip, "off")) {
    origin <- unname(context$panel_bounds_mm[c(1L, 3L)]) + half
    edge <- rbind(origin, unname(context$canvas_mm) - origin)
  }
  if (length(edge) != 4L || any(!is.finite(edge)) || any(edge <= 0)) return(NULL)
  clipped <- FALSE
  zoom <- 1
  for (i in seq_along(layers)) {
    layer <- layers[[i]]
    position <- layer$ggchord_params$feature_position
    if (!ggchord_local_position(position)) next
    owner <- layer$ggchord_layer_id
    path <- layout$layer_geometry[[owner]]$seq
    paint <- ink[[1L]][[owner]]
    if (!NROW(path) || !length(paint)) next
    arrow <- layer$geom_params$arrow
    if (!is.null(arrow) && !identical(arrow, grid::arrow(length = grid::unit(2, "mm"),
        type = "closed"))) return(NULL)
    if (!all(built$data[[i]]$linetype %in% c(1, "solid"))) next
    # Validate named offsets in the original layer's complete key space.
    # Visibility filters the fit, never the domain of the position settings.
    keys <- unique(as.character(path$seq_id[path$.component == "path"]))
    offset <- ggchord_position_values(position, "offset", data.frame(seq_id = keys), layout)
    for (j in which(offset > 0 & paint$visible[keys] %in% TRUE)) {
      id <- keys[j]
      arc <- layout$seq_arcs[[id]]
      d <- path[path$seq_id == id & path$.component == "path", , drop = FALSE]
      if (!NROW(d) || nrow(arc) != nrow(d)) return(NULL)
      dx <- d$x - arc$x
      dy <- d$y - arc$y
      norm <- sqrt(dx^2 + dy^2)
      if (any(!is.finite(norm)) || min(norm) <= 1e-12) return(NULL)
      pad <- rep(unname(paint$half[id]) * ggplot2::.pt * 25.4 / 96 + .05, nrow(d))
      if (!is.null(arrow)) pad[nrow(d)] <- pad[nrow(d)] + 2
      for (k in 1:2) {
        base <- (arc[[c("x", "y")[k]]] - centre[k]) / context$units_per_mm[k]
        shift <- offset[j] * (if (k == 1L) dx else dy) / norm
        for (side in 1:2) {
          sign <- if (side == 1L) -1 else 1
          if (any(sign * (base + shift) > edge[side, k] + .01)) clipped <- TRUE
          room <- half[k] - sign * shift - pad
          if (any(!is.finite(room)) || any(room <= 0)) return(NULL)
          zoom <- max(zoom, sign * base / room)
        }
      }
    }
  }
  if (!clipped || !is.finite(zoom) || zoom <= 1 || zoom > 2) return(NULL)
  for (k in 1:2) bounds[[k]] <- centre[k] + zoom * (bounds[[k]] - centre[k])
  list(limits = bounds, zoom = zoom)
}
