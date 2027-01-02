# ====================================================================
# ggplot_build.ggchord: compute the layout, inject data into cloned
# layers, add scales, and set the coordinate system.  Everything is
# driven by the plot object itself, so the plot can be printed, saved
# with ggsave(), or built with ggplot_build() any number of times and
# in any order, without cross-talk between plots.
# ====================================================================

ggchord_collect_component <- function(registry, component, columns = NULL) {
  values <- lapply(registry, `[[`, component)
  values <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, values)
  if (!is.null(columns)) values <- lapply(values, `[`, columns)
  if (length(values) == 1L) return(values[[1L]])
  if (length(values)) ggchord_rbind_fill(values) else data.frame()
}

ggchord_layout_table <- function(layout, legacy, component, columns = NULL) {
  if (!is.null(layout$layer_geometry)) {
    return(ggchord_collect_component(layout$layer_geometry, component, columns))
  }
  value <- layout[[legacy]]
  if (!is.data.frame(value) || !nrow(value)) return(data.frame())
  if (!is.null(columns)) value <- value[columns]
  value
}

ggchord_has_component <- function(layout, component, legacy = NULL) {
  if (!is.null(layout$layer_geometry)) {
    return(any(vapply(layout$layer_geometry, function(owner) {
      d <- owner[[component]]
      is.data.frame(d) && nrow(d) > 0L
    }, logical(1L))))
  }
  !is.null(legacy) && is.data.frame(layout[[legacy]]) && nrow(layout[[legacy]]) > 0L
}

ggchord_collect_gene_labels <- function(layout) {
  if (is.null(layout$layer_geometry)) {
    return(layout$gene_labels %||% data.frame())
  }
  fixed_labels <- ggchord_collect_component(layout$layer_geometry, "gene_text")
  repel_labels <- ggchord_collect_component(layout$layer_geometry, "gene_text_repel")
  callout_labels <- ggchord_collect_component(layout$layer_geometry, "gene_label_repel")
  if (nrow(callout_labels) && ".component" %in% names(callout_labels)) {
    callout_labels <- callout_labels[callout_labels$.component %in% "text", , drop = FALSE]
  }
  if (nrow(callout_labels)) {
    if (!"text" %in% names(callout_labels)) {
      callout_labels$text <- if ("feature_label" %in% names(callout_labels)) {
        ifelse(!is.na(callout_labels$feature_label) &
          nzchar(callout_labels$feature_label), callout_labels$feature_label,
          callout_labels$label)
      } else callout_labels$label
    }
    if (!"text_angle" %in% names(callout_labels)) {
      callout_labels$text_angle <- callout_labels$angle %||% 0
    }
  }
  all_gene_labels <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L,
    list(fixed_labels, repel_labels, callout_labels))
  if (length(all_gene_labels) == 1L) return(all_gene_labels[[1L]])
  if (length(all_gene_labels)) ggchord_rbind_fill(all_gene_labels) else data.frame()
}

ggchord_collect_gene_label_segments <- function(layout) {
  if (is.null(layout$layer_geometry)) {
    return(layout$gene_label_segments %||% data.frame())
  }
  if (isTRUE(layout$collinear)) {
    segments <- list(ggchord_collect_component(layout$layer_geometry, "gene_label_segment"))
    callout_labels <- ggchord_collect_component(layout$layer_geometry, "gene_label_repel")
    if (nrow(callout_labels) && ".component" %in% names(callout_labels)) {
      segments[[2L]] <- callout_labels[callout_labels$.component %in% "segment", , drop = FALSE]
    }
    segments <- Filter(function(d) is.data.frame(d) && nrow(d) > 0L, segments)
    if (length(segments) == 1L) return(segments[[1L]])
    if (length(segments)) return(ggchord_rbind_fill(segments))
    return(data.frame())
  }
  ggchord_collect_component(layout$layer_geometry, "gene_label_segment")
}

#' Extract one drawable component from a computed layout
#' @noRd
ggchord_layout_component <- function(layout, type, fallback = data.frame()) {
  nonempty <- function(x) if (is.data.frame(x) && nrow(x) > 0L) x else fallback
  switch(type,
    seq = if (length(layout$seq_arcs) > 0) do.call(rbind, layout$seq_arcs) else fallback,
    ribbon = nonempty(ggchord_layout_table(layout, "ribbon_polys", "ribbon")),
    link = nonempty(ggchord_layout_table(layout, "link_lines", "link")),
    link_segment = nonempty(ggchord_layout_table(layout, "link_segments", "link_segment")),
    gene_poly = nonempty(ggchord_layout_table(layout, "gene_polys", "gene_poly")),
    gene_text = nonempty(ggchord_collect_gene_labels(layout)),
    gene_text_repel = nonempty(ggchord_collect_gene_labels(layout)),
    gene_label_segment = nonempty(ggchord_collect_gene_label_segments(layout)),
    gene_label_repel = ggchord_repel_geometry(layout),
    seq_label = nonempty(ggchord_layout_table(layout, "seq_labels_df", "seq_label")),
    seq_region = nonempty(ggchord_layout_table(layout, "region_polys", "seq_region")),
    seq_break = nonempty(ggchord_layout_table(layout, "seq_breaks", "seq_break")),
    restriction_site = nonempty(ggchord_layout_table(layout, "restriction_sites", "restriction_site")),
    axis_line = layout$axis_lines %||% fallback,
    axis_seg = layout$axis_ticks %||% fallback,
    axis_text = {
      d <- layout$axis_ticks %||% fallback
      if (nrow(d) > 0 && "label" %in% names(d)) d[!is.na(d$label), , drop = FALSE] else d
    },
    axis = ggchord_axis_geometry(layout),
    fallback
  )
}

#' Compute a plot-owned, per-layer geometry registry
#' @noRd
compute_chord_geometry <- function(plot) {
  plot <- ggchord_render_inputs(plot)
  ggchord_validate_annotation_policy(plot)
  if (isTRUE(plot$coordinates$ggchord_matrix))
    return(ggchord_cache_layout(plot, ggchord_matrix_geometry(ggchord_prepare_position_scales(ggchord_register_layers(plot)))))
  plot <- ggchord_prepare_geometry_inputs(plot)
  ggchord_cache_layout(plot, compute_chord_geometry_prepared(plot))
}

ggchord_prepare_geometry_inputs <- function(plot, prepare_instances = TRUE) {
  if (any(vapply(plot$layers, function(x) identical(x$ggchord_params$space, "column"), logical(1))))
    ggchord_stop("geom_feature(): column space requires coord_grid()")
  if (any(vapply(plot$layers, function(x) identical(x$ggchord_type, "link_point"), logical(1))))
    ggchord_stop("geom_link_point(): requires a 2D paired coordinate system (such as coord_matrix()); use geom_link_line() on 1D reference-path coordinates")
  plot <- ggchord_prepare_position_scales(ggchord_register_layers(plot))
  for (layer in plot$layers) {
    if (identical(layer$ggchord_params$seq_style, "auto")) {
      circular <- isTRUE(plot$coordinates$ggchord_circular)
      if (!circular && isTRUE(layer$ggchord_params$seq_thickness_supplied))
        ggchord_stop("geom_seq(): line uses linewidth, thickness applies to double or band")
      layer$ggchord_params$seq_style <- if (circular) "double" else "single"
      layer$geom_params$seq_key_style <- layer$ggchord_params$seq_style
    }
    if (!is.null(layer$ggchord_type) && is.null(layer$ggchord_params$native_geom) &&
        is.null(layer$ggchord_params$ribbon_stat))
      layer$ggchord_params$visual_source <- new.env(parent = emptyenv())
  }
  sequences <- ggchord_sequence_reference_data(plot)
  for (scope in plot$ggchord$scale_plan$visual) {
    if (!"shape" %in% scope$aesthetics) next
    for (i in scope$selected) if (plot$layers[[i]]$ggchord_type %in% c("gene_poly", "restriction_site"))
      plot$layers[[i]]$ggchord_params$shape_scale <- scope$scale
  }
  for (layer in plot$layers) {
    type <- layer$ggchord_params$type %||% ""
    if (type %in% c("seq_region", "link", "link_segment", "ribbon", "gene", "gene_label", "gene_label_repel", "restriction_site"))
      layer$ggchord_params$reference_ids <- sequences$seq_id
    if (type %in% c("seq_region", "link", "link_segment", "restriction_site")) {
      input <- ggchord_layer_source(layer, ggchord_layer_fallback(layer, plot$ggchord$data))
      dom_map <- ggchord_domain_types(sequences)
      caller <- ggchord_layer_input_context(layer)
      ggchord_check_interval_domain(input, dom_map, caller)
    }
  }
  plot <- ggchord_prepare_facet_sources(plot)
  for (layer in plot$layers) {
    if (!is.null(layer$ggchord_params$source_stat)) {
      layer$ggchord_params$source_stat_facet <- plot$ggchord$source_facet_setup
      if (is.null(layer$ggchord_params$source_stat_cache))
        layer$ggchord_params$source_stat_cache <- new.env(parent = emptyenv())
    }
  }
  plot <- ggchord_prepare_track_layers(plot, sequences)
  plot <- ggchord_prepare_link_statistics(plot, sequences)
  plot <- ggchord_bind_domain_labels(plot)
  plot <- ggchord_prepare_label_theme(plot)
  if (prepare_instances) plot <- ggchord_prepare_instances(plot, sequences)
  plot$scales <- plot$scales$clone()
  plot$scales$scales <- Filter(function(s) is.null(s$ggchord_managed),
                               plot$scales$scales)
  plot$layers <- lapply(plot$layers, ggchord_inherit_ribbon_linetype,
    mapping = plot$mapping)
  plot$layers <- lapply(plot$layers, ggchord_resolve_style_defaults,
    mapping = plot$mapping)
  plot$layers <- lapply(plot$layers, ggchord_bind_visual_mapping, plot = plot)
  ggchord_prepare_site_size_scales(plot)
}

compute_chord_geometry_prepared <- function(plot) {
  if (!inherits(plot$facet, "FacetNull")) return(ggchord_facet_layout(plot))
  ggchord_validate_coord_contract(plot)
  if (isTRUE(plot$ggchord$sequence_layout$auto_row_gap)) {
    # Resolve once using every layer in this panel. Each layer-specific
    # geometry pass must reuse the same reference paths and spacing.
    plot$ggchord$sequence_layout$row_gap <- ggchord_auto_row_gap(plot)
  }
  chord <- plot$ggchord
  if (is.null(chord)) {
    ggchord_stop("Not a valid ggchord object: no data stored on the plot")
  }

  plot <- ggchord_resolve_feature_geometry_context(plot)
  geometry_cache <- plot$ggchord$body_geometry_cache %||% new.env(parent = emptyenv())
  if (is.null(geometry_cache$reference)) ggchord_panel_plan(plot, geometry_cache)
  plan <- chord$body_position_plan %||% ggchord_plan_body_positions(plot, geometry_cache)
  # A gap trial can move one or more inner lanes on the same reference.
  # Share label work only within these trials at one physical scale.
  inner <- Filter(function(unit) identical(unit$strategy, "plasmid_inside"), plan$units)
  centres <- split(vapply(inner, `[[`, numeric(1), "center"),
    vapply(inner, `[[`, character(1), "sid"))
  gap_cache <- if (any(vapply(centres, function(x) length(unique(x)) > 1L, logical(1))))
    new.env(parent = emptyenv())
  layout <- ggchord_geometry_with_body_plan(plot, plan, geometry_cache, gap_cache)
  if (NROW(layout$plasmid_gap_feedback) && !isTRUE(plot$ggchord$probe_scales_only) &&
      !isTRUE(plot$ggchord$pass0_skip_labels) && !isTRUE(plot$ggchord$pass0_inner_coarse))
    layout <- ggchord_retry_plasmid_gaps(plot, plan, layout, geometry_cache, gap_cache)
  if (isTRUE(plot$ggchord$pass0_inner_coarse) || isTRUE(plot$ggchord$probe_scales_only))
    return(layout)
  ggchord_finish_inner_bends(plot, layout)
}

ggchord_can_skip_probe_labels <- function(plot) {
  if (!isTRUE(plot$ggchord$probe_scales_only) && !isTRUE(plot$ggchord$pass0_skip_labels)) return(FALSE)
  roles <- c(ggchord_source_roles, "group", "label", ggchord_position_controls)
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "domain_label")) next
    if (any(layer$show.legend %in% TRUE)) return(FALSE)
    mapping <- names(layer$ggchord_input_mapping)
    if (isTRUE(layer$inherit.aes)) mapping <- union(mapping, names(plot$mapping))
    if (length(setdiff(mapping, roles))) return(FALSE)
  }
  TRUE
}

ggchord_geometry_with_body_plan <- function(plot, plan, geometry_cache, gap_cache = NULL) {
  chord <- plot$ggchord
  plot$ggchord$body_position_plan <- plan
  ggchord_place_bodies(geometry_cache, plan)
  probe_only <- isTRUE(plot$ggchord$probe_scales_only)
  avoid_requested <- !probe_only && any(vapply(plot$layers, function(layer) {
    params <- layer$ggchord_params
    !is.null(params) && params$type %in% c("ribbon", "link", "link_segment") &&
      !identical(params$link_avoid %||% "none", "none") &&
      is.null(params$ribbon_gap %||% params$link_gap)
  }, logical(1)))
  has_tracks <- any(vapply(plot$layers, function(layer) identical(layer$ggchord_type, "track"), logical(1)))
  plot$ggchord$obstacles <- if (avoid_requested) {
    ggchord_collect_obstacles(plot, geometry_cache)
  } else {
    ggchord_empty_obstacles()
  }
  primary <- geometry_cache$reference %||% compute_chord_geometry_single(plot, geometry_cache)
  if (isTRUE(plot$coordinates$ggchord_radial))
    primary$radial_angles <- ggchord_spokes_angles(plot, primary$seqs)
  primary$seq_groups <- plot$ggchord$sequence_layout$groups
  primary$pair_paths <- ggchord_pair_paths(plot)
  primary$display_instances <- plot$ggchord$display_instances
  primary$complete_display_instances <- plot$ggchord$complete_display_instances
  primary$complete_reference_ids <- plot$ggchord$complete_reference_ids
  primary$instance_routing <- plot$ggchord$instance_routing
  primary$instance_omissions <- plot$ggchord$instance_omissions
  if (!is.null(primary$display_instances)) {
    instances <- primary$display_instances
    entities <- unique(instances$seq_id)
    first <- match(entities, instances$seq_id)
    primary$legend_seqs <- entities
    primary$legend_seq_colors <- setNames(unname(primary$seq_colors[instances$key[first]]), entities)
    primary$legend_seq_labels <- setNames(entities, entities)
  }
  primary$obstacles <- plot$ggchord$obstacles
  ids <- vapply(plot$layers, function(x) {
    if (is.null(x$ggchord_type)) "" else x$ggchord_layer_id %||% ""
  }, character(1))
  groups <- split(which(nzchar(ids)), ids[nzchar(ids)])

  group_type <- vapply(groups, function(idx) {
    types <- vapply(idx, function(i) plot$layers[[i]]$ggchord_params$type %||% "",
                    character(1))
    main <- types[types %in% c(
      "seq", "ribbon", "link", "link_segment", "gene", "gene_label", "gene_label_repel", "axis",
      "seq_label", "seq_region", "seq_break", "seq_scale", "track", "restriction_site", "domain_label"
    )]
    if (length(main)) main[length(main)] else ""
  }, character(1))
  type_counts <- table(group_type[nzchar(group_type)])

  plan_order <- plot$ggchord$build_plan$compute %||% character()
  group_order <- c(intersect(plan_order, names(groups)), setdiff(names(groups), plan_order))

  registry <- list()
  inputs <- list()
  layouts <- list()
  ribbon_inputs <- list()
  for (id in group_order) {
    idx <- groups[[id]]
    main_type <- group_type[[id]]
    if (main_type == "track") next
    sub_layout <- primary
    resolved <- list()
    body <- geometry_cache$bodies[[id]]
    if (!is.null(body)) {
      sub_layout <- ggchord_body_layout(primary, body)
    } else if (main_type == "ribbon") {
      layer <- plot$layers[[idx[1L]]]
      ribbon_input <- ggchord_resolve_layer_input(layer, chord$data$ribbon_data)
      ribbon_inputs[id] <- list(ribbon_input)
      defer_avoid <- has_tracks && !identical(layer$ggchord_params$link_avoid %||% "none", "none") &&
        is.null(layer$ggchord_params$ribbon_gap %||% layer$ggchord_params$link_gap)
      sub_layout <- if (defer_avoid) {
        list()
      } else {
        ggchord_ribbon_layer_geometry(layer, plot, primary, primary$obstacles,
          ribbon_data = ribbon_input)
      }
      if (!is.null(layer$ggchord_input_data) ||
          identical(chord$data$ribbon_data, ggchord_layer_fallback(layer, chord$data)))
        resolved$ribbon <- list(input = ribbon_input, layer = idx[1L])
    }
    if (main_type == "link") {
      link_layer <- plot$layers[[idx[1L]]]
      link_input <- ggchord_resolve_layer_input(link_layer, ggchord_layer_fallback(link_layer, chord$data))
      resolved$link <- list(input = link_input, layer = idx[1L])
      has_anchor <- !is.null(link_layer$ggchord_params$link_anchor_layer) ||
        !is.null(link_layer$ggchord_params$link_anchor_layer2)
      defer_link <- has_anchor || (has_tracks && !identical(link_layer$ggchord_params$link_avoid %||% "none", "none") &&
        is.null(link_layer$ggchord_params$link_gap))
      if (!defer_link) {
        sub_layout$link_lines <- ggchord_attach_input_columns(
          ggchord_link_geometry(link_input, link_layer$ggchord_params, primary), link_input,
          keep_cols = ggchord_layer_needed_input_cols(link_layer, link_input))
      }
    }
    if (main_type == "link_segment") {
      seg_layer <- plot$layers[[idx[1L]]]
      seg_input <- ggchord_resolve_layer_input(seg_layer, ggchord_layer_fallback(seg_layer, chord$data))
      resolved$link_segment <- list(input = seg_input, layer = idx[1L])
      defer_seg <- has_tracks && !identical(seg_layer$ggchord_params$link_avoid %||% "none", "none")
      if (!defer_seg) {
        sub_layout$link_segments <- ggchord_attach_input_columns(
          ggchord_link_segment_geometry(seg_input, seg_layer$ggchord_params, primary, plot), seg_input,
          keep_cols = ggchord_layer_needed_input_cols(seg_layer, seg_input))
      }
    }
    if (main_type == "seq_break") {
      break_layer <- plot$layers[[idx[1L]]]
      break_input <- ggchord_resolve_layer_input(break_layer, chord$data$seq_data)
      resolved$seq_break <- list(input = break_input, layer = idx[1L])
      sub_layout$seq_breaks <- ggchord_seq_break_geometry(
        break_input,
        break_layer$ggchord_params, primary, chord)
    }
    if (main_type == "seq_scale") {
      scale_layer <- plot$layers[[idx[1L]]]
      scale_input <- ggchord_resolve_layer_input(scale_layer, chord$data$seq_data)
      resolved$seq_scale <- list(input = scale_input, layer = idx[1L])
      if (!has_tracks) {
        sub_layout$sequence_scales <- ggchord_seq_scale_geometry(
          scale_input,
          scale_layer$ggchord_params, primary)
      }
    }
    if (main_type == "restriction_site") {
      layer <- plot$layers[[idx[1L]]]
      source <- ggchord_resolve_layer_input(layer, ggchord_layer_fallback(layer, chord$data))
      resolved$restriction_site <- list(input = source, layer = idx[1L])
      sub_layout$restriction_sites <- ggchord_site_geometry(layer, source, primary, plot)
    }
    layouts[[id]] <- sub_layout
    registry[[id]] <- list()
    inputs[[id]] <- list()
    for (i in idx) {
      lyr <- plot$layers[[i]]
      component <- lyr$ggchord_type
      registry[[id]][[component]] <- if (identical(component, "seq")) {
        seq_input <- ggchord_resolve_layer_input(lyr, chord$data$seq_data)
        resolved$seq <- list(input = seq_input, layer = i)
        ggchord_seq_style_geometry(
          sub_layout$seq_arcs[intersect(names(sub_layout$seq_arcs), as.character(
            seq_input$seq_id))],
          modifyList(lyr$ggchord_params, list(
            circular = isTRUE(sub_layout$circular),
            pair_paths = primary$pair_paths, geometry_reference_ids = sub_layout$seqs,
            normal_axis = ggchord_path_normal_axis(plot$coordinates)
          )), chord
        )
      } else if (identical(component, "seq_ends")) {
        ggchord_terminal_geometry(lyr$ggchord_params, primary, plot)
      } else if (identical(component, "seq_scale")) {
        sub_layout$sequence_scales
      } else {
        ggchord_layout_component(
          sub_layout, component, lyr$ggchord_placeholder %||% data.frame()
        )
      }
      if (identical(component, "gene_poly"))
        registry[[id]][[component]] <- ggchord_attach_body_positions(
          registry[[id]][[component]], plan, id)
      fallback <- ggchord_layer_fallback(lyr, chord$data)
      inputs[[id]][[component]] <- if (
          component == "ribbon" && !is.null(sub_layout$ribbon_stat_data)) {
        sub_layout$ribbon_stat_data
      } else if (!is.null(body)) {
        body$input
      } else if (identical(resolved[[component]]$layer, i)) {
        resolved[[component]]$input
      } else {
        ggchord_resolve_layer_input(lyr, fallback)
      }
      registry[[id]][[component]] <- ggchord_attach_input_columns(
        registry[[id]][[component]], inputs[[id]][[component]],
        keep_cols = ggchord_layer_needed_input_cols(lyr, inputs[[id]][[component]])
      )
      anchor <- lyr$ggchord_params$matched_feature$layer_id
      if (!is.null(anchor) && is.data.frame(registry[[id]][[component]]))
        registry[[id]][[component]]$anchor_layer <- rep(anchor, nrow(registry[[id]][[component]]))
      if (identical(component, "gene_label_repel") &&
          isTRUE(lyr$ggchord_params$is_primer_label) &&
          identical(lyr$ggchord_params$gene_label_side, "inside") &&
          nrow(registry[[id]][[component]])) {
        registry[[id]][[component]]$.ggchord_primer_inside <- TRUE
      }
      if (identical(component, "restriction_site") &&
          identical(lyr$ggchord_params$label_side, "inside") &&
          nrow(registry[[id]][[component]])) {
        registry[[id]][[component]]$.ggchord_restriction_inside <- TRUE
      }
    }
  }
  primary$layer_inputs <- inputs
  circular_resolved <- FALSE
  external_resolved <- FALSE
  if (has_tracks && isTRUE(plot$coordinates$ggchord_circular)) {
    resolved_annotations <- plot$coordinates$resolve_annotation_registry(registry, primary)
    registry <- resolved_annotations$layer_geometry
    primary$circular_annotation_registry <- resolved_annotations$annotation_registry
    circular_resolved <- TRUE
  }
  if (has_tracks && !isTRUE(primary$collinear) && !circular_resolved) {
    registry <- ggchord_share_external_annotations(registry, primary)
    external_resolved <- TRUE
  }
  if (has_tracks) {
    tracks <- ggchord_layout_tracks(plot, primary, registry, inputs)
    primary <- tracks$layout; registry <- tracks$registry; inputs <- tracks$inputs
    axes <- ggchord_track_axes(primary, registry, plot)
    registry <- axes$registry; primary$track_axes <- axes$axes
    primary <- ggchord_clear_coverage_axis(plot, primary, registry)
    primary$obstacles <- ggchord_rbind_fill(list(primary$obstacles, primary$track_obstacles))
    # Only requested automatic avoidance consumes the newly registered bands.
    for (id in group_order) {
      idx <- groups[[id]]; layer <- plot$layers[[idx[1L]]]
      params <- layer$ggchord_params
      if (params$type == "seq_scale") {
        registry[[id]]$seq_scale <- ggchord_attach_input_columns(
          ggchord_seq_scale_geometry(inputs[[id]]$seq_scale, params, primary), inputs[[id]]$seq_scale)
        next
      }
      if (!params$type %in% c("ribbon", "link", "link_segment") ||
          identical(params$link_avoid %||% "none", "none") ||
          (!identical(params$type, "link_segment") && !is.null(params$ribbon_gap %||% params$link_gap))) next
      if (params$type == "ribbon") {
        updated <- ggchord_ribbon_layer_geometry(layer, plot, primary, primary$obstacles,
          ribbon_data = ribbon_inputs[[id]])
        layouts[[id]] <- updated
        registry[[id]]$ribbon <- ggchord_attach_input_columns(
          updated$ribbon_polys, inputs[[id]]$ribbon,
          keep_cols = ggchord_layer_needed_input_cols(layer, inputs[[id]]$ribbon))
      } else if (params$type == "link_segment") {
        registry[[id]]$link_segment <- ggchord_attach_input_columns(
          ggchord_link_segment_geometry(inputs[[id]]$link_segment, params, primary, plot),
          inputs[[id]]$link_segment,
          keep_cols = ggchord_layer_needed_input_cols(layer, inputs[[id]]$link_segment))
      } else if (is.null(params$link_anchor_layer) && is.null(params$link_anchor_layer2)) {
        registry[[id]]$link <- ggchord_attach_input_columns(
          ggchord_link_geometry(inputs[[id]]$link, params, primary), inputs[[id]]$link,
          keep_cols = ggchord_layer_needed_input_cols(layer, inputs[[id]]$link))
      }
    }
  }
  # Resolve layer-anchored point links (G05) after all feature, site, and track
  # layers have final laid-out geometry, respecting topological group_order.
  for (id in group_order) {
    idx <- groups[[id]]; layer <- plot$layers[[idx[1L]]]
    params <- layer$ggchord_params
    if (!identical(params$type, "link")) next
    if (is.null(params$link_anchor_layer) && is.null(params$link_anchor_layer2)) next
    registry[[id]]$link <- ggchord_attach_input_columns(
      ggchord_link_geometry(inputs[[id]]$link, params, primary,
        anchor_registry = registry, anchor_inputs = inputs),
      inputs[[id]]$link,
      keep_cols = ggchord_layer_needed_input_cols(layer, inputs[[id]]$link))
  }
  if (isTRUE(plot$coordinates$ggchord_circular) &&
      is.function(plot$coordinates$resolve_annotation_registry) && !circular_resolved) {
    resolved_annotations <- plot$coordinates$resolve_annotation_registry(
      registry, primary
    )
    registry <- resolved_annotations$layer_geometry
    primary$circular_annotation_registry <-
      resolved_annotations$annotation_registry
  } else if (isTRUE(primary$collinear)) {
    if (!isTRUE(primary$curved_backbone) &&
        !isTRUE(plot$coordinates$ggchord_radial) && !isTRUE(plot$coordinates$ggchord_sankey) &&
        !identical(plot$coordinates$collinear_seq_axis, "vertical")) {
      registry <- ggchord_collinear_share_labels(registry, primary)
      primary$collinear_label_diagnostics <- attr(registry, "collinear_label_diagnostics")
      attr(registry, "collinear_label_diagnostics") <- NULL
    }
  } else if (!circular_resolved && !external_resolved) {
    registry <- ggchord_share_external_annotations(registry, primary)
  }
  for (id in names(registry)) for (component in names(registry[[id]])) {
    d <- registry[[id]][[component]]
    if (identical(component,"gene_label_repel") && isTRUE(primary$circular) &&
        is.data.frame(d) && all(c("feature_label_mode","anchor_x","anchor_y") %in% names(d))) {
      text <- d[d$.component %in% "text",,drop=FALSE]
      backbone <- unname(primary$seqRadius[as.character(text$seq_id)])
      internal_exit <- text$feature_label_mode %in% "external" &
        sqrt(text$anchor_x^2+text$anchor_y^2) < backbone -
          .1*(primary$text_units_per_inch %||% .35)/25.4
      # Perimeter solvers rebuild segment vertices without text anchor fields.
      # Resolve style from the final owning label, never from a segment's NAs.
      d$.feature_internal_exit <- internal_exit[match(d$source_row,text$source_row)]
    }
    if (is.data.frame(d) && "label_size_requested" %in% names(d))
      d <- ggchord_label_fit_metadata(d)
    registry[[id]][[component]] <- d
  }
  if (isTRUE(primary$curved_backbone)) {
    primary$layer_geometry <- registry
    primary <- ggchord_bend_local_layout(primary)
    registry <- primary$layer_geometry
    primary$layer_geometry <- NULL
  }
  if (isTRUE(plot$coordinates$ggchord_radial) || isTRUE(plot$coordinates$ggchord_sankey)) {
    paths <- if (isTRUE(plot$coordinates$ggchord_radial)) {
      primary$layer_geometry <- lapply(registry, function(owner) list(gene_poly = owner$gene_poly))
      ggchord_radial_paths(primary, plot, inputs)
    } else ggchord_sankey_paths(primary, plot, inputs)
    primary <- paths$reference
    projected <- ggchord_emit_components(paths, registry)
    registry <- projected$geometry
    primary$radial_endpoints <- projected$endpoints
  }
  for (layer in plot$layers) if (identical(layer$ggchord_type, "seq_group_label")) {
    id <- layer$ggchord_layer_id
    group_labels <- ggchord_path_group_labels(layer, primary, plot)
    registry[[id]] <- list(seq_group_label = group_labels$geometry)
    inputs[[id]] <- list(seq_group_label = group_labels$summary)
  }
  primary$layer_geometry <- registry
  primary$layer_inputs <- inputs
  primary$layer_layouts <- layouts
  connection_reports <- lapply(names(layouts), function(id) {
    if (!identical(group_type[[id]], "ribbon")) return(NULL)
    d <- layouts[[id]]$ribbon_selection
    if (is.null(d) || !nrow(d)) return(NULL)
    d$layer_id <- id
    d
  })
  primary$connection_report <- ggchord_rbind_fill(connection_reports) %||% data.frame()

  # Plot limits must see all independent layers, keeping layer_geometry as the
  # single authoritative geometry store instead of duplicating merged tables.
  legacy_fields <- c("ribbon_polys", "link_lines", "gene_polys", "gene_labels",
    "gene_label_segments", "seq_labels_df", "region_polys", "seq_breaks",
    "sequence_scales", "restriction_sites", "seq_center_label")
  primary[intersect(legacy_fields, names(primary))] <- NULL
  collect <- function(component, columns = NULL) {
    ggchord_collect_component(registry, component, columns)
  }
  all_gene_labels <- ggchord_collect_gene_labels(primary)

  palettes <- lapply(layouts, function(x) x$gene_pal)
  palettes <- Filter(function(x) !is.null(x) && length(x) > 0, palettes)
  if (length(palettes)) {
    pal <- do.call(c, unname(palettes))
    primary$gene_pal <- pal[!duplicated(names(pal))]
    orders <- unlist(lapply(layouts, function(x) x$final_gene_order),
                     use.names = FALSE)
    primary$final_gene_order <- unique(orders)
  }
  shape_palettes <- lapply(layouts, function(x) x$feature_shape_pal)
  shape_palettes <- Filter(
    function(x) !is.null(x) && length(x) > 0L, shape_palettes
  )
  if (length(shape_palettes)) {
    shape_pal <- do.call(c, unname(shape_palettes))
    primary$feature_shape_pal <- shape_pal[
      !duplicated(names(shape_pal), fromLast = TRUE)
    ]
    primary$feature_shape_order <- unique(unlist(lapply(
      layouts, function(x) x$feature_shape_order
    ), use.names = FALSE))
  }
  for (pair in list(c("axis_lines", "axis_line"), c("axis_ticks", "axis_seg"))) {
    combined <- collect(pair[2])
    if (nrow(combined) > 0) primary[[pair[1]]] <- combined
  }
  ribbon_all <- collect("ribbon", c("x", "y"))
  link_all <- collect("link", c("x", "y"))
  seg_all <- collect("link_segment", c("x", "y"))
  link_all <- if (nrow(link_all) && nrow(seg_all)) rbind(link_all, seg_all) else if (nrow(seg_all)) seg_all else link_all
  site_all <- collect("restriction_site", c("x", "y"))
  region_all <- if (isTRUE(primary$collinear)) collect("seq_region", c("x", "y")) else data.frame()
  gene_all <- collect("gene_poly", c("x", "y"))
  seq_labels_all <- collect("seq_label")
  primary$extremes <- get_plot_extremes(
    allRibbon = ggchord_rbind_fill(Filter(function(x) is.data.frame(x) && nrow(x) > 0L, list(
      ribbon_all, link_all, site_all,
      if (nrow(region_all)) region_all,
      if (isTRUE(primary$collinear) && nrow(collect("seq"))) collect("seq", c("x", "y")),
      if (isTRUE(primary$collinear) && nrow(collect("seq_break"))) collect("seq_break", c("x", "y")),
      collect("seq_ends", c("x", "y")),
      collect("seq_group_label", c("x", "y")),
      collect("track", c("x", "y")),
      collect("domain_label", c("x", "y")),
      if (nrow(collect("seq_scale"))) collect("seq_scale", c("x", "y"))
    ))),
    seqArcs = primary$seq_arcs,
    axisLines = primary$axis_lines,
    axisTicks = primary$axis_ticks,
    gene_polys = gene_all,
    gene_arrows = all_gene_labels,
    seq_labels = seq_labels_all,
    show_axis = primary$show_axis && is.null(primary$shared_axis)
  )

  if (!isTRUE(primary$radial_projected) && !isTRUE(primary$sankey_projected) &&
      isTRUE(primary$collinear) && identical(plot$coordinates$collinear_seq_axis, "vertical"))
    primary <- ggchord_project_vertical_layout(primary)
  projected_labels <- any(vapply(primary$layer_geometry, function(owner) any(vapply(
    owner[intersect(names(owner), c("gene_text", "gene_text_repel", "gene_label_repel"))],
    function(d) is.data.frame(d) && nrow(d) > 0L, logical(1L))), logical(1L)))
  if (projected_labels && (isTRUE(primary$curved_backbone) ||
      isTRUE(primary$radial_projected) || isTRUE(primary$sankey_projected) ||
      isTRUE(primary$vertical_projected))) {
    primary$layer_geometry <- ggchord_collinear_share_labels(primary$layer_geometry, primary)
    primary$collinear_label_diagnostics <- attr(primary$layer_geometry, "collinear_label_diagnostics")
    attr(primary$layer_geometry, "collinear_label_diagnostics") <- NULL
    # Discard pre-placement text extents; they must not enlarge the final panel.
    geometry <- unlist(primary$layer_geometry, recursive = FALSE)
    if (is.null(primary$shared_axis))
      geometry <- c(geometry, list(primary$axis_lines, primary$axis_ticks))
    xx <- yy <- numeric()
    for (d in geometry) if (is.data.frame(d)) for (pair in list(c("x", "y"),
        c("x0", "y0"), c("x1", "y1"), c("xend", "yend"), c("text_x", "text_y"),
        c("label_x", "label_y"))) {
      if (all(pair %in% names(d))) { xx <- c(xx, d[[pair[1]]]); yy <- c(yy, d[[pair[2]]]) }
    }
    primary$extremes <- list(x_min = min(xx, na.rm = TRUE), x_max = max(xx, na.rm = TRUE),
      y_min = min(yy, na.rm = TRUE), y_max = max(yy, na.rm = TRUE))
  }
  primary$track_band_polygons <- lapply(primary$track_band_polygons, function(band) {
    xy <- ggchord_project_position_points(as.matrix(band[c("x", "y")]), band$seq_id, primary)
    band$x <- xy[, 1L]; band$y <- xy[, 2L]
    band
  })
  primary <- ggchord_position_site_symbols(primary, plot)
  primary$body_positions <- ggchord_rbind_fill(list(primary$body_positions,
    ggchord_link_body_positions(primary, plot)))
  primary$body_positions <- ggchord_rbind_fill(list(primary$body_positions,
    ggchord_body_position_records(plan, primary)))
  primary$axis_ticks <- ggchord_space_axis_endpoints(primary)
  label_ids <- names(groups)[group_type == "domain_label"]
  if (length(label_ids) && !ggchord_can_skip_probe_labels(plot))
    primary <- ggchord_solve_domain_labels(plot, primary, groups[label_ids], inputs, gap_cache)
  primary <- ggchord_place_shared_axis(primary)
  primary$axis_heading <- ggchord_axis_heading(plot, primary)
  if (!is.null(primary$shared_axis) && nrow(primary$axis_heading %||% data.frame())) {
    normal <- if (isTRUE(primary$vertical_projected)) "x" else "y"
    extent <- paste0(normal, if (primary$shared_axis$outward < 0) "_min" else "_max")
    primary$extremes[[extent]] <- primary$axis_heading[[paste0("label_", normal)]][1L]
  }
  primary$axis_geometry <- ggchord_axis_geometry(primary)
  if (isTRUE(chord$sequence_layout$auto_row_gap) ||
      (isTRUE(plot$coordinates$ggchord_sankey) && is.null(plot$coordinates$sankey_column_gap_mm)))
    primary$reference_spacing <- ggchord_reference_spacing(primary)
  primary <- ggchord_check_displayed_hsps(primary, plot)
  primary$results <- ggchord_panel_results(plot, primary)
  primary
}


# ====================================================================
# Shared helpers used by ggplot_build.ggchord() and layout preparation.
# ====================================================================
