# Topological order controls computation only. The scene retains layer order.
ggchord_build_plan <- function(layers) {
  specs <- lapply(layers, ggchord_layer_spec)
  ids <- vapply(specs, function(s) s$id %||% "", character(1))
  if (anyDuplicated(ids[nzchar(ids)])) ggchord_stop("Duplicate layer ID in build plan")
  names(specs) <- ids
  order <- character()
  visit <- function(id, path) {
    if (id %in% order) return()
    if (id %in% path) ggchord_stop("Layer dependency cycle: ", paste(c(path, id), collapse = " -> "))
    if (!id %in% ids) ggchord_stop("Unknown layer dependency: ", id)
    for (owner in specs[[id]]$depends) visit(owner, c(path, id))
    order <<- c(order, id)
  }
  for (id in ids[nzchar(ids)]) visit(id, character())
  list(layers = specs, compute = order, draw = ids)
}

# The lifetime of this cache is one panel at one physical scale. A new panel,
# changed geometry or another refinement pass gets a fresh reference and bodies.
ggchord_panel_plan <- function(plot, cache) {
  coord <- plot$coordinates
  layers <- plot$layers
  types <- vapply(layers, function(l) l$ggchord_type %||% "native", character(1))
  frame <- compute_chord_geometry_single(plot, cache,
    layers = layers[!types %in% c("gene_poly", "ribbon", "gene_label", "gene_label_repel")])
  frame$pair_paths <- ggchord_pair_paths(plot)
  cache$reference <- frame
  cache$bodies <- list()
  normal <- ggchord_path_normal_axis(coord)
  metric <- ggchord_units_per_mm(normal)
  body_layers <- layers[types == "gene_poly"]
  if (length(body_layers)) {
    ids <- vapply(body_layers, function(l) l$ggchord_layer_id %||% "", character(1))
    order <- plot$ggchord$build_plan$compute %||% character()
    rank <- match(ids, order)
    rank[is.na(rank)] <- length(order) + seq_len(sum(is.na(rank)))
    body_layers <- body_layers[order(rank)]
  }
  for (layer in body_layers) {
    id <- layer$ggchord_layer_id
    params <- layer$ggchord_params
    params$feature_outline_mm <- 2 * ggchord_outline_half_mm(layer, plot$mapping)
    input <- params$gene_data_override %||% ggchord_resolve_layer_input(layer,
      ggchord_layer_fallback(layer, plot$ggchord$data))
    paired <- ggchord_apply_pair_member(input, layer, frame$pair_paths)
    input <- paired$data
    ggchord_check_interval_unit(input, frame$seq_unit, "Feature layer")
    width <- ggchord_geometry_parameter(params$feature_mm, frame$seqs, plot$ggchord,
      "thickness", 2, strands = TRUE)
    width <- lapply(width, `*`, metric)
    body <- ggchord_measure_body(plot, params, input, width, metric, normal, isTRUE(frame$circular))
    ggchord_check_feature_bounds(body$data, frame$sequence_reference$lens)
    body$input <- input
    body$pair_rows <- if (!identical(paired$rows, seq_len(NROW(input)))) paired$rows else NULL
    body$width <- width
    body$normal <- normal
    cache$bodies[[id]] <- body
  }
  invisible(NULL)
}

ggchord_orient_link_endpoints <- function(data) {
  if (!NROW(data)) return(data)
  strand <- ggchord_link_orientation(data)
  reversed <- strand == "opposite"
  data$.ggchord_relative_direction <- ifelse(reversed, "reverse", strand)
  q_minus <- if (!is.null(data$strand) && length(data$strand) > 0L)
    data$strand %in% "-" else rep(FALSE, nrow(data))
  s_minus <- xor(q_minus, reversed)
  data[c("start", "end")] <- list(
    ifelse(q_minus, pmax(data$start, data$end), pmin(data$start, data$end)),
    ifelse(q_minus, pmin(data$start, data$end), pmax(data$start, data$end)))
  data[c("start2", "end2")] <- list(
    ifelse(s_minus, pmax(data$start2, data$end2), pmin(data$start2, data$end2)),
    ifelse(s_minus, pmin(data$start2, data$end2), pmax(data$start2, data$end2)))
  data
}

ggchord_ribbon_layer_geometry <- function(layer, plot, primary, obstacles = primary$obstacles,
    ribbon_data = ggchord_resolve_layer_input(layer, plot$ggchord$data$ribbon_data)) {
  chord <- plot$ggchord
  params <- layer$ggchord_params
  seqs <- primary$seqs
  collinear <- isTRUE(primary$collinear)
  circular <- isTRUE(primary$circular)
  seq_unit <- primary$seq_unit
  ribbon_gap_auto <- is.null(params$ribbon_gap)
  ribbon_gap <- process_sequence_param(params$ribbon_gap %||% 0.15, seqs, "link_gap", 0.15)
  if (!is.numeric(ribbon_gap) || any(!is.finite(ribbon_gap)))
    ggchord_stop("link_gap must contain finite numbers")
  ribbon_gap_mm <- ggchord_ribbon_gap_mm(params, seqs, layer,
    if (isTRUE(layer$inherit.aes)) plot$mapping else NULL)
  ribbon_offset <- ggchord_connection_offsets(params, seqs,
    chord$display_instances, chord$complete_display_instances, chord$complete_reference_ids)
  ribbon_clearance <- if (ribbon_gap_auto || isTRUE(plot$coordinates$radial_inner_automatic))
    ggchord_backbone_clearance(plot, seqs) else NULL
  ribbon_ctrl_pt <- if (collinear) params$ribbon_ctrl_point else
    params$ribbon_ctrl_point %||% c(0, 0)
  seq_curvature <- process_sequence_param(chord$sequence_layout$curvature, seqs,
    "layout_sequences(curvature)", if (collinear) 0 else 1)
  if (inherits(plot$coordinates, "CoordChord") && !circular && !collinear &&
      identical(params$link_avoid, "smooth") && all(seq_curvature == 1) &&
      identical(params$tip, "none") && identical(params$fill_mode, "solid") &&
      !isTRUE(params$position_explicit) && inherits(ribbon_ctrl_pt, "ggchord_link_route") &&
      identical(ribbon_ctrl_pt$route, "curve") &&
      length(layer$aes_params$colour) == 1L && is.na(layer$aes_params$colour))
    ribbon_ctrl_pt$check_corner_gap <- TRUE
  ribbon_stat_data <- if (!is.null(params$link_stat)) ribbon_data else NULL
  ribbon_stat_report <- if (is.null(ribbon_stat_data)) NULL else data.frame(
    source_rows = I(ggchord_link_source_members(ribbon_stat_data)))
  if (NROW(ribbon_data)) {
    ggchord_validate_position_controls(ribbon_data, character(), "geom_link_ribbon()")
    ribbon_data <- ggchord_orient_link_endpoints(ribbon_data)
  }
  display_rows <- if (collinear && is.data.frame(primary$sequence_layout) &&
      "row_index" %in% names(primary$sequence_layout))
    setNames(primary$sequence_layout$row_index, seqs) else NULL
  if (identical(seq_unit, "aa") && !is.null(ribbon_data) && nrow(ribbon_data)) {
    columns <- c("start", "end", "start2", "end2")
    ggchord_require_columns(ribbon_data, columns, "Protein alignments")
    for (column in columns) ggchord_conversion_coordinates(ribbon_data, column, "Protein alignments")
  }
  ggchord_check_interval_unit(ribbon_data, seq_unit, "Ribbon layer")
  ribbon_selection <- ggchord_select_ribbons(ribbon_data, seqs, params, collinear, display_rows,
    cyclic = isTRUE(plot$coordinates$ggchord_radial))
  ribbon_data <- ribbon_selection$data
  ribbon_ctrl_pt <- ggchord_link_control_rows(ribbon_ctrl_pt, ribbon_data$.ggchord_source_row)
  ribbon_alpha <- params$ribbon_alpha %||% 0.6
  ribbon_color_scheme <- params$ribbon_color_scheme %||% "single"
  ribbon_colors <- params$ribbon_colors %||% "steelblue"
  ribbon_normal_mm <- ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates))
  ribbon_direction <- params$ribbon_direction %||% "none"
  ribbon_direction_colors <- params$ribbon_direction_colors %||% c(same = "black", reverse = "grey50")
  ribbon_direction_linetypes <- params$ribbon_direction_linetypes %||% c(same = "solid", reverse = "dashed")
  ribbon_direction_alpha <- params$ribbon_direction_alpha %||% c(same = 1, reverse = 0.45)
  ribbon_polys <- NULL
  if (collinear) {
    p <- list(
      ribbon_data = ribbon_data,
      ribbon_color_scheme = ribbon_color_scheme,
      ribbon_colors = ribbon_colors,
      ribbon_alpha = ribbon_alpha,
      ribbon_alpha_by = params$ribbon_alpha_by,
      ribbon_alpha_range = params$ribbon_alpha_range %||% c(0.15, 0.9),
      ribbon_color_by = params$ribbon_color_by,
      ribbon_outline_by = params$ribbon_outline_by,
      ribbon_outline_colors = params$ribbon_outline_colors,
      ribbon_linetype_by = params$ribbon_linetype_by,
      ribbon_linetypes = params$ribbon_linetypes,
      ribbon_direction = ribbon_direction,
      ribbon_direction_colors = ribbon_direction_colors,
      ribbon_direction_linetypes = ribbon_direction_linetypes,
      ribbon_direction_alpha = ribbon_direction_alpha,
      ribbon_obstacles = obstacles %||% ggchord_empty_obstacles(),
      link_avoid = params$link_avoid %||% "none",
      ribbon_ctrl_point = ribbon_ctrl_pt,
      ribbon_normal_mm = ribbon_normal_mm,
      ribbon_gap_auto = ribbon_gap_auto,
      ribbon_gap_mm = ribbon_gap_mm,
      ribbon_clearance = ribbon_clearance,
      ribbon_avoid_strength = params$avoid_strength %||% 0.5,
      ribbonGap = ribbon_gap,
      ribbon_offset = ribbon_offset,
      defer_connection_bend = isTRUE(plot$coordinates$ggchord_radial) ||
        isTRUE(plot$coordinates$ggchord_sankey),
      collinear_radial = isTRUE(plot$coordinates$ggchord_radial),
      collinear_vertical = isTRUE(plot$coordinates$ggchord_sankey) ||
        identical(plot$coordinates$collinear_seq_axis, "vertical"),
      collinear_crossrow_styles = ggchord_collinear_row_styles(plot$coordinates)
    )
    ribbon_polys <- ggchord_collinear_ribbons(p, primary)
  } else {
    ref <- primary$sequence_reference
    step <- ggchord_layout_ribbon_step(
      debug = isTRUE(chord$global$debug),
      ends = ref$ends, lens = ref$lens,
      link_avoid = params$link_avoid %||% "none",
      orientation = ref$orientation,
      ribbon_alpha = ribbon_alpha,
      ribbon_alpha_by = params$ribbon_alpha_by,
      ribbon_alpha_range = params$ribbon_alpha_range %||% c(0.15, 0.9),
      ribbon_color_by = params$ribbon_color_by,
      ribbon_color_scheme = ribbon_color_scheme,
      ribbon_colors = ribbon_colors,
      ribbon_ctrl_point = ribbon_ctrl_pt,
      ribbon_data = ribbon_data,
      ribbon_direction = ribbon_direction,
      ribbon_direction_alpha = ribbon_direction_alpha,
      ribbon_direction_colors = ribbon_direction_colors,
      ribbon_direction_linetypes = ribbon_direction_linetypes,
      ribbon_gap_auto = ribbon_gap_auto,
      ribbon_offset = ribbon_offset,
      ribbon_clearance = ribbon_clearance,
      ribbon_normal_mm = ribbon_normal_mm,
      ribbon_gap_mm = ribbon_gap_mm,
      ribbon_avoid_strength = params$avoid_strength %||% 0.5,
      ribbon_linetype_by = params$ribbon_linetype_by,
      ribbon_linetypes = params$ribbon_linetypes,
      ribbon_obstacles = obstacles %||% ggchord_empty_obstacles(),
      ribbon_outline_by = params$ribbon_outline_by,
      ribbon_outline_colors = params$ribbon_outline_colors,
      ribbonGap = ribbon_gap,
      seq_refs = ref$refs,
      seqRadius = ref$radius,
      seq_unit = primary$seq_unit %||% "bp",
      seqs = seqs,
      starts = ref$starts,
      ring = primary$seq_ring
    )
    ribbon_polys <- step$ribbon_polys
    rotation <- primary$rotation %||% 0
    if (!is.null(ribbon_polys) && nrow(ribbon_polys))
      ribbon_polys <- ggchord_rotate_layout_data(ribbon_polys, rotation * pi / 180, rotation)
  }
  list(
    ribbon_polys = ribbon_polys,
    ribbon_stat_data = ribbon_stat_data,
    ribbon_stat_report = ribbon_stat_report,
    ribbon_selection = ribbon_selection$report,
    ribbon_clearance = ribbon_clearance
  )
}

ggchord_place_bodies <- function(cache, plan) {
  frame <- cache$reference
  for (id in names(cache$bodies)) {
    body <- cache$bodies[[id]]
    data <- body$data
    positions <- plan$rows[[id]]
    if (!is.null(body$geometry) && identical(body$geometry_positions, positions)) next
    if (!is.null(positions)) data[names(positions)] <- positions
    if (isTRUE(frame$collinear)) {
      p <- list(gene_data = data, geneWidth = body$width, seqs = frame$seqs,
        draw_gene_geometry = TRUE, feature_normal_axis = body$normal)
      geometry <- ggchord_collinear_gene_geometry(p, frame)
    } else {
      ref <- frame$sequence_reference
      data$.source_row <- seq_len(nrow(data))
      genes <- ggchord_expand_feature_render_runs(data, lengths = ref$lens, circular = frame$circular,
        continuous = ggchord_is_continuous_unit(frame$seq_unit %||% ref$seq_unit))
      radius <- function(gene, sid, strand, angle)
        ggchord_arc_feature_radius(gene, sid, strand, angle, ref$radius, ref$refs)
      geometry <- ggchord_arc_gene_polygons(genes, TRUE, body$width, ref$lens, ref$refs,
        frame$circular, ref$orientation, ref$starts, ref$ends, ref$radius, radius,
        2 * ggchord_units_per_mm(), "shrink",
        is_cont = ggchord_is_continuous_unit(frame$seq_unit %||% ref$seq_unit))
      rotation <- frame$rotation %||% 0
      geometry <- ggchord_rotate_layout_data(geometry, rotation * pi / 180, rotation)
      if (nrow(geometry)) geometry <- geometry[order(geometry$group, geometry$ord), ]
    }
    cache$bodies[[id]]$geometry <- geometry
    cache$bodies[[id]]$geometry_positions <- positions
  }
}

ggchord_body_layout <- function(frame, body) {
  frame$gene_polys <- body$geometry
  frame$feature_shape_pal <- body$palette
  frame$feature_shape_order <- body$order
  frame$gene_color_scheme <- "manual"
  frame
}

ggchord_panel_results <- function(plot, layout) {
  plan <- plot$ggchord$build_plan
  labels <- names(Filter(function(x) identical(x$type, "domain_label"), plan$layers))
  geometry <- layout$layer_geometry
  list(input = lapply(plan$layers, `[[`, "data"),
    reference = list(source = plot$ggchord$reference_table, instances = plot$ggchord$instance_table,
      paths = layout$sequence_reference),
    layer_data = layout$layer_inputs,
    geometry = geometry[setdiff(names(geometry), labels)],
    label = geometry[intersect(names(geometry), labels)],
    scene = list(order = plan$draw, limits = layout$extremes))
}
