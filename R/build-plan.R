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
  cache$reference <- frame
  cache$bodies <- list()
  normal <- ggchord_path_normal_axis(coord)
  metric <- ggchord_units_per_mm(normal)
  for (layer in layers[types == "gene_poly"]) {
    id <- layer$ggchord_layer_id
    params <- layer$ggchord_params
    params$feature_outline_mm <- 2 * ggchord_outline_half_mm(layer, plot$mapping)
    input <- params$gene_data_override %||% ggchord_resolve_layer_input(layer,
      ggchord_layer_fallback(layer, plot$ggchord$data))
    ggchord_check_interval_unit(input, frame$seq_unit, "Feature layer")
    width <- ggchord_geometry_parameter(params$feature_mm, frame$seqs, plot$ggchord,
      "thickness", 2, strands = TRUE)
    width <- lapply(width, `*`, metric)
    body <- ggchord_measure_body(plot, params, input, width, metric, normal, isTRUE(frame$circular))
    ggchord_check_feature_bounds(body$data, frame$sequence_reference$lens)
    body$input <- input
    body$width <- width
    body$normal <- normal
    cache$bodies[[id]] <- body
  }
  invisible(NULL)
}

ggchord_place_bodies <- function(cache, plan) {
  frame <- cache$reference
  for (id in names(cache$bodies)) {
    body <- cache$bodies[[id]]
    data <- body$data
    positions <- plan$rows[[id]]
    if (!is.null(positions)) data[names(positions)] <- positions
    if (isTRUE(frame$collinear)) {
      p <- list(gene_data = data, geneWidth = body$width, seqs = frame$seqs,
        draw_gene_geometry = TRUE, feature_normal_axis = body$normal)
      geometry <- ggchord_collinear_gene_geometry(p, frame)
    } else {
      ref <- frame$sequence_reference
      data$.source_row <- seq_len(nrow(data))
      genes <- ggchord_expand_feature_render_runs(data, lengths = ref$lens, circular = frame$circular)
      radius <- function(gene, sid, strand, angle)
        ggchord_arc_feature_radius(gene, sid, strand, angle, ref$radius, ref$refs)
      geometry <- ggchord_arc_gene_polygons(genes, TRUE, body$width, ref$lens, ref$refs,
        frame$circular, ref$orientation, ref$starts, ref$ends, ref$radius, radius,
        2 * ggchord_units_per_mm(), "shrink")
      rotation <- frame$rotation %||% 0
      geometry <- ggchord_rotate_layout_data(geometry, rotation * pi / 180, rotation)
      if (nrow(geometry)) geometry <- geometry[order(geometry$group, geometry$ord), ]
    }
    cache$bodies[[id]]$geometry <- geometry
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
