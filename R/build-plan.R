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
  if (!isTRUE(coord$ggchord_collinear) || isTRUE(coord$ggchord_radial) ||
      isTRUE(coord$ggchord_sankey)) return()
  layers <- plot$layers
  types <- vapply(layers, function(l) l$ggchord_type %||% "native", character(1))
  if (any(types %in% c("ribbon", "gene_label", "gene_label_repel"))) return()
  frame <- compute_chord_geometry_single(plot, cache, layers = layers[types != "gene_poly"])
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
    body <- ggchord_measure_body(plot, params, input, width, metric, normal, FALSE)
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
    p <- list(gene_data = data, geneWidth = body$width, seqs = frame$seqs,
      draw_gene_geometry = TRUE, feature_normal_axis = body$normal)
    cache$bodies[[id]]$geometry <- ggchord_collinear_gene_geometry(p, frame)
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
