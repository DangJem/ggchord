# The final scene records the same data and device context that feed the
# renderer. Layer and component keys are retained independently of paint order.
ggchord_scene <- function(built, layout, context) {
  ids <- vapply(built$plot$layers, function(layer) layer$ggchord_layer_id %||% "", character(1))
  order <- unique(ids[nzchar(ids)])
  structure(list(layout = layout, built = built, context = context,
    seq_data = built$plot$ggchord$data$seq_data,
    draw_order = order,
    references = list(source = built$plot$ggchord$reference_table,
      instances = layout$display_instances %||% built$plot$ggchord$instance_table,
      axes = layout$axis_layout),
    layers = layout$layer_geometry, tracks = layout$track_registry,
    diagnostics = list(placements = layout$annotation_positions,
      connections = layout$connection_report, tracks = layout$track_diagnostics)),
    class = "ggchord_scene")
}

ggchord_snapshot_track_ranges <- function(snapshot, tracks, label) {
  leaves <- snapshot$result$leaves
  result <- list()
  for (leaf in leaves) {
    registry <- leaf$layout$track_registry
    if (NROW(registry)) {
      for (id in unique(registry$track_id)) {
        part <- registry[registry$track_id == id, , drop = FALSE]
        fitted <- unlist(part$limits, use.names = FALSE)
        if (!length(fitted)) next
        scale <- leaf$layout$track_scales[[id]]
        result[[length(result)+1L]] <- data.frame(track = id,
          lower = min(fitted), upper = max(fitted),
          transform = scale$get_transformation()$name,
          unit = part$unit[1L], measure = part$measure[1L])
      }
    } else {
      plot <- leaf$built$plot
      domains <- plot$ggchord$grid_track_domains
      for (id in names(domains)) {
        domain <- domains[[id]]
        if (!isTRUE(domain$has_domain)) next
        scale <- domain$scale
        fitted <- scale$get_transformation()$inverse(scale$get_limits())
        result[[length(result)+1L]] <- data.frame(track = id, lower = min(fitted),
          upper = max(fitted), transform = scale$get_transformation()$name,
          unit = scale$ggchord_track_unit %||% NA_character_,
          measure = plot$ggchord$track_quantities[[id]]$measure %||% NA_character_)
      }
    }
  }
  data <- ggchord_rbind_fill(result)
  if (!NROW(data)) ggchord_stop("No measured numerical track domain")
  tracks <- tracks %||% unique(data$track)
  if (any(!tracks %in% data$track)) ggchord_stop("Unknown measured track")
  do.call(rbind, lapply(tracks, function(id) {
    d <- data[data$track == id,]
    if (length(unique(d$transform)) != 1L) ggchord_stop("Incompatible measured track transformations")
    field <- function(name) {
      values <- unique(d[[name]])
      known <- values[!is.na(values)]
      if (length(known) > 1L) ggchord_stop("Incompatible measured track ", name)
      if (length(known) && !anyNA(values)) known else NA_character_
    }
    unit <- field("unit"); measure <- field("measure")
    data.frame(track = id, limits = I(list(c(min(d$lower), max(d$upper)))),
      unit = unit, measure = measure, plots = I(list(label)),
      status = if (is.na(unit) || is.na(measure)) "unknown" else "available")
  }))
}


# Source and instance membership are captured with the measured geometry.
ggchord_scene_reference <- function(scene, axis = NULL) {
  layout <- scene$layout
  if (!is.null(layout$character_data)) return(ggchord_query_character_reference(layout$character_data))
  if (!is.null(axis) && NROW(layout$axis_layout)) {
    cols <- intersect(c("seq_id", "source_seq_id", "source_origin", "length", "domain_type", ".domain_start"),
      names(layout$axis_layout))
    frame <- unique(layout$axis_layout[layout$axis_layout$axis == axis, cols, drop = FALSE])
    r_start <- ggchord_domain_start(frame$seq_id, frame)
    r_end <- ggchord_domain_end(frame$seq_id, frame)
    return(data.frame(seq_id = frame$seq_id, instance_id = frame$seq_id,
      source_seq_id = frame$source_seq_id, source_origin = frame$source_origin,
      ref_start = r_start, local_start = r_start,
      local_end = r_end, domain_type = frame$domain_type))
  }
  refs <- scene$references$source %||% scene$seq_data
  instances <- scene$references$instances
  if (is.null(instances)) instances <- data.frame(seq_id = refs$seq_id,
    instance_id = refs$seq_id,
    window_start = ggchord_domain_start(refs$seq_id, refs),
    window_end = ggchord_domain_end(refs$seq_id, refs))
  at <- match(instances$seq_id, refs$seq_id)
  source <- ggchord_focus_source(refs)
  r_start <- ggchord_domain_start(instances$seq_id, refs)
  r_end <- ggchord_domain_end(instances$seq_id, refs)
  data.frame(seq_id = instances$seq_id, instance_id = instances$instance_id,
    source_seq_id = source$seq_id[at], source_origin = source$origin[at],
    ref_start = r_start,
    local_start = instances$window_start %||% r_start,
    local_end = instances$window_end %||% r_end,
    domain_type = (refs$domain_type %||% rep("cell", nrow(refs)))[at])
}
