# Data frames lose shared object identity on an RDS round trip. Record verified
# sharing on plot-owned layers while the caller's original tables are available.
ggchord_register_annotation_sources <- function(plot, old_count) {
  inherited <- if (length(plot$ggchord$candidates$features) == 1L)
    plot$ggchord$data$feature_data
  annotation_data <- function(layer) {
    if (isTRUE(layer$ggchord_params$type %in% c("annotation", "gene", "gene_label",
        "gene_label_repel", "restriction_site", "domain_label")) &&
        !identical(layer$ggchord_params$label_kind, "sequence"))
      layer$ggchord_input_data %||% inherited
  }
  for (i in seq.int(old_count + 1L, length(plot$layers))) {
    layer <- plot$layers[[i]]
    data <- annotation_data(layer)
    if (is.null(data) || is.function(data)) next
    key <- NULL
    previous <- which(vapply(plot$layers[seq_len(i - 1L)], function(other)
      is_reference(data, annotation_data(other)), logical(1)))
    if (length(previous)) {
      j <- previous[1L]
      owner <- plot$layers[[j]]
      key <- owner$ggchord_params$annotation_source_key
      if (is.null(key)) {
        key <- new.env(parent = emptyenv())
        owner <- reconstruct_layer(owner, owner$data, mapping = owner$mapping)
        owner$ggchord_params$annotation_source_key <- key
        plot$layers[[j]] <- owner
      }
    }
    if (identical(key, layer$ggchord_params$annotation_source_key)) next
    layer <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
    layer$ggchord_params$annotation_source_key <- key
    plot$layers[[i]] <- layer
  }
  plot
}

# The measured circular arrow envelope and its legend use the same shoulder.
ggchord_resolve_feature_geometry_context <- function(plot) {
  circular <- isTRUE(plot$coordinates$ggchord_circular)
  if (!circular) return(plot)
  plot$layers <- lapply(plot$layers, function(layer) {
    params <- layer$ggchord_params
    if (!identical(params$type, "gene") ||
        !ggchord_circular_arrow_band(circular, params$feature_role)) return(layer)
    copy <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
    copy$geom_params$arrow_key$fixed_body_width <- TRUE
    copy
  })
  plot
}
