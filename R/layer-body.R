# Shape resolution and physical measurements are shared by placement and drawing.
ggchord_measure_body <- function(plot, gene_params, gene_data_layout, geneWidth,
                                 normal_metric, metric_axis, circular) {
  chord <- plot$ggchord
  if (!is.null(gene_data_layout) && !"anno" %in% names(gene_data_layout)) {
    gene_data_layout$anno <- rep(NA_character_, nrow(gene_data_layout))
  }
  feature_shape_pal <- NULL
  feature_shape_order <- NULL
  if ((isTRUE(gene_params$is_feature) || isTRUE(gene_params$gene_shape_override)) &&
      !is.null(gene_data_layout) &&
      nrow(gene_data_layout) > 0L) {
    raw_shape <- as.character(
      gene_data_layout$.feature_shape_raw %||%
        rep(gene_params$feature_shape %||% "arrow_block", nrow(gene_data_layout))
    )
    feature_shape_order <- unique(raw_shape)
    shape_values <- raw_shape
    if (isTRUE(gene_params$feature_shape_mapped)) {
      shape_scale <- gene_params$shape_scale %||% plot$scales$get_scales("shape")
      if (is.null(shape_scale))
        ggchord_stop("geom_feature(): mapped shape requires an explicit shape scale")
      shape_scale <- shape_scale$clone()
      shape_scale$train(unique(c(chord$facet_feature_shape_order, raw_shape)))
      shape_values <- as.character(shape_scale$map(raw_shape))
      feature_shape_pal <- setNames(
        shape_values[match(feature_shape_order, raw_shape)], feature_shape_order)
    }
    values <- unique(shape_values)
    specs <- lapply(values, ggchord_parse_feature_shape)
    by_row <- specs[match(shape_values, values)]
    mapped_shape <- vapply(by_row, `[[`, character(1), "name")
    for (spec in specs) {
      if (spec$name == "arrow" && (identical(spec$orientation, "across") ||
          isTRUE(spec$direction %in% c("toward", "away")) || !is.null(spec$body_length)))
        ggchord_stop("Interval arrows extend along the source span")
    }
    reverse <- vapply(by_row, function(spec) identical(spec$direction, "reverse"), logical(1))
    if (any(reverse)) {
      strand <- as.character(gene_data_layout$strand)
      strand[reverse] <- unname(c("+" = "-", "-" = "+", "." = ".", "+/-" = "+/-")[strand[reverse]])
      gene_data_layout$strand <- strand
    }
    if (any(!mapped_shape %in% ggchord_feature_shapes))
      ggchord_stop("geom_feature(): shape scale must produce interval shapes")
    along_axis <- if (!is.null(metric_axis)) if (metric_axis == "x") "y" else "x"
    gene_data_layout$.feature_head_width <- vapply(by_row, function(spec)
      spec$head_width %||% NA_real_, numeric(1)) * normal_metric
    gene_data_layout$.feature_short <- vapply(by_row, function(spec)
      spec$short_feature %||% "shrink", character(1))
    gene_data_layout$.shape_spec <- shape_values
    gene_data_layout$.feature_body_width <- vapply(by_row, function(spec)
      if (spec$name %in% c("lollipop", "tick")) NA_real_ else spec$body_width %||% NA_real_,
      numeric(1)) * normal_metric
    gene_data_layout$.feature_tail_width <- vapply(by_row, function(spec)
      spec$tail_width %||% NA_real_, numeric(1)) * normal_metric
    gene_data_layout$.feature_profile <- I(by_row)
    gene_data_layout <- as.data.frame(gene_data_layout, stringsAsFactors = FALSE)
    biological <- gene_data_layout$.feature_biological_strand
    directional <- vapply(by_row, function(spec)
      any(c(spec$head_shape, spec$tail_shape) %in% c("triangle", "notch")), logical(1))
    unknown <- biological == "." & (mapped_shape %in% ggchord_feature_heads | directional)
    if (identical(gene_params$unknown_strand, "error") && any(unknown))
      ggchord_stop("geom_feature(): directional shapes require a known strand")
    mapped_shape[unknown] <- "block"
    # All interval shortcuts share geom_feature()'s closed-cell extent.
    # A one-cell gene or primer is an interval, not a site.
    gene_data_layout$.feature_full_cells <- TRUE
    gene_data_layout$.feature_shape <- mapped_shape
    gene_data_layout$.feature_width_factor <- rep(1, length(mapped_shape))

  }
  if (!is.null(gene_data_layout) && nrow(gene_data_layout)) {
    gene_data_layout$.feature_width <- vapply(seq_len(nrow(gene_data_layout)),
      function(i) {
        sid <- as.character(gene_data_layout$seq_id[i])
        strand <- as.character(gene_data_layout$strand[i])
        base_width <- geneWidth[[sid]][strand]
        base_width * as.numeric(
          gene_data_layout$.feature_width_factor[i] %||% 1
        )
      }, numeric(1))
    gene_data_layout$.feature_nominal_width <- gene_data_layout$.feature_width
    body_width <- gene_data_layout$.feature_body_width
    custom <- which(!is.na(body_width))
    gene_data_layout$.feature_width_factor[custom] <-
      body_width[custom] / gene_data_layout$.feature_width[custom]
    gene_data_layout$.feature_width[custom] <- body_width[custom]
    band <- ggchord_circular_arrow_band(circular, gene_params$feature_role)
    if (!is.null(gene_data_layout$.feature_profile)) {
      head_mm <- mapply(ggchord_arrow_head_mm, gene_data_layout$.feature_profile,
        gene_data_layout$.feature_width / normal_metric, MoreArgs = list(circular_band = band))
      gene_data_layout$.feature_head_length <- as.numeric(head_mm) * ggchord_units_per_mm(along_axis)
    }
    outline <- gene_params$feature_outline_mm %||% .25
    lift <- if (length(outline) && any(is.finite(outline))) max(outline[is.finite(outline)]) else 0
    head <- gene_data_layout$.feature_head_width %||% rep(NA_real_, nrow(gene_data_layout))
    if (band) {
      shoulder <- gene_data_layout$.feature_shape %in% "arrow_block"
      gene_data_layout$.feature_fixed_body_width <- shoulder
      default <- shoulder & is.na(head)
      head[default] <- ggchord_circular_arrow_head_ratio * gene_data_layout$.feature_width[default]
    }
    gene_data_layout$.feature_head_width <- head
    lollipops <- gene_data_layout$.feature_shape %in% "lollipop" & is.na(head)
    head[lollipops] <- 1.16 * gene_data_layout$.feature_width[lollipops]
    head[is.na(head)] <- gene_data_layout$.feature_width[is.na(head)]
    tail <- gene_data_layout$.feature_tail_width %||% NA_real_
    # Feature polygons use ggplot2 strokes, which grid sends to devices in
    # 1/96-inch line units. Physical lane gaps remain in millimetres.
    if (circular) lift <- lift * ggplot2::.pt * 25.4 / 96
    gene_data_layout$.position_outline_mm <- rep(lift, nrow(gene_data_layout))
    gene_data_layout$.feature_clearance_width <- pmax(gene_data_layout$.feature_width, head, tail,
      na.rm = TRUE) +
      lift * normal_metric
  }
  list(data = gene_data_layout, palette = feature_shape_pal, order = feature_shape_order)
}
