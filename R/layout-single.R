# Compute geometry for one sequence layout and its drawing layers.
compute_chord_geometry_single <- function(plot, geometry_cache = NULL,
                                          layers = plot$layers) {
  # Step 1: collect data and parameters from the plot object
  chord <- plot$ggchord
  if (is.null(chord)) {
    ggchord_stop("Not a valid ggchord object: no data stored on the plot. ",
         "Please build the plot with ggchord().")
  }
  data_list <- chord$data
  global    <- chord$global

  seq_params    <- list()
  ribbon_params <- list()
  gene_params   <- list()
  gene_owner <- NULL
  ribbon_data_override <- NULL
  ribbon_layer <- NULL
  gene_data_override <- NULL
  region_data_override <- NULL
  gene_label_params <- list()
  gene_repel_params <- list()
  axis_params   <- list()
  seq_label_params <- list()
  seq_region_params <- list()
  seq_layer_requested <- FALSE
  ribbon_layer_requested <- FALSE
  gene_geometry_layer_requested <- FALSE
  gene_label_layer <- FALSE
  gene_repel_layer <- FALSE

  for (lyr in layers) {
    pp <- lyr$ggchord_params
    if (is.null(pp)) next
    switch(pp$type,
      seq               = {
        seq_params <- pp
        seq_layer_requested <- TRUE
      },
      ribbon            = {
        ribbon_params <- pp
        ribbon_layer <- lyr
        ribbon_layer_requested <- TRUE
        ribbon_data_override <- ggchord_resolve_layer_input(
          lyr, data_list$ribbon_data
        )
      },
      gene              = {
        gene_params <- pp
        gene_owner <- lyr$ggchord_layer_id
        gene_params$feature_outline_mm <- 2 * ggchord_outline_half_mm(lyr, plot$mapping)
        gene_geometry_layer_requested <- TRUE
        gene_data_override <- pp$gene_data_override %||%
          ggchord_resolve_layer_input(lyr, ggchord_annotation_fallback(data_list))

      },
      gene_label        = {
        gene_label_params <- pp
        gene_label_layer <- TRUE
        label_data <- ggchord_resolve_layer_input(lyr, ggchord_annotation_fallback(data_list))
        gene_label_params$label_text <- label_data$anno
        if (!isTRUE(gene_geometry_layer_requested)) {
          gene_data_override <- label_data
        }
      },
      gene_label_repel  = {
        gene_repel_params <- pp
        gene_repel_layer <- TRUE
        label_data <- ggchord_resolve_layer_input(lyr, ggchord_annotation_fallback(data_list))
        gene_repel_params$label_text <- label_data$anno
        if (!isTRUE(gene_geometry_layer_requested)) {
          gene_data_override <- label_data
        }
      },
      seq_label         = seq_label_params <- pp,
      seq_region        = {
        seq_region_params <- pp
        region_data_override <- ggchord_resolve_layer_input(lyr, ggchord_layer_fallback(lyr, data_list))
      }

    )
  }

  arrangement <- chord$sequence_layout
  # --- Process sequences ---
  seq_data <- data_list$seq_data
  domain_types <- ggchord_domain_types(seq_data, "ggchord layout")
  cell_widths <- ggchord_cell_widths(seq_data, "ggchord layout")
  seqs     <- seq_data$seq_id
  lens     <- setNames(seq_data$length, seqs)

  if (!is.null(arrangement$order)) {
    if (!is.character(arrangement$order) || !length(arrangement$order) ||
        anyNA(arrangement$order) || anyDuplicated(arrangement$order) ||
        !all(arrangement$order %in% seqs)) {
      ggchord_stop("layout_sequences(): order must contain known sequence IDs from the displayed reference")
    }
    seqs <- arrangement$order
  }
  lens <- lens[seqs]
  n <- length(seqs)

  seq_labels    <- process_sequence_param(seq_params$seq_labels, seqs,
                                          "seq_labels", default_value = seqs)
  seqRadius     <- process_sequence_param(arrangement$radius, seqs,
                                          "layout_sequences(radius)", 1)
  orientation   <- process_sequence_param(arrangement$orientation, seqs,
                                          "layout_sequences(orientation)", 1)
  collinear <- isTRUE(plot$coordinates$ggchord_collinear)
  clockwise <- identical(plot$coordinates$reference_direction, "clockwise")
  if (clockwise) orientation <- -orientation
  seq_gap       <- if (collinear) ggchord_row_gap(plot, arrangement, seqs) else
    process_sequence_param(arrangement$gap, seqs, "angular_gap", 0)
  seq_curvature <- process_sequence_param(arrangement$curvature, seqs,
                                          "layout_sequences(curvature)", if (collinear) 0 else 1)

  circular <- isTRUE(plot$coordinates$ggchord_circular)
  if (circular && identical(plot$coordinates$rings %||% "single", "single")) {
    source <- chord$display_instances$seq_id %||% seqs
    if (length(unique(source)) != 1L)
      ggchord_stop("coord_circular() requires one reference per panel")
  }

  seq_ring <- chord$display_instances$ring_id
  if (!is.null(arrangement$ring_ids)) {
    seq_ring <- unname(arrangement$ring_ids[seqs])
    seqRadius <- ggchord_ring_radii(plot, arrangement, seqs, seqRadius)
  }
  if (!is.null(seq_ring))
    seq_ring <- if (!is.null(arrangement$ring_ids)) setNames(seq_ring, seqs) else
      setNames(seq_ring[match(seqs, chord$display_instances$key)], seqs)

  if (!is.numeric(seqRadius) || any(!is.finite(seqRadius)) || any(seqRadius <= 0)) {
    ggchord_stop("seq_radius must contain finite positive numbers")
  }
  if (!is.numeric(orientation) || any(!is.finite(orientation)) ||
      any(!orientation %in% c(-1, 1))) {
    ggchord_stop("layout_sequences(): orientation can only be 1 or -1")
  }
  if (!is.numeric(seq_gap) || any(!is.finite(seq_gap) | seq_gap < 0))
    ggchord_stop("Reference gaps must be finite and nonnegative")
  if (!is.numeric(seq_curvature) || any(!is.finite(seq_curvature))) {
    ggchord_stop("layout_sequences(curvature) must contain finite numbers")
  }

  if (!is.null(seq_params$seq_colors)) {
    seq_colors <- process_sequence_param(seq_params$seq_colors, seqs, "seq_colors")
  } else {
    pal <- if (isTRUE(plot$coordinates$ggchord_circular)) "#252525" else
      chord_default_palette(n)
    seq_colors <- setNames(rep_len(pal, length(seqs)), seqs)
  }

  # --- Process ribbons ---
  ribbon_gap_auto <- is.null(ribbon_params$ribbon_gap)
  ribbonGap  <- process_sequence_param(ribbon_params$ribbon_gap %||% 0.15,
                                       seqs, "link_gap", 0.15)
  ribbon_gap_mm <- ggchord_ribbon_gap_mm(ribbon_params, seqs, ribbon_layer,
    if (isTRUE(ribbon_layer$inherit.aes)) plot$mapping else NULL)
  ribbon_offset <- ggchord_connection_offsets(ribbon_params, seqs,
    chord$display_instances, chord$complete_display_instances, chord$complete_reference_ids)
  ribbon_clearance <- if ((ribbon_layer_requested && ribbon_gap_auto) ||
      isTRUE(plot$coordinates$radial_inner_automatic))
    ggchord_backbone_clearance(plot, seqs) else NULL
  ribbon_color_scheme <- ribbon_params$ribbon_color_scheme %||% "identity_pct"
  ribbon_color_by     <- ribbon_params$ribbon_color_by
  ribbon_color_limits <- ribbon_params$ribbon_color_limits
  ribbon_color_breaks <- ribbon_params$ribbon_color_breaks
  ribbon_color_name   <- ribbon_params$ribbon_color_name
  ribbon_alpha    <- ribbon_params$ribbon_alpha %||% 0.42
  ribbon_alpha_by <- ribbon_params$ribbon_alpha_by
  ribbon_alpha_range <- ribbon_params$ribbon_alpha_range %||% c(0.15, 0.9)
  ribbon_ctrl_pt  <- if (collinear) ribbon_params$ribbon_ctrl_point else
    ribbon_params$ribbon_ctrl_point %||% c(0, 0)
  # Restrict the physical corner correction to plain uninked Chord fronts.
  if (inherits(plot$coordinates, "CoordChord") && !circular && !collinear &&
      identical(ribbon_params$link_avoid, "smooth") && all(seq_curvature == 1) &&
      identical(ribbon_params$tip, "none") && identical(ribbon_params$fill_mode, "solid") &&
      !isTRUE(ribbon_params$position_explicit) && inherits(ribbon_ctrl_pt, "ggchord_link_route") &&
      identical(ribbon_ctrl_pt$route, "curve") &&
      length(ribbon_layer$aes_params$colour) == 1L && is.na(ribbon_layer$aes_params$colour))
    ribbon_ctrl_pt$check_corner_gap <- TRUE
  ribbon_outline_by   <- ribbon_params$ribbon_outline_by
  ribbon_outline_colors <- ribbon_params$ribbon_outline_colors
  ribbon_linetype_by  <- ribbon_params$ribbon_linetype_by
  ribbon_linetypes    <- ribbon_params$ribbon_linetypes
  ribbon_direction    <- ribbon_params$ribbon_direction %||% "none"
  ribbon_direction_colors <- ribbon_params$ribbon_direction_colors %||% c(same = "black", reverse = "grey50")
  ribbon_direction_linetypes <- ribbon_params$ribbon_direction_linetypes %||% c(same = "solid", reverse = "dashed")
  ribbon_direction_alpha <- ribbon_params$ribbon_direction_alpha %||% c(same = 1, reverse = 0.45)

  ribbon_colors <- ribbon_params$ribbon_colors
  if (!ribbon_color_scheme %in% c("identity_pct", "query", "subject", "single")) {
    ggchord_stop("ribbon_color_scheme must be 'identity_pct', 'query', 'subject', or 'single'")
  }
  if (!is.null(ribbon_color_by)) {
    ribbon_color_scheme <- "value"
    ribbon_color_name <- ribbon_color_name %||% ribbon_color_by
  }
  if (!is.numeric(ribbon_alpha) || length(ribbon_alpha) != 1 ||
      !is.finite(ribbon_alpha) || ribbon_alpha < 0 || ribbon_alpha > 1) {
    ggchord_stop("ribbon_alpha must be in the [0, 1] range")
  }
  if (!is.numeric(ribbonGap) || any(!is.finite(ribbonGap))) {
    ggchord_stop("link_gap must contain finite numbers")
  }
  if (!is.null(ribbon_color_limits) &&
      (!is.numeric(ribbon_color_limits) || length(ribbon_color_limits) != 2 ||
       !is.finite(ribbon_color_limits[1]) || !is.finite(ribbon_color_limits[2]) ||
       ribbon_color_limits[1] >= ribbon_color_limits[2])) {
    ggchord_stop("ribbon_color_limits must be a length-2 increasing numeric vector")
  }
  if (!is.null(ribbon_color_breaks) &&
      (!is.numeric(ribbon_color_breaks) || any(!is.finite(ribbon_color_breaks)))) {
    ggchord_stop("ribbon_color_breaks must be a finite numeric vector")
  }
  if (!is.numeric(ribbon_alpha_range) || length(ribbon_alpha_range) != 2 ||
      any(!is.finite(ribbon_alpha_range)) || ribbon_alpha_range[1] < 0 ||
      ribbon_alpha_range[2] > 1 || ribbon_alpha_range[1] > ribbon_alpha_range[2]) {
    ggchord_stop("ribbon_alpha_range must be two increasing values within [0, 1]")
  }
  if (!ribbon_direction %in% c("none", "alpha", "outline", "linetype")) {
    ggchord_stop("ribbon_direction must be 'none', 'alpha', 'outline', or 'linetype'")
  }

  # ribbon_colors validation only runs when ribbon_data is actually present
  ribbon_data <- if (ribbon_layer_requested) {
    ribbon_data_override %||%
      data_list$ribbon_data
  } else {
    NULL
  }
  pure_collinear <- isTRUE(collinear) && !isTRUE(plot$coordinates$ggchord_radial) &&
    !isTRUE(plot$coordinates$ggchord_sankey)
  if (!is.null(arrangement$interval_scale) && !pure_collinear) {
    ggchord_stop("layout_sequences(interval_scale): piecewise interval scaling is supported on coord_collinear()")
  }
  piecewise_map <- if (pure_collinear && !is.null(arrangement$interval_scale)) {
    clipped_scale <- ggchord_clip_interval_scale(
      arrangement$interval_scale, chord$display_instances,
      chord$reference_table %||% seq_data
    )
    ggchord_build_piecewise_map(clipped_scale, seqs, lens, domain_type = domain_types)
  } else NULL
  seq_groups <- if (!is.null(arrangement$groups) && is.data.frame(arrangement$groups)) {
    setNames(as.character(arrangement$groups$seq_group_id), as.character(arrangement$groups$key))
  } else NULL
  eff_length_mode <- arrangement$length_mode %||% "proportional"
  collinear_transform <- if (collinear) ggchord_collinear_transform(
    seqs, lens, orientation, plot$coordinates,
    length_mode = eff_length_mode,
    piecewise = piecewise_map,
    domain_type = domain_types,
    seq_groups = seq_groups
  ) else NULL
  if (collinear) orientation <- collinear_transform$orientation
  ribbon_stat_data <- if (!is.null(ribbon_params$link_stat)) ribbon_data else NULL
  ribbon_stat_report <- if (is.null(ribbon_stat_data)) NULL else data.frame(
    source_rows = I(ggchord_link_source_members(ribbon_stat_data)))
  if (NROW(ribbon_data)) {
    ggchord_validate_position_controls(ribbon_data, character(), "geom_link_ribbon()")
    ribbon_data <- ggchord_orient_link_endpoints(ribbon_data)
  }
  display_rows <- if (collinear && "row_index" %in% names(collinear_transform$table))
    setNames(collinear_transform$table$row_index, seqs) else NULL
  ggchord_check_interval_domain(ribbon_data, domain_types, "Ribbon layer")
  ribbon_selection <- ggchord_select_ribbons(ribbon_data, seqs, ribbon_params, collinear, display_rows,
    cyclic = isTRUE(plot$coordinates$ggchord_radial))
  ribbon_data <- ribbon_selection$data
  ribbon_ctrl_pt <- ggchord_link_control_rows(ribbon_ctrl_pt, ribbon_data$.ggchord_source_row)
  has_ribbon_data <- !is.null(ribbon_data) && nrow(ribbon_data) > 0

  if (has_ribbon_data) {
    if (is.null(ribbon_colors)) {
      ribbon_colors <- switch(ribbon_color_scheme,
        single = "steelblue",
        query  = {
          mix <- 0.5
          sapply(seq_colors, function(col) {
            cols <- col2rgb(col)
            light_cols <- cols + (255 - cols) * mix
            grDevices::rgb(light_cols[1,], light_cols[2,], light_cols[3,],
                maxColorValue = 255)
          })
        },
        subject = {
          mix <- 0.5
          sapply(seq_colors, function(col) {
            cols <- col2rgb(col)
            light_cols <- cols + (255 - cols) * mix
            grDevices::rgb(light_cols[1,], light_cols[2,], light_cols[3,],
                maxColorValue = 255)
          })
        },
        identity_pct = c("#440154FF","#482878FF","#3E4A89FF","#31688EFF",
                    "#26828EFF","#1F9E89FF","#35B779FF","#6DCD59FF",
                    "#B4DE2CFF","#FDE725FF"),
        value = c("#440154FF","#482878FF","#3E4A89FF","#31688EFF",
                    "#26828EFF","#1F9E89FF","#35B779FF","#6DCD59FF",
                    "#B4DE2CFF","#FDE725FF"))
    }
    if (ribbon_color_scheme %in% c("query", "subject")) {
      ribbon_colors <- process_sequence_param(ribbon_colors, seqs,
                                              "ribbon_colors")
    } else if (ribbon_color_scheme %in% c("identity_pct", "value") && length(ribbon_colors) < 2) {
      ggchord_stop("The 'identity_pct'/'value' scheme requires at least two ribbon_colors")
    } else if (ribbon_color_scheme == "single" && length(ribbon_colors) < 1) {
      ggchord_stop("The 'single' scheme requires at least one ribbon_colors")
    }

    if (!is.null(ribbon_color_by)) {
      if (!ribbon_color_by %in% colnames(ribbon_data)) {
        ggchord_stop("ribbon_color_by column '", ribbon_color_by, "' not found in ribbon_data")
      }
      if (!is.numeric(ribbon_data[[ribbon_color_by]]) ||
          any(!is.finite(ribbon_data[[ribbon_color_by]]))) {
        ggchord_stop("ribbon_color_by column '", ribbon_color_by, "' must be numeric and finite")
      }
    }
    if (!is.null(ribbon_alpha_by)) {
      if (!ribbon_alpha_by %in% colnames(ribbon_data)) {
        ggchord_stop("ribbon_alpha_by column '", ribbon_alpha_by, "' not found in ribbon_data")
      }
      if (!is.numeric(ribbon_data[[ribbon_alpha_by]]) ||
          any(!is.finite(ribbon_data[[ribbon_alpha_by]]))) {
        ggchord_stop("ribbon_alpha_by column '", ribbon_alpha_by, "' must be numeric and finite")
      }
    }
    if (!is.null(ribbon_outline_by) &&
        !ribbon_outline_by %in% colnames(ribbon_data)) {
      ggchord_stop("ribbon_outline_by column '", ribbon_outline_by, "' not found in ribbon_data")
    }
    if (!is.null(ribbon_linetype_by) &&
        !ribbon_linetype_by %in% colnames(ribbon_data)) {
      ggchord_stop("ribbon_linetype_by column '", ribbon_linetype_by, "' not found in ribbon_data")
    }
  }

  # --- Process genes ---
  gene_w    <- gene_params$gene_width %||% 0.05
  gene_cs   <- gene_params$gene_color_scheme %||% "strand"
  gene_cols <- gene_params$gene_colors
  if (isTRUE(gene_params$is_feature) && !isTRUE(gene_params$user_feature_fill) && is.null(gene_cols) &&
      is.null(gene_params$feature_fill_mapping)) {
    gene_cols <- ggchord_feature_source_palette(
      gene_data_override %||% ggchord_annotation_fallback(data_list))
  }
  if (isTRUE(gene_params$is_feature) && !is.null(names(gene_cols)) && !is.null(gene_data_override$anno))
    gene_cols <- gene_cols[names(gene_cols) %in% gene_data_override$anno]
  ggchord_check_interval_domain(gene_data_override %||% ggchord_annotation_fallback(data_list), domain_types, "Feature layer")
  gene_ord  <- gene_params$gene_order
  # Gene label settings come from the dedicated geom_gene_label() layer, with
  # the legacy geom_feature(preset = 'gene') arguments as fallback.
  # The repel layer takes priority over the fixed label layer
  lbl <- if (gene_repel_layer) gene_repel_params else gene_label_params
  if (!is.null(lbl$position_explicit)) {
    lbl$position_supplied <- lbl$position_explicit
  }
  gene_ls   <- gene_label_layer || gene_repel_layer ||
    isTRUE(gene_params$show_label_override) ||
    isTRUE(gene_params$gene_label_show)
  gene_lsz  <- lbl$gene_label_size %||%
    gene_params$label_size_override %||%
    gene_params$gene_label_size %||% 3
  gene_lfamily <- lbl$gene_label_family %||% ""
  gene_lfontface <- lbl$gene_label_fontface %||% 1
  gene_llineheight <- lbl$gene_label_lineheight %||% 1.2
  # Repelled labels now use mode-owned deterministic positioning. Manual
  # rotation and offsets remain available through geom_gene_label(), but are
  # intentionally not inherited by geom_gene_label_repel().
  if (gene_repel_layer) {
    gene_lr <- gene_lro <- gene_lco <- 0
    gene_lcl <- TRUE
  } else {
    gene_lr <- lbl$gene_label_rotation %||%
      gene_params$gene_label_rotation %||% 0
    gene_lro <- lbl$gene_label_radial_offset %||%
      gene_params$gene_label_radial_offset %||% 0
    gene_lco <- lbl$gene_label_circum_offset %||%
      gene_params$gene_label_circum_offset %||% 0
    gene_lcl <- if (is.null(lbl$gene_label_circum_limit)) {
      if (is.null(gene_params$gene_label_circum_limit)) TRUE
      else gene_params$gene_label_circum_limit
    } else lbl$gene_label_circum_limit
  }
  gene_lwrap  <- lbl$gene_label_wrap %||% gene_params$gene_label_wrap
  gene_lorientation <- if (gene_repel_layer) {
    if (identical(gene_repel_params$gene_label_layout, "feature")) {
      "feature"
    } else "radial"
  } else {
    lbl$gene_label_orientation %||% "horizontal"
  }
  gene_loverlap <- if (gene_repel_layer) {
    "allow"
  } else {
    lbl$gene_label_overlap %||% "hide"
  }
  gene_lrepel_layer <- gene_repel_layer
  gene_lrepel_maxov <- gene_repel_params$max_overlaps %||% Inf
  gene_lrepel_layout <- gene_repel_params$gene_label_layout %||% "radial"
  feature_label_external <- gene_repel_params$feature_label_external %||% TRUE
  gene_lrepel_fit    <- gene_repel_params$gene_label_fit %||% "wrap"
  gene_label_min_size <- gene_repel_params$gene_label_min_size %||% 1.5
  gene_lrepel_lines  <- gene_repel_params$gene_label_max_lines %||% 2L
  gene_lrepel_side   <- if (gene_repel_layer) {
    if (collinear) gene_repel_params$label_side_requested %||%
      gene_repel_params$gene_label_side %||% "outside" else
        gene_repel_params$gene_label_side %||% "outside"
  } else {
    lbl$gene_label_side %||% "outside"
  }
  gene_lrepel_segment_overlap <-
    gene_repel_params$gene_label_segment_overlap %||% "fade"
  gene_lrepel_segment_overlap_alpha <-
    gene_repel_params$gene_label_segment_overlap_alpha %||% 0.18
  gene_lrepel_ltype  <- gene_repel_params$gene_label_segment_linetype %||% "auto"

  if (!gene_cs %in% c("strand", "manual")) {
    ggchord_stop("gene_color_scheme must be 'strand' or 'manual'")
  }
  if (!is.numeric(gene_lsz) || length(gene_lsz) != 1 || !is.finite(gene_lsz) ||
      gene_lsz <= 0) {
    ggchord_stop("size must be a finite positive number")
  }
  if (!is.null(gene_lwrap) && (!is.numeric(gene_lwrap) ||
      length(gene_lwrap) != 1 || !is.finite(gene_lwrap) || gene_lwrap < 0)) {
    ggchord_stop("label_wrap must be NULL or a finite non-negative number")
  }
  if (!is.numeric(gene_lrepel_maxov) || length(gene_lrepel_maxov) != 1 ||
      is.na(gene_lrepel_maxov) || gene_lrepel_maxov < 0) {
    ggchord_stop("max_overlaps must be a non-negative number or Inf")
  }

  metric_axis <- ggchord_path_normal_axis(plot$coordinates)
  normal_metric <- ggchord_units_per_mm(metric_axis)
  backbone <- if (circular) ggchord_circular_backbone_bounds(plot, seqRadius, normal_metric)
  position_scale <- plot$scales$get_scales("seq_position")
  if (is.null(position_scale) && !is.null(chord$display_instances$window_start))
    position_scale <- scale_seq_continuous(name = NULL)
  seq_guide <- position_scale$ggchord_axis_guide
  shared_axis <- ggchord_shared_axis(plot)
  axis_plot <- ggchord_seq_axis_plot(plot, seq_guide)
  axis_theme <- ggchord_seq_axis_settings(axis_plot, seq_guide)
  inward_axis <- circular && (!isTRUE(position_scale$ggchord_axis_guide_explicit) ||
    identical(seq_guide$side, "negative"))
  show_axis <- !isTRUE(axis_theme$hidden)
  geneWidth <- if (!is.null(gene_params$feature_mm)) {
    widths <- ggchord_geometry_parameter(gene_params$feature_mm, seqs, chord,
      "thickness", 2, strands = TRUE)
    lapply(widths, `*`, normal_metric)
  } else process_gene_param(gene_w, seqs, "thickness", 2 * normal_metric)

  # Feature geometry is resolved before coordinate generation because these
  # values change the actual polygon, not only its appearance. A user-supplied
  # feature-shape scale is cloned and trained here so the layout and legend use
  # exactly the same category-to-shape mapping.
  gene_data_layout <- if (gene_geometry_layer_requested || gene_label_layer ||
      gene_repel_layer) {
    gene_data_override %||% ggchord_annotation_fallback(data_list)
  } else {
    NULL
  }
  if (!is.null(gene_data_layout) && isTRUE(lbl$is_feature_label)) {
    gene_data_layout$.feature_label_repeat <- rep(
      lbl$feature_label_repeat %||% "individual",nrow(gene_data_layout))
  }
  ribbon_obstacles <- plot$ggchord$obstacles %||% ggchord_empty_obstacles()
  body <- ggchord_measure_body(plot, gene_params, gene_data_layout, geneWidth,
    normal_metric, metric_axis, circular)
  gene_data_layout <- body$data
  feature_shape_pal <- body$palette
  feature_shape_order <- body$order
  axis_selection <- ggchord_axis_selection(position_scale$ggchord_axis_sequences,
    chord$complete_reference_ids %||% seqs, chord$complete_display_instances)
  if (!is.null(gene_data_layout)) ggchord_check_feature_bounds(gene_data_layout, lens)
  position_rows <- chord$body_position_plan$rows[[gene_owner %||% ""]]
  if (!is.null(position_rows)) {
    gene_data_layout[names(position_rows)] <- position_rows
  }
  geneLabelRadialOffset <- process_gene_param(gene_lro, seqs,
                                              "gene_label_radial_offset", 0, FALSE)
  geneLabelCircumOffset <- process_gene_param(gene_lco, seqs,
                                              "gene_label_circum_offset", 0, FALSE)
  geneLabelCircumLimit  <- process_gene_param(gene_lcl, seqs,
                                              "gene_label_circum_limit", TRUE, TRUE)
  geneLabelRotation     <- process_gene_param(gene_lr, seqs,
                                              "gene_label_rotation", 0, FALSE)

  # --- Process axes ---
  side_sign <- if (collinear) -1 else 1
  if (identical(seq_guide$side, "negative")) side_sign <- -side_sign
  # Pass physical distances as inches. compute_chord_layout() converts them
  # against the actual curved sequence span once that geometry is available.
  axis_unit_data <- ggchord_unit_inches
  axisGap    <- process_sequence_param(side_sign * axis_unit_data(axis_theme$gap),
                                       seqs, "axis.gap", 0.04)
  axisMaj    <- process_sequence_param(axis_params$axis_tick_major_number %||% 5,
                                       seqs, "axis_tick_major_number", 5)
  axisMajLen <- process_sequence_param(axis_unit_data(axis_theme$ticks.length),
                                       seqs, "axis.ticks.length", 0.02)
  axisMin    <- process_sequence_param(axis_params$axis_tick_minor_number %||% 4,
                                       seqs, "axis_tick_minor_number", 4)
  axisMinLen <- process_sequence_param(
    axis_unit_data(axis_theme$minor.ticks.length),
    seqs, "axis.minor.ticks.length", 0.01
  )
  axis_theme_size <- ggchord_theme_text_size(axis_plot, "ggchord.axis.text", 3)
  labelSize  <- process_sequence_param(
    axis_theme_size,
    seqs, "axis_label_size", axis_theme_size
  )
  labelOffset <- process_sequence_param(axis_unit_data(axis_theme$text.offset),
                                        seqs, "axis.text.offset", 0.02)
  axisLabelHide <- isTRUE(axis_theme$text.check.overlap)
  axisLabelOri <- process_axis_orientation(
    axis_theme$text.orientation, seqs
  )
  seq_style <- seq_params$seq_style %||% "auto"
  if (identical(seq_style, "auto")) {
    seq_style <- if (isTRUE(plot$coordinates$ggchord_circular)) "double" else "single"
  }
  seqBackboneOuter <- switch(
    seq_style,
    double = (seq_params$seq_backbone_gap %||% .025) / 2,
    band = (seq_params$seq_backbone_width %||% .035) / 2,
    0
  )
  if (!is.logical(show_axis) || length(show_axis) != 1 || is.na(show_axis)) {
    ggchord_stop("show_axis must be TRUE or FALSE")
  }
  axis_numeric <- list(
    axis_gap = axisGap,
    axis_tick_major_length = axisMajLen,
    axis_tick_minor_length = axisMinLen,
    axis_label_size = labelSize,
    axis_text_offset = labelOffset
  )
  for (nm in names(axis_numeric)) {
    value <- axis_numeric[[nm]]
    if (!is.numeric(value) || any(!is.finite(value))) {
      ggchord_stop(nm, " must contain finite numbers")
    }
  }
  if (!is.numeric(axisMaj) || any(!is.finite(axisMaj)) ||
      any(axisMaj < 1 | axisMaj != as.integer(axisMaj))) {
    ggchord_stop("axis_tick_major_number must contain positive integers")
  }
  if (!is.numeric(axisMin) || any(!is.finite(axisMin)) ||
      any(axisMin < 0 | axisMin != as.integer(axisMin))) {
    ggchord_stop("axis_tick_minor_number must contain non-negative integers")
  }
  axis_breaks <- axis_minor_breaks <- axis_labels <- NULL
  if (!is.null(shared_axis)) {
    if (any(vapply(position_scale$ggchord_axis_spec, function(x)
      is.list(x) && !is_waiver(x), logical(1L))))
      ggchord_stop("guide_seq_axis(): use one set of breaks and labels for a shared axis")
    axis_origins <- setNames(numeric(length(seqs)), seqs)
    axis_selection <- seqs[which.max(lens[seqs])]
  }
  if (!is.null(position_scale)) {
    axis_breaks <- axis_minor_breaks <- axis_labels <- setNames(
      vector("list", length(seqs)), seqs
    )
    for (id in seqs) {
      sc <- position_scale$clone()
      instances <- chord$display_instances
      provenance <- ggchord_focus_source(seq_data)
      at <- match(id, seq_data$seq_id)
      instance <- if (is.null(instances)) NA_integer_ else match(id, instances$key)
      source_axis <- identical(position_scale$ggchord_position_coordinates, "source")
      is_pt_id <- ggchord_cell_width(id, seq_data) == 0
      default_origin <- if (is_pt_id) 0 else 1
      origin <- if (source_axis) provenance$origin[at] else
        if (!is.na(instance) && !is.null(instances$window_start)) instances$window_start[instance] else default_origin
      if (!is.null(shared_axis)) {
        axis_origins[id] <- origin
        if (id != axis_selection) next
      }
      source_id <- if (!is.na(instance)) instances$seq_id[instance] else id
      for (field in names(position_scale$ggchord_axis_spec)) {
        values <- position_scale$ggchord_axis_spec[[field]]
        if (is.list(values) && !is_waiver(values)) {
          if (is.null(names(values)) || anyDuplicated(names(values)))
            ggchord_stop("Axis ", field, " must use distinct source or instance keys")
          if (all(names(values) %in% c("source", "instance"))) {
            if (anyDuplicated(names(values$source)) || anyDuplicated(names(values$instance)) ||
                any(!names(values$source) %in% chord$complete_reference_ids) ||
                any(!names(values$instance) %in% (chord$complete_display_instances$instance_id %||% chord$complete_reference_ids)))
              ggchord_stop("Unknown or repeated axis ", field, " key")
            values <- values$instance[[id]] %||% values$source[[source_id]] %||% waiver()
          } else {
            if (any(!names(values) %in% chord$complete_reference_ids))
              ggchord_stop("Unknown source key in axis ", field)
            values <- values[[source_id]] %||% waiver()
          }
        }
        sc[[field]] <- values
      }
      domain <- if (is_pt_id) c(origin, origin + lens[[id]]) else c(origin, origin + lens[[id]] - 1)
      domain <- suppressWarnings(sc$transform(domain))
      sc$train(domain[is.finite(domain)])
      get_labels <- function(breaks) {
        labels <- sc$labels
        if (!(is.expression(labels) || is.function(labels))) return(sc$get_labels(breaks))
        if (is.function(labels)) labels <- labels(sc$get_transformation()$inverse(breaks))
        if (!is.null(labels) && length(labels) != length(breaks))
          ggchord_stop("scale_seq_continuous(): labels must match the number of breaks")
        labels
      }
      origin_shift <- if (is_pt_id) 0 else 1
      br <- sc$get_breaks()
      raw_br <- sc$get_transformation()$inverse(br) %||% numeric()
      raw_br <- raw_br - origin + origin_shift
      automatic_breaks <- inherits(sc$breaks, "waiver")
      if (automatic_breaks) {
        domain_limits <- range(sc$get_transformation()$inverse(sc$get_limits()))
        endpoints <- c(origin_shift, lens[[id]])
        source_endpoints <- endpoints + origin - origin_shift
        endpoints <- endpoints[source_endpoints>=domain_limits[1] & source_endpoints<=domain_limits[2]]
        raw_br <- sort(unique(c(raw_br[is.finite(raw_br) & raw_br>=origin_shift & raw_br<=lens[[id]]],endpoints)))
        source_breaks <- raw_br + origin - origin_shift
        br <- sc$transform(source_breaks)
      }
      break_labels <- get_labels(br) %||% rep(NA_character_, length(raw_br))
      keep <- is.finite(raw_br) & raw_br >= 0 & raw_br <= lens[[id]]
      br <- br[keep]
      values <- raw_br[keep]
      attr(values,"ggchord_automatic_breaks") <- automatic_breaks
      axis_breaks[id] <- list(values)
      minor <- sc$get_breaks_minor()
      minor <- sc$get_transformation()$inverse(minor) %||% numeric()
      minor <- minor - origin + origin_shift
      axis_minor_breaks[id] <- list(minor[
        is.finite(minor) & minor >= 0 & minor <= lens[[id]]
      ])
      axis_labels[id] <- list(break_labels[keep])
    }
  }

  # --- Process sequence labels ---
  seq_label_text <- NULL
  seq_label_radius <- NULL
  seq_label_rotation <- NULL
  seq_label_size <- NULL
  seq_label_orientation <- "arc"
  seq_label_hjust <- NULL
  seq_label_vjust <- NULL
  if (length(seq_label_params) > 0) {
    seq_label_text <- if (is.null(seq_label_params$seq_labels)) {
      seq_labels
    } else {
      # Process through the standard parameter helper so that unnamed vectors
      # are matched positionally to the sequences (named by seq_id).
      process_sequence_param(seq_label_params$seq_labels, seqs, "seq_labels",
                             default_value = seqs)
    }
    seq_label_radius <- process_sequence_param(
      seq_label_params$seq_label_radius, seqs, "seq_label_radius", 1)
    seq_label_rotation <- process_sequence_param(
      seq_label_params$seq_label_rotation, seqs, "seq_label_rotation", 0)
    seq_label_size <- process_sequence_param(
      seq_label_params$seq_label_size, seqs, "seq_label_size", 3.5
    )
    seq_label_orientation <- seq_label_params$seq_label_orientation %||% "arc"
    seq_label_hjust <- if (is.null(seq_label_params$seq_label_hjust)) {
      if (collinear) {
        process_sequence_param(1, seqs, "seq_label_hjust", 1)
      } else if (identical(seq_label_orientation, "arc")) {
        process_sequence_param(-0.2, seqs, "seq_label_hjust", -0.2)
      } else {
        NULL
      }
    } else {
      process_sequence_param(seq_label_params$seq_label_hjust, seqs,
                             "seq_label_hjust", 0.5)
    }
    seq_label_vjust <- if (is.null(seq_label_params$seq_label_vjust)) {
      NULL
    } else {
      process_sequence_param(seq_label_params$seq_label_vjust, seqs,
                             "seq_label_vjust", 0.5)
    }
    seq_label_numeric <- list(
      seq_label_radius = seq_label_radius,
      seq_label_rotation = seq_label_rotation,
      seq_label_size = seq_label_size,
      seq_label_hjust = seq_label_hjust,
      seq_label_vjust = seq_label_vjust
    )
    for (nm in names(seq_label_numeric)) {
      value <- seq_label_numeric[[nm]]
      if (!is.null(value) && (!is.numeric(value) || any(!is.finite(value)))) {
        ggchord_stop(nm, " must contain finite numbers")
      }
    }
    if (any(seq_label_size <= 0)) {
      ggchord_stop("seq_label_size must contain positive numbers")
    }
  }

  # --- Process sequence-region highlight data ---
  region_data <- region_data_override %||% seq_region_params$regions
  region_fill   <- seq_region_params$region_fill %||% "#F59E0B"
  region_color  <- seq_region_params$region_color %||% "#B45309"
  region_alpha  <- seq_region_params$region_alpha %||% 0.25
  region_width  <- seq_region_params$region_width %||% 0.08
  region_offset <- seq_region_params$region_offset %||% 0
  region_side   <- seq_region_params$region_side %||% "inside"
  if (!is.null(region_data) && !is.data.frame(region_data)) {
    ggchord_stop("geom_seq_region(): regions must be a data.frame")
  }

  # ====================================================================
  # Step 2: compute the layout
  # ====================================================================
  coord_rotation <- if (isTRUE(plot$coordinates$ggchord_coord)) {
    plot$coordinates$rotation
  } else {
    global$rotation
  }

  layout_strategy <- if (collinear) {
    function(...) compute_collinear_layout(..., gene_label_text = lbl$label_text,
      seq_label_hjust_explicit = !is.null(seq_label_params$seq_label_hjust),
      seq_label_vjust_explicit = !is.null(seq_label_params$seq_label_vjust),
      collinear_transform = collinear_transform,
      piecewise_map = piecewise_map,
      collinear_crossrow_styles = ggchord_collinear_row_styles(plot$coordinates),
      feature_normal_axis = metric_axis,
      collinear_radial = isTRUE(plot$coordinates$ggchord_radial),
      defer_connection_bend = isTRUE(plot$coordinates$ggchord_radial) ||
        isTRUE(plot$coordinates$ggchord_sankey),
      collinear_right_normal = identical(plot$coordinates$collinear_seq_axis, "vertical"),
      collinear_vertical = isTRUE(plot$coordinates$ggchord_sankey) ||
        identical(plot$coordinates$collinear_seq_axis, "vertical"))
  } else function(...) compute_chord_layout(..., ring = seq_ring, ring_settings = arrangement$ring_settings)
  layout <- layout_strategy(
    seqs = seqs, lens = lens, seq_labels = seq_labels,
    length_mode = arrangement$length_mode %||% "proportional",
    seq_colors = seq_colors, seqRadius = seqRadius,
    seq_curvature = seq_curvature, orientation = orientation,
    seq_gap = seq_gap, clockwise = clockwise,
    ribbon_data = ribbon_data, ribbonGap = ribbonGap,
    ribbon_offset = ribbon_offset,
    ribbon_clearance = ribbon_clearance,
    ribbon_gap_mm = ribbon_gap_mm,
    ribbon_avoid_strength = ribbon_params$avoid_strength %||% .5,
    ribbon_normal_mm = ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates)),
    ribbon_gap_auto = ribbon_gap_auto,
    link_avoid = ribbon_params$link_avoid %||% "none",
    ribbon_obstacles = ribbon_obstacles,
    ribbon_color_scheme = ribbon_color_scheme,
    ribbon_colors = ribbon_colors, ribbon_alpha = ribbon_alpha,
    ribbon_color_by = ribbon_color_by,
    ribbon_color_limits = ribbon_color_limits,
    ribbon_color_breaks = ribbon_color_breaks,
    ribbon_color_name = ribbon_color_name,
    ribbon_alpha_by = ribbon_alpha_by,
    ribbon_alpha_range = ribbon_alpha_range,
    ribbon_outline_by = ribbon_outline_by,
    ribbon_outline_colors = ribbon_outline_colors,
    ribbon_linetype_by = ribbon_linetype_by,
    ribbon_linetypes = ribbon_linetypes,
    ribbon_direction = ribbon_direction,
    ribbon_direction_colors = ribbon_direction_colors,
    ribbon_direction_linetypes = ribbon_direction_linetypes,
    ribbon_direction_alpha = ribbon_direction_alpha,
    ribbon_ctrl_point = ribbon_ctrl_pt,
    region_data = region_data,
    region_fill = region_fill,
    region_color = region_color,
    region_alpha = region_alpha,
    region_width = region_width,
    region_offset = region_offset,
    region_side = region_side,
    gene_data = gene_data_layout,
    draw_gene_geometry = gene_geometry_layer_requested,
    geneWidth = geneWidth,
    arrow_head_length = 2 * ggchord_units_per_mm(if (!is.null(metric_axis))
      if (metric_axis == "x") "y" else "x"),
    circular = isTRUE(plot$coordinates$ggchord_circular),
    geneLabelRadialOffset = geneLabelRadialOffset,
    geneLabelCircumOffset = geneLabelCircumOffset,
    geneLabelCircumLimit = geneLabelCircumLimit,
    geneLabelRotation = geneLabelRotation,
    gene_label_show = gene_ls, gene_label_size = gene_lsz,
    gene_label_family = gene_lfamily,
    gene_label_fontface = gene_lfontface,
    gene_label_lineheight = gene_llineheight,
    gene_label_wrap = gene_lwrap,
    gene_label_fit = gene_lrepel_fit,
    gene_label_min_size = gene_label_min_size,
    gene_label_max_lines = gene_lrepel_lines,
    gene_label_orientation = gene_lorientation,
    gene_label_overlap = gene_loverlap,
    gene_label_repel_layer = gene_lrepel_layer,
    gene_label_repel_max_overlaps = gene_lrepel_maxov,
    gene_label_layout = gene_lrepel_layout,
    feature_label_external = feature_label_external,
    gene_label_side = gene_lrepel_side,
    gene_label_segment_overlap = gene_lrepel_segment_overlap,
    gene_label_segment_overlap_alpha = gene_lrepel_segment_overlap_alpha,
    gene_label_segment_linetype = gene_lrepel_ltype,
    gene_color_scheme = gene_cs, gene_colors = gene_cols,
    gene_order = gene_ord,
    feature_shape_pal = feature_shape_pal,
    feature_shape_order = feature_shape_order,
    seq_label_text = seq_label_text,
    seq_label_radius = seq_label_radius,
    seq_label_rotation = seq_label_rotation,
    seq_label_size = seq_label_size,
    seq_label_orientation = seq_label_orientation,
    seq_label_hjust = seq_label_hjust,
    seq_label_vjust = seq_label_vjust,
    axisGap = axisGap, axisMaj = axisMaj, axisMajLen = axisMajLen,
    axisMin = axisMin, axisMinLen = axisMinLen,
    labelSize = labelSize, labelOffset = labelOffset,
    axis_text_style = {
      style <- ggchord_theme_element(axis_plot, "ggchord.axis.text")
      text_style <- if(inherits(style,"element_text")) list(family=style$family,
        fontface=style$face,lineheight=style$lineheight) else list()
      c(text_style, list(offset_explicit = isTRUE(axis_theme$text.offset.explicit),
        backbone = backbone, inward = inward_axis, tick_direction = -side_sign,
        allow_clearance = axisLabelHide))
    },
    axisLabelOrientation = axisLabelOri,
    seqBackboneOuter = seqBackboneOuter,
    axis_breaks = axis_breaks,
    axis_minor_breaks = axis_minor_breaks,
    axis_labels = axis_labels,
    axis_label_hide_overlaps = axisLabelHide,
    show_axis = show_axis,
    rotation = coord_rotation, debug = global$debug,
    geometry_cache = geometry_cache, domain_type = domain_types,
    seq_groups = seq_groups
  )

  layout$seq_ring <- seq_ring
  layout$length_mode <- eff_length_mode
  layout$seq_ring_radius <- if (is.null(seq_ring)) NULL else seqRadius
  layout$ribbon_stat_data <- ribbon_stat_data
  layout$ribbon_stat_report <- ribbon_stat_report
  layout$ribbon_selection <- ribbon_selection$report
  if (collinear) {
    source_rows <- match(seqs, as.character(seq_data$seq_id))
    default_orig <- ggchord_domain_origin(seqs, domain_types)
    layout$sequence_layout$source_origin <- if (".source_origin" %in% names(seq_data)) {
      seq_data$.source_origin[source_rows]
    } else if (".focus_start" %in% names(seq_data)) seq_data$.focus_start[source_rows] else default_orig
    layout$sequence_layout$source_seq_id <- if (".source_seq_id" %in% names(seq_data)) {
      seq_data$.source_seq_id[source_rows]
    } else seqs
    layout$sequence_layout$source_end <- layout$sequence_layout$source_origin + unname(lens[seqs]) - default_orig
    layout$sequence_layout$source_length <- if (".source_length" %in% names(seq_data))
      seq_data$.source_length[source_rows] else unname(lens[seqs])
    for (side in c("left", "right")) {
      field <- paste0(".truncated_", side)
      layout$sequence_layout[[paste0("truncated_", side)]] <- if (field %in% names(seq_data)) {
        seq_data[[field]][source_rows]
      } else FALSE
    }
  }
  layout$backbone_bounds <- if (circular) backbone else if (collinear) data.frame(
    seq_id = seqs, center = unname(layout$sequence_reference$y[seqs]),
    lower = unname(layout$sequence_reference$y[seqs]) - seqBackboneOuter,
    upper = unname(layout$sequence_reference$y[seqs]) + seqBackboneOuter,
    stringsAsFactors = FALSE
  ) else data.frame(
    seq_id = names(seqRadius), center = as.numeric(seqRadius),
    inner = as.numeric(seqRadius) - seqBackboneOuter,
    outer = as.numeric(seqRadius) + seqBackboneOuter,
    stringsAsFactors = FALSE
  )
  if (!is.null(seq_ring) && length(layout$seq_arcs)) {
    layout$seq_arcs <- lapply(names(layout$seq_arcs), function(id) {
      arc <- layout$seq_arcs[[id]]
      arc$seq_ring <- unname(seq_ring[[id]])
      arc
    }) |>
      setNames(names(layout$seq_arcs))
  }

  layout$domain_type <- domain_types
  layout$sequence_reference$domain_type <- domain_types
  layout$sequence_reference$cell_width <- cell_widths
  layout$ribbon_clearance <- ribbon_clearance
  if (is.data.frame(layout$sequence_layout)) {
    layout$sequence_layout$domain_type <- unname(domain_types[as.character(layout$sequence_layout$seq_id)])
  }
  if (!is.null(axis_selection))
    layout <- ggchord_filter_sequence_axes(layout, intersect(axis_selection, seqs))
  if (!is.null(shared_axis) && length(seqs)) {
    ref <- layout$sequence_reference
    same_origins <- length(seqs) <= 1L || all(abs(axis_origins - axis_origins[1L]) <= 1e-10)
    compatible <- if (same_origins) {
      all(vapply(seqs, function(id) {
        ggchord_collinear_mappings_equivalent(
          id, axis_selection, ref,
          origin_a = axis_origins[[id]],
          origin_b = axis_origins[[axis_selection]]
        )
      }, logical(1L)))
    } else {
      # Non-nested origins require all-pairs consistency to guarantee transitivity
      # across overlapping and disjoint source domains.
      ok_all <- TRUE
      for (i in seq_len(length(seqs) - 1L)) {
        for (j in seq.int(i + 1L, length(seqs))) {
          if (!ggchord_collinear_mappings_equivalent(
            seqs[i], seqs[j], ref,
            origin_a = axis_origins[[seqs[i]]],
            origin_b = axis_origins[[seqs[j]]]
          )) {
            ok_all <- FALSE
            break
          }
        }
        if (!ok_all) break
      }
      ok_all
    }
    if (!same_origins && compatible) {
      # Reject disconnected non-uniform unions where an uncovered interior gap
      # leaves the piecewise coordinate mapping mathematically undefined.
      w_vec <- ggchord_cell_width(seqs, ref)
      lo_vec <- unname(axis_origins[seqs]) - w_vec
      hi_vec <- unname(axis_origins[seqs]) + unname(lens[seqs]) - w_vec
      ord_cov <- order(lo_vec)
      lo_s <- lo_vec[ord_cov]; hi_s <- hi_vec[ord_cov]
      union_span <- max(hi_s) - min(lo_s)
      tol_cov <- 1e-8 * max(1, union_span)
      cur_hi <- hi_s[1L]
      is_connected <- TRUE
      if (length(lo_s) > 1L) {
        for (k in 2:length(lo_s)) {
          if (lo_s[k] > cur_hi + tol_cov) {
            is_connected <- FALSE
            break
          }
          cur_hi <- max(cur_hi, hi_s[k])
        }
      }
      has_pw <- !is.null(ref$piecewise) && any(vapply(seqs, function(id) !is.null(ref$piecewise[[id]]), logical(1L)))
      if (!is_connected && has_pw) compatible <- FALSE
    }
    if (isTRUE(layout$curved_backbone) ||
        anyDuplicated(collinear_transform$table$row_index) || !compatible)
      ggchord_stop("guide_seq_axis(): a shared axis requires aligned straight references with the same coordinate origin, direction and scale")
    if (!same_origins && !is.null(position_scale)) {
      # Rebuild shared ruler line & ticks over the full union source domain [A, B]
      # by splicing the verified piecewise mappings of covering references.
      w_vec <- setNames(ggchord_cell_width(seqs, ref), seqs)
      w_ref <- w_vec[[axis_selection]]
      union_lo <- min(axis_origins)
      union_hi <- max(axis_origins + lens[seqs] - w_vec)
      sel_lo <- axis_origins[[axis_selection]]
      sel_hi <- sel_lo + lens[[axis_selection]] - w_ref
      if (union_lo < sel_lo - 1e-10 || union_hi > sel_hi + 1e-10) {
        sc_u <- position_scale$clone()
        dom_u <- suppressWarnings(sc_u$transform(c(union_lo, union_hi)))
        sc_u$train(dom_u[is.finite(dom_u)])
        br_u <- sc_u$get_breaks()
        src_u <- sc_u$get_transformation()$inverse(br_u) %||% numeric()
        if (inherits(sc_u$breaks, "waiver")) {
          src_u <- sort(unique(c(src_u[is.finite(src_u) & src_u >= union_lo & src_u <= union_hi], union_lo, union_hi)))
          br_u <- sc_u$transform(src_u)
        }
        lbl_u <- if (is.function(sc_u$labels)) sc_u$labels(src_u) else sc_u$get_labels(br_u)
        lbl_u <- ggchord_axis_label_text(lbl_u %||% as.character(src_u))
        ea <- ggchord_collinear_x(c(0, lens[[axis_selection]]), axis_selection, ref)
        slope_x <- (ea[2L] - ea[1L]) / lens[[axis_selection]]
        lo_cov <- setNames(unname(axis_origins[seqs]) - unname(w_vec[seqs]), seqs)
        hi_cov <- setNames(unname(axis_origins[seqs]) + unname(lens[seqs]) - unname(w_vec[seqs]), seqs)
        tol_m <- 1e-8 * max(1, union_hi - union_lo)
        map_u <- function(p_vec, use_center = FALSE) {
          vapply(p_vec, function(p) {
            p_adj <- p - if (use_center) w_ref * 0.5 else 0
            hit <- which(p_adj >= lo_cov - tol_m & p_adj <= hi_cov + tol_m)
            if (length(hit)) {
              sid <- seqs[hit[1L]]
              u_loc <- max(0, min(lens[[sid]], (p - if (use_center) w_vec[[sid]] * 0.5 else 0) - lo_cov[[sid]]))
              ggchord_collinear_x(u_loc, sid, ref)
            } else {
              ea[1L] + slope_x * (p_adj - lo_cov[[axis_selection]])
            }
          }, numeric(1L))
        }
        if (is.data.frame(layout$axis_lines) && nrow(layout$axis_lines)) {
          layout$axis_lines$x <- map_u(c(union_lo - w_ref, union_hi), use_center = FALSE)
        }
        if (is.data.frame(layout$axis_ticks) && nrow(layout$axis_ticks)) {
          tpl <- layout$axis_ticks[1L, , drop = FALSE]
          maj_x <- map_u(src_u, use_center = TRUE)
          nt <- length(src_u)
          ticks_u <- tpl[rep.int(1L, nt), , drop = FALSE]
          ticks_u$x0 <- maj_x; ticks_u$x1 <- maj_x; ticks_u$label_x <- maj_x
          ticks_u$label <- lbl_u; ticks_u$is_major <- TRUE
          ticks_u$is_origin <- abs(src_u - union_lo) <= 1e-10
          ticks_u$is_endpoint <- abs(src_u - union_lo) <= 1e-10 | abs(src_u - union_hi) <= 1e-10
          rownames(ticks_u) <- NULL
          layout$axis_ticks <- ticks_u
        }
      }
    }
    layout$shared_axis <- c(shared_axis, list(reference = axis_selection))
  }
  layout
}
