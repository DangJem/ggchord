# Derived or projected tables replace the render's source snapshot. Do not
# call the original layer_data() again or discard the new display coordinates.
ggchord_grid_materialized_layer <- function(layer, data, mapping = layer$mapping) {
  ggproto(NULL, layer, data = data, mapping = mapping,
    layer_data = function(self, plot_data) self$data)
}

# Native residue layers still evaluate visual aesthetics against their source
# mask. Keep the row order through the subsequent display projection.
ggchord_grid_visual_input <- function(layer, source) {
  visual <- new.env(parent = emptyenv())
  visual$data <- source
  visual$values <- new.env(parent = emptyenv())
  visual$rows <- seq_len(nrow(source))
  copy <- ggproto(NULL, layer)
  copy$ggchord_grid_visual_source <- visual
  copy
}

ggchord_grid_capture_stages <- function(layer, source, mapped, statistic = mapped) {
  capture <- layer$ggchord_params$stage_capture
  if (is.null(capture)) return(invisible(NULL))
  capture$source <- source
  if ("mapped" %in% capture$requested) capture$mapped <- mapped
  if ("statistic" %in% capture$requested) capture$statistic <- statistic
  invisible(NULL)
}

ggchord_grid_reference_claim <- function(layer, cells) {
  ggchord_reference_claim(ggchord_layer_input_data(layer, cells), layer$ggchord_input_mapping,
    "geom_seq()", topology = layer$ggchord_params$seq_topology, domain_type = layer$ggchord_params$seq_domain_type)
}

ggchord_grid_bind_annotations <- function(plot) {
  plot$layers <- lapply(plot$layers, function(layer) {
    if (identical(layer$ggchord_type, "annotation")) layer <- ggchord_materialize_annotation(layer, plot)
    layer
  })
  plot <- ggchord_materialize_labels(plot)
  plot <- ggchord_resolve_auto_layers(plot)
  ggchord_bind_domain_labels(plot)
}

ggchord_grid_inputs <- function(plot) {
  if (isTRUE(plot$ggchord$grid_inputs_prepared)) return(plot)
  raw_plot_data <- if (!is.null(plot$data) && !is_waiver(plot$data) && nrow(plot$data)) plot$data else NULL
  # Evaluate any callback-supplied grid character layer once and reuse it for
  # both domain registration and layer rendering.
  plot$layers <- lapply(plot$layers, function(layer) {
    if (ggchord_is_grid_char_layer(layer) && is.function(layer$data)) {
      evaluated <- layer$data(raw_plot_data %||% data.frame())
      layer <- ggchord_grid_materialized_layer(layer, evaluated)
      layer$ggchord_grid_evaluated <- TRUE
    }
    layer
  })
  domain_claim <- ggchord_character_data(plot, details = TRUE)
  cells <- domain_claim$cells
  plot$data <- cells
  plot <- ggchord_cache_render_inputs(plot)
  plot$ggchord_alignment <- cells
  reference <- NULL
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "seq")) next
    if (!layer$ggchord_params$seq_style %in% c("none", "auto"))
      ggchord_stop("geom_seq(): coord_grid() accepts only shape = 'auto' or 'none'")
    if (!is.null(layer$ggchord_input_data)) {
      claim <- ggchord_grid_reference_claim(layer, cells)
      if (!is.null(reference)) ggchord_check_reference_claim(reference, claim, character(), TRUE, "geom_seq()")
      else reference <- claim
    } else if (!is.null(layer$ggchord_params$seq_topology) || !is.null(layer$ggchord_params$seq_domain_type)) {
      # Handled after default reference derivation below.
    }
  }
  if (!is.null(reference)) ggchord_grid_check_reference(cells, reference)
  if (is.null(reference)) {
    ids <- unique(as.character(cells$seq_id))
    by_source <- split(seq_len(nrow(cells)), factor(cells$seq_id, levels = ids))
    lens <- vapply(by_source, function(rows) {
      sl <- cells$source_length[rows]
      sl <- sl[!is.na(sl)]
      pos <- cells$pos[rows]
      if (length(sl)) max(sl) else max(c(1, pos[!is.na(pos)]))
    }, numeric(1))
    circ <- vapply(by_source, function(rows) {
      vals <- cells$source_circular[rows]
      if (is.null(vals) || all(is.na(vals))) NA_character_
      else if (any(!is.na(vals) & vals)) "circular" else "linear"
    }, character(1))
    reference <- data.frame(seq_id = ids, length = lens, domain_type = rep("cell", length(ids)),
      topology = circ, stringsAsFactors = FALSE)
    for (layer in plot$layers) {
      if (!identical(layer$ggchord_type, "seq") || !is.null(layer$ggchord_input_data)) next
      reference <- ggchord_apply_seq_metadata(reference, layer$ggchord_params$seq_topology, "topology", "geom_seq()")
      reference <- ggchord_apply_seq_metadata(reference, layer$ggchord_params$seq_domain_type, "domain_type", "geom_seq()")
    }
    reference$topology[is.na(reference$topology)] <- "linear"
  }
  plot$ggchord$data$seq_data <- reference
  plot <- ggchord_grid_bind_annotations(plot)
  # Freeze character callbacks once per build and validate even when no
  # connections are drawn. Selection may remove cells, never redefine them.
  plot_gaps <- attr(cells, "ggchord_gap_chars", exact = TRUE) %||% c("-", ".")
  plot_alpha <- unique(as.character(cells$alphabet))
  plot_alpha <- plot_alpha[!is.na(plot_alpha) & nzchar(plot_alpha)]
  plot_alpha <- if (length(plot_alpha) == 1L) plot_alpha else NULL
  keys <- ggchord_grid_cell_key(cells)
  check_cells <- function(data, caller, gap_chars = plot_gaps) {
    data <- ggchord_alignment_cells(data, caller, gap_chars = gap_chars)
    at <- match(ggchord_grid_cell_key(data), keys)
    fields <- c("seq_id", "pos", "letter", "strand", "domain_type",
      "source_scope", "source_length", "source_circular")
    matches <- function(field) isTRUE(all.equal(data[[field]], cells[[field]][at],
      tolerance = 0, check.attributes = FALSE))
    alpha_ok <- all(is.na(data$alphabet) | is.na(cells$alphabet[at]) |
      as.character(data$alphabet) == as.character(cells$alphabet[at]))
    if (anyNA(at) || !alpha_ok || !all(vapply(fields, matches, logical(1))))
      ggchord_stop(caller, ": cells conflict with the declared grid domain")
    data
  }
  plot$layers <- lapply(plot$layers, function(layer) {
    if (!ggchord_is_grid_char_layer(layer))
      return(layer)
    lmap <- ggchord_character_mapping(layer, plot)
    has_local_address <- length(layer$ggchord_address) > 0L
    if (is_waiver(layer$data) && !has_local_address) {
      ggchord_grid_capture_stages(layer, domain_claim$source, cells)
      return(ggchord_grid_visual_input(layer, domain_claim$source))
    }
    lgaps <- layer$ggchord_gap_chars %||% plot_gaps
    lalpha <- layer$ggchord_alphabet %||% plot_alpha
    raw_layer_data <- if (is_waiver(layer$data)) {
      domain_claim$source
    } else if (isTRUE(layer$ggchord_grid_evaluated)) {
      layer$data
    } else {
      layer$layer_data(cells)
    }
    roles <- c("seq_id", "pos", "letter", "instance_id", "source_pos", "strand")
    # The layer that registered the domain has already evaluated these
    # expressions. Reuse that claim when this layer supplies the same input
    # and role/character contract (including gap and alphabet semantics).
    same_claim <- !is.null(domain_claim$layer_id) &&
      identical(layer$ggchord_layer_id, domain_claim$layer_id) &&
      identical(lgaps, domain_claim$gap_chars) &&
      identical(isTRUE(layer$ggchord_aligned), isTRUE(domain_claim$aligned)) &&
      (is.null(lalpha) || all(!is.na(cells$alphabet) & cells$alphabet == lalpha)) &&
      identical(raw_layer_data, domain_claim$source) &&
      identical(as.list(lmap)[intersect(roles, names(lmap))],
        as.list(domain_claim$mapping)[intersect(roles, names(domain_claim$mapping))])
    mapped <- if (same_claim) cells else ggchord_character_table(raw_layer_data,
      lmap, "geom_grid()", alphabet = lalpha, gap_chars = lgaps, aligned = layer$ggchord_aligned)
    # An ordinary (non-prepared) subset or waiver table without explicit
    # source_pos inherits registered fragment positions rather than renumbering
    # from the subset alone, while still rejecting any conflicting fields.
    if (!inherits(raw_layer_data, "ggchord_grid_df") &&
        !"source_pos" %in% names(lmap)) {
      at_sub <- match(ggchord_grid_cell_key(mapped), keys)
      if (!anyNA(at_sub) && all(cells$source_scope[at_sub] == "fragment")) {
        mapped$pos <- cells$pos[at_sub]
      }
    }
    d <- check_cells(mapped, "geom_grid()", gap_chars = lgaps)
    ggchord_grid_capture_stages(layer, raw_layer_data, d)
    layer <- ggchord_grid_materialized_layer(layer, d)
    ggchord_grid_visual_input(layer, raw_layer_data)
  })
  plot <- ggchord_register_layers(plot)
  plot$scales <- plot$scales$clone()
  if (is.null(plot$scales$get_scales("seq_position"))) plot$scales$add(scale_seq_discrete())
  scale <- plot$scales$get_scales("seq_position")
  layout <- plot$ggchord$grid_layout %||% layout_grid()
  domain <- ggchord_grid_domain(cells, layout, scale)
  plot$ggchord$grid_domain <- domain
  plot$layers <- lapply(plot$layers, function(layer) {
    consensus <- isTRUE(layer$grid_consensus)
    if (!consensus && is.null(layer$grid_logo)) return(layer)
    lgaps <- if (consensus) layer$ggchord_gap_chars %||% plot_gaps else
      layer$grid_logo$gap_chars %||% plot_gaps
    lalpha <- if (consensus) plot_alpha else layer$grid_logo$alphabet %||% plot_alpha
    data <- if (inherits(layer$data, "ggchord_alignment")) alignment_cells(layer$data) else layer$layer_data(cells)
    if (!is.data.frame(data)) ggchord_stop("Grid summaries require a prepared table")
    mapping <- ggchord_character_mapping(layer, plot)
    weighted <- !consensus && identical(layer$grid_logo$method, "weight")
    frequency <- !consensus && !weighted && ("frequency" %in% names(mapping) ||
      (is_waiver(layer$data) == FALSE && "frequency" %in% names(data) &&
        !all(c("seq_id", "row_id", "column") %in% names(data))))
    raw_source <- if (is_waiver(layer$data)) cells else data
    source <- if (is_waiver(layer$data)) domain_claim$source else data
    raw_unaligned <- !frequency && !weighted &&
      identical(attr(raw_source, "ggchord_conversion", exact = TRUE)$format, "unaligned characters") &&
      !"alignment_id" %in% names(raw_source)
    if (raw_unaligned && (!consensus || !isFALSE(layer$ggchord_aligned))) {
      if (consensus) {
        ggchord_stop("geom_consensus(): input is explicitly unaligned (as_ggchord_grid()); use as_ggchord_alignment() or pass aligned = FALSE for exploratory column summaries")
      } else {
        ggchord_stop("geom_logo(): input is explicitly unaligned (as_ggchord_grid()); use as_ggchord_alignment() or supply a precomputed frequency or weight table")
      }
    }
    if (!frequency && !weighted && is_waiver(layer$data) && !length(layer$ggchord_address)) {
      data <- cells
    } else if (weighted) {
      if (inherits(data, "ggchord_table")) {
        if (!"pos" %in% names(mapping) && "column" %in% names(data))
          mapping$pos <- rlang::new_quosure(rlang::sym("column"), emptyenv())
        if (!"letter" %in% names(mapping) && "letter" %in% names(data))
          mapping$letter <- rlang::new_quosure(rlang::sym("letter"), emptyenv())
        if (!"weight" %in% names(mapping) && "weight" %in% names(data))
          mapping$weight <- rlang::new_quosure(rlang::sym("weight"), emptyenv())
      }
      ggchord_required_mapping(mapping, c("pos", "letter", "weight"), "geom_logo()")
      data <- ggchord_map_roles(data, mapping, c("pos", "letter", "weight"), "geom_logo()")
      data$column <- data$pos
      if (!is.null(lalpha) && !"alphabet" %in% names(data)) data$alphabet <- rep(lalpha, nrow(data))
      if (any(!data$column %in% cells$column))
        ggchord_stop("geom_logo(): weight table conflicts with the declared grid domain")
    } else if (frequency) {
      if (!"pos" %in% names(mapping) && "column" %in% names(data))
        mapping$pos <- rlang::new_quosure(rlang::sym("column"), emptyenv())
      if (!"letter" %in% names(mapping) && "letter" %in% names(data))
        mapping$letter <- rlang::new_quosure(rlang::sym("letter"), emptyenv())
      if (!"frequency" %in% names(mapping) && "frequency" %in% names(data))
        mapping$frequency <- rlang::new_quosure(rlang::sym("frequency"), emptyenv())
      if (!"count" %in% names(mapping) && "count" %in% names(data))
        mapping$count <- rlang::new_quosure(rlang::sym("count"), emptyenv())
      if (!"n_canonical" %in% names(mapping) && "n_canonical" %in% names(data))
        mapping$n_canonical <- rlang::new_quosure(rlang::sym("n_canonical"), emptyenv())
      ggchord_required_mapping(mapping, c("pos", "letter", "frequency"), "geom_logo()")
      data <- ggchord_map_roles(data, mapping, c("pos", "letter", "frequency", "count", "n_canonical"),
        "geom_logo()")
      data$column <- data$pos
      if (!is.null(lalpha) && !"alphabet" %in% names(data)) data$alphabet <- rep(lalpha, nrow(data))
      if (any(!data$column %in% cells$column))
        ggchord_stop("geom_logo(): frequency table conflicts with the declared grid domain")
    } else if (is_waiver(layer$data) && length(layer$ggchord_address)) {
      raw_waiver <- domain_claim$source
      data <- ggchord_character_table(raw_waiver, mapping,
        if (consensus) "geom_consensus()" else "geom_logo()",
        alphabet = lalpha, gap_chars = lgaps,
        aligned = if (consensus) layer$ggchord_aligned else TRUE)
      if (!inherits(raw_waiver, "ggchord_grid_df") && !"source_pos" %in% names(mapping)) {
        at_sub <- match(ggchord_grid_cell_key(data), keys)
        if (!anyNA(at_sub) && all(cells$source_scope[at_sub] == "fragment"))
          data$pos <- cells$pos[at_sub]
      }
      data <- check_cells(data, if (consensus) "geom_consensus()" else "geom_logo()", gap_chars = lgaps)
    } else if (!is_waiver(layer$data)) {
      data <- ggchord_character_table(data, mapping,
        if (consensus) "geom_consensus()" else "geom_logo()",
        alphabet = lalpha, gap_chars = lgaps,
        aligned = if (consensus) layer$ggchord_aligned else TRUE)
      data <- check_cells(data, if (consensus) "geom_consensus()" else "geom_logo()", gap_chars = lgaps)
    }
    mapped <- data
    data <- if (consensus) ggchord_grid_consensus_data(data, gap_chars = lgaps,
      aligned = isTRUE(layer$ggchord_aligned)) else
      ggchord_grid_logo_data(data, layer$grid_logo$method, layer$grid_logo$correction,
        alphabet = lalpha, gap_chars = lgaps)
    ggchord_grid_capture_stages(layer, source, mapped, data)
    out <- ggchord_grid_materialized_layer(layer, data)
    out$inherit.aes <- FALSE
    out
  })
  # A native row scale may supply labels. The layout alone sets their order.
  for (spec in plot$ggchord$position_scales) if (is.null(spec$track)) {
    if ("x" %in% spec$scale$aesthetics || !spec$scale$is_discrete())
      ggchord_stop("Use scale_seq_discrete() for grid columns and layout_grid() for row order")
    plot$ggchord$grid_row_labels <- spec$scale$labels
  }
  plot$ggchord$position_scales <- Filter(function(x) !is.null(x$track), plot$ggchord$position_scales)
  if (length(plot$ggchord$track_entries))
    plot <- ggchord_prepare_grid_tracks(plot, domain$columns, domain$rows)
  plot <- ggchord_prepare_grid_connections(plot, domain)
  plot$ggchord$grid_inputs_prepared <- TRUE
  plot
}

# Resolve label observations and source-dependent styles once for a Grid build.
# Physical refinement changes the frame, not these inputs.
ggchord_grid_label_inputs <- function(layer, plot) {
  params <- layer$ggchord_params
  cells <- plot$ggchord_alignment
  kind <- params$label_kind %||% "feature"
  if (kind == "sequence" && is.null(layer$ggchord_input_data) && is.null(params$reference)) {
    refs <- unique(cells[c("seq_id", "row_id")])
    input <- ggchord_resolve_layer_input(layer, data = refs)
  } else {
    input <- ggchord_resolve_layer_input(layer, cells)
  }
  if (!NROW(input)) return(NULL)
  kind <- ggchord_label_kind(params, input)
  source <- input
  owner_params <- params
  matched <- seq_len(nrow(input))
  if (!is.null(params$anchor_data)) {
    matched <- ggchord_label_match(input, params$anchor_data, kind,
      isTRUE(params$anchor_same_source), params$anchor_location)
    source <- params$anchor_data[matched, , drop = FALSE]
    owner <- match(params$anchor_layer, vapply(plot$layers, function(x) x$ggchord_layer_id %||% "", ""))
    owner_params <- plot$layers[[owner]]$ggchord_params
  }
  labels <- as.character(input$label %||% source$label %||% source$seq_id)
  list(input = input, source = source, kind = kind, matched = matched,
    owner_params = owner_params, labels = labels)
}

ggchord_grid_label_measure <- function(label, size, family, face, lineheight) {
  inches <- if (dev.cur() > 1L) tryCatch(
    ggchord_text_inches(label, size, family, face, lineheight, "text"),
    error = function(e) NULL) else NULL
  measured <- !is.null(inches) && all(is.finite(inches))
  mm <- if (measured) drop(inches) * 25.4 else {
    lines <- strsplit(label, "\n", fixed = TRUE)[[1L]]
    c(max(.5, max(nchar(lines, type = "width")) * .55 * size),
      max(.5, length(lines) * 1.2 * size))
  }
  list(mm = mm, measured = measured)
}

ggchord_grid_spacing <- function(plot) {
  domain <- plot$ggchord$grid_domain
  space <- if (length(plot$ggchord$track_entries)) ggchord_grid_track_space(plot) else
    list(top = 0, bottom = 0, left = 0, right = 0)
  heights <- function(x) {
    out <- setNames(numeric(length(domain$rows)), domain$rows)
    out[names(x)] <- x
    out
  }
  space$row_top <- heights(space$row_top)
  space$row_bottom <- heights(space$row_bottom)
  space$row_gap <- ggchord_group_boundary_gap(rep(domain$layout$row_gap, length(domain$rows)),
    domain$groups$seq_group_id, domain$layout$group_gap)
  for (layer in plot$layers) {
    link <- layer$ggchord_params$grid_ribbon %||% layer$ggchord_params$grid_link
    if (is.null(link)) next
    adjacent <- abs(link$q$row - link$s$row) == 1L
    for (i in which(adjacent)) {
      row <- min(link$q$row[i], link$s$row[i])
      clearance <- (link$q$gap[i] %||% 0) + (link$s$gap[i] %||% 0) + 3
      space$row_gap[row] <- max(space$row_gap[row], clearance)
    }
  }
  space$pair <- if (any(vapply(plot$layers, function(l)
    !is.null(l$ggchord_params$grid_arc_space), logical(1)))) 6 else 0
  for (layer in plot$layers) {
    params <- layer$ggchord_params
    if (!identical(params$type, "domain_label")) next
    policy <- params$label_layout
    sides <- unlist(policy$side %||% "positive")
    offset <- max(abs(unlist(policy$offset %||% 3)))
    margin <- offset + max(params$label_size)
    if (any(sides != "negative")) space$row_top <- pmax(space$row_top, margin)
    if ("negative" %in% sides) space$row_bottom <- pmax(space$row_bottom, margin)
    prepared <- plot$ggchord$grid_label_inputs[[layer$ggchord_layer_id]]
    if (!is.null(prepared)) {
      styles <- prepared$styles
      angle <- styles$angle
      angle[is.na(angle)] <- if (identical(policy$orientation, "vertical")) 90 else 0
      family <- styles$family; family[is.na(family)] <- ""
      face <- styles$fontface; face[is.na(face)] <- 1L
      lineheight <- styles$lineheight; lineheight[is.na(lineheight)] <- 1.2
      active <- which(!is.na(prepared$labels) & nzchar(prepared$labels))
      if (length(active)) {
        height <- vapply(active, function(i) {
          mm <- ggchord_grid_label_measure(prepared$labels[i], styles$size[i],
            family[i], face[i], lineheight[i])$mm
          rad <- angle[i] * pi / 180
          abs(mm[1L] * sin(rad)) + abs(mm[2L] * cos(rad))
        }, numeric(1))
        # Reserve additional physical height only on rows receiving these
        # labels. "both" searches the positive side first; reserving the
        # complete footprint on every row and on both sides can consume the
        # entire canvas for ordinary vertical text.
        adjacent <- inherits(policy, "waiver") || inherits(policy, "LabelLayoutFixed") ||
          "adjacent" %in% c(policy$region, policy$fallback)
        if (adjacent) {
          source <- prepared$source
          targets <- ggchord_grid_target_rows(plot$ggchord_alignment,
            source$seq_id, source[["row_id"]] %||% source[["instance_id"]], "Grid label")
          resolved <- ggchord_label_row_settings(
            if (inherits(policy, "waiver")) label_layout_fixed(offset = 3) else policy,
            prepared$kind, source, plot, list(seqs = unique(as.character(plot$ggchord_alignment$seq_id))))
          actual_side <- rep_len(resolved$side %||% policy$side %||% "positive", nrow(source))
          actual_offset <- abs(rep_len(resolved$offset %||% policy$offset %||% 3, nrow(source)))
          for (j in seq_along(active)) {
            i <- active[j]
            target <- targets[i]
            field <- if (actual_side[i] == "negative") "row_bottom" else "row_top"
            space[[field]][target] <- max(space[[field]][target], actual_offset[i] + height[j])
          }
        }
      }
    }
  }
  space$logo <- sum(vapply(plot$layers, function(l) !is.null(l$grid_logo), logical(1))) * 12
  guide <- domain$scale$ggchord_axis_guide
  space$axis <- plot$ggchord$grid_axis$extent %||% 0
  space$axis_top <- guide$side == "negative"
  space$consensus <- sum(vapply(plot$layers, function(l) isTRUE(l$grid_consensus), logical(1)))
  space
}

ggchord_grid_frame <- function(domain, space, metric) {
  layout <- domain$layout
  rows <- domain$rows
  top <- space$row_top + space$pair
  bottom <- space$row_bottom
  n <- length(rows)
  # Heights are in unit cells. Only the reserved margins are physical.
  before <- c(0, head(cumsum(top + bottom + space$row_gap), -1L))
  top_axis <- if (space$axis_top) space$axis else 0
  bottom_axis <- if (space$axis_top) 0 else space$axis
  y <- -(seq_len(n) - .5 + (top_axis + space$top + space$logo + top + before) * metric[2L])
  content <- -y[n] + .5 + bottom[n] * metric[2L]
  if (space$consensus) {
    key <- tail(make.unique(c(domain$registered_rows, rep("Consensus", space$consensus))), space$consensus)
    rows <- c(rows, key)
    y <- c(y, -content - seq_along(key) + .5)
    content <- content + length(key)
  }
  extent <- content + (space$bottom + bottom_axis) * metric[2L]
  stride <- extent + layout$block_gap * metric[2L]
  block <- rep(seq_len(domain$count), each = length(rows))
  labels <- data.frame(row_id = rep(rows, domain$count), block = block,
    y = rep(unname(y), domain$count) - (block - 1L) * stride)
  slots <- expand.grid(column = domain$columns, row_id = rows, stringsAsFactors = FALSE)
  addr <- ggchord_grid_addresses(domain, slots$row_id, slots$column)
  slots$block <- addr$block
  slots$instance <- addr$instance
  slots$x <- addr$x
  slots$y <- labels$y[match(slots$row_id, rows) + (slots$block - 1L) * length(rows)]
  list(blocks = slots, labels = labels,
    content_top = -(seq_len(domain$count) - 1L) * stride - top_axis * metric[2L],
    content_bottom = -(seq_len(domain$count) - 1L) * stride - content,
    consensus = if (space$consensus) key, x = c(.5 - space$left * metric[1L],
      domain$width + .5 + space$right * metric[1L]),
    y = c(-(domain$count - 1L) * stride - extent, 0),
    axis_edge = -(seq_len(domain$count) - 1L) * stride -
      (if (space$axis_top) top_axis * metric[2L] else content + space$bottom * metric[2L]))
}

ggchord_grid_cell_key <- function(d) {
  if (!nrow(d)) return(character())
  paste(nchar(d$row_id, type = "bytes"), d$row_id, sprintf("%.0f", d$column), sep = ":")
}

# An identity expression can return a registered source coordinate instead
# of its projected slot. Reproject it once without reevaluating the mapping.
# A permutation of identical letters is not evidence of source identity.
ggchord_grid_observation_aes <- function(value, data, caller) {
  same <- function(a, b) {
    if (length(a) != length(b) || anyNA(a) || !is.null(dim(a))) return(FALSE)
    if (is.numeric(b)) return(is.numeric(a) && all(a == b))
    identical(as.character(a), as.character(b))
  }
  if (same(value$x, data$column)) value$x <- data$display_col
  if (same(value$y, data$row_id)) value$y <- data$display_row
  if (!same(value$x, data$display_col) || !same(value$y, data$display_row) ||
      !same(value$label, data$letter))
    ggchord_stop(caller, ": mapped coordinates and labels must identify their registered cells")
  value
}

ggchord_grid_cells <- function(data, frame, summary = NULL) {
  if (!is.null(summary)) data$row_id <- rep(summary, nrow(data))
  slots <- frame$blocks
  key <- function(d) paste(d$row_id, d$column, sep = "\r")
  i <- match(key(data), key(slots))
  data$display_col <- slots$x[i]
  data$display_row <- slots$y[i]
  data[!is.na(i), , drop = FALSE]
}

ggchord_grid_cut_edges <- function(boundary, part, observed, available, field) {
  # The two cells flanking a boundary can fall in different wrapped blocks.
  # Prefer the preceding cell when both occur in this block, even across gaps.
  # Also handle half-integer cell-center addresses (k - 0.5 -> cell k center).
  positions <- if (field == "column") part$column else
    observed$pos[match(part$column, observed$column)]
  if (!is.finite(boundary)) return(numeric())
  if (boundary != trunc(boundary)) {
    cell <- round(boundary + 0.5)
    index <- match(cell, positions)
    if (is.na(index)) return(numeric())
    return(part$x[index])
  }
  index <- match(boundary, positions)
  before <- is.na(index)
  if (before) index <- match(boundary + 1, positions)
  if (is.na(index)) return(numeric())
  direction <- if (nrow(available) > 1L && available$column[1L] > available$column[2L]) -1 else 1
  if (field == "source" && observed$strand[1L] == "-") direction <- -direction
  part$x[index] + direction * (if (before) -.5 else .5)
}

ggchord_grid_annotation_space <- function(params, input) {
  field <- params$space %||% "auto"
  if (field != "auto" || !nrow(input) || !"space" %in% names(input))
    return(if (field == "auto") "source" else field)
  field <- unique(as.character(input$space))
  if (length(field) != 1L || !field %in% c("source", "column"))
    ggchord_stop("Grid annotations require a single space: 'source' or 'column'")
  field
}

# Prepare row membership once per Grid projection. Source order and display
# slot order are distinct, so range queries return original row indices.
ggchord_grid_annotation_rows <- function(cells, slots) {
  list(cells = cells, slots = slots,
    observed = split(seq_len(nrow(cells)), cells$row_id),
    available = split(seq_len(nrow(slots)), slots$row_id),
    cache = new.env(parent = emptyenv()))
}

ggchord_grid_range_index <- function(values) {
  rows <- order(values, na.last = NA)
  list(values = values[rows], rows = rows)
}

ggchord_grid_range_rows <- function(index, lower, upper) {
  if (is.na(lower) || is.na(upper) || lower > upper) return(integer())
  first <- findInterval(lower, index$values, left.open = TRUE) + 1L
  last <- findInterval(upper, index$values)
  if (first > last) return(integer())
  sort(index$rows[seq.int(first, last)])
}

ggchord_grid_annotation_row <- function(index, id) {
  result <- index$cache[[id]]
  if (is.null(result)) {
    observed <- index$cells[index$observed[[id]], , drop = FALSE]
    available <- index$slots[index$available[[id]], , drop = FALSE]
    blocks <- split(available, factor(available$block, levels = unique(available$block)))
    result <- list(observed = observed, available = available, blocks = blocks,
      source = ggchord_grid_range_index(observed$pos),
      column = ggchord_grid_range_index(available$column))
    index$cache[[id]] <- result
  }
  result
}

ggchord_grid_feature <- function(layer, plot, frame, metric,
    row_index = ggchord_grid_annotation_rows(plot$ggchord_alignment, frame$blocks)) {
  params <- layer$ggchord_params
  site <- layer$ggchord_type == "restriction_site"
  cells <- plot$ggchord_alignment
  if (identical(params$space, "column") && !is.null(layer$ggchord_params$reference)) {
    col_ref <- layer$ggchord_params$reference
    col_ref$length <- rep(max(cells$column), nrow(col_ref))
    layer$ggchord_params$reference <- col_ref
  }
  input <- ggchord_resolve_layer_input(layer, cells)
  caller <- "geom_feature() in coord_grid()"
  field <- ggchord_grid_annotation_space(params, input)
  if (!identical(params$feature_position$strategy %||% "identity", "identity") ||
      !is.null(params$source_stat))
    ggchord_stop(caller, ": use identity Stat and Position")
  at_cut <- site && identical(params$annotation_location, "cut")
  targets <- ggchord_grid_target_rows(cells, input$seq_id, input[["row_id"]], caller)
  widths <- process_sequence_param(params$feature_mm %||% params$site_size,
    unique(cells$seq_id), "thickness", 1)
  shape <- input$.feature_shape_raw %||% rep(params$site_shape, NROW(input))
  shape_mapping <- if (site) layer$ggchord_input_mapping$shape else layer$ggchord_input_mapping$feature_shape
  shape_scale <- plot$scales$get_scales("shape")
  if (!is.null(shape_mapping) && !is.null(shape_scale)) {
    shape <- ggchord_eval_input_mapping("shape", shape_mapping, input, caller)
    shape_scale <- shape_scale$clone()
    shape_scale$train(shape)
    shape <- shape_scale$map(shape)
  }
  shape <- rep_len(shape, NROW(input))
  geometry <- list()
  for (index in seq_len(NROW(input))) {
    row <- input[index, , drop = FALSE]
    address <- ggchord_grid_annotation_row(row_index, targets[index])
    available <- address$available
    observed <- address$observed
    if (!nrow(available)) next
    shape_spec <- shape[index]
    profile <- ggchord_parse_feature_shape(shape_spec)
    if (site && at_cut) {
      if (any(ggchord_is_point_domain(observed$domain_type)))
        ggchord_stop(caller, ": interbase cleavage boundaries require domain_type = 'cell'")
      if (!is.null(params$pair_member) && params$pair_member %in% c("first", "second") &&
          identical(params$side, if (params$pair_member == "first") "negative" else "positive"))
        ggchord_stop("pair_member conflicts with the selected side")
      if (isTRUE(params$event)) {
        edge_pair <- c(first = row$.member_first %||% NA_real_, second = row$.member_second %||% NA_real_)
        known <- names(edge_pair)[!is.na(edge_pair)]
        if (length(params$pair_member) && params$pair_member %in% c("first", "second"))
          known <- intersect(known, params$pair_member)
        marks <- if (length(known)) {
          unlist(lapply(known, function(member) {
            contact <- edge_pair[[member]]
            pair_vec <- rep(NA_real_, 2L)
            pair_vec[match(member, c("first", "second"))] <- contact
            direction <- switch(params$side %||% "auto", positive = 1, negative = -1,
              if (member == "first") 1 else -1)
            glyph <- ggchord_anchor_mark(profile, "cut", contact, pair_vec,
              widths[[as.character(row$seq_id)]])
            ggchord_place_mark(glyph, direction, (params$gap %||% 0) + 0.5 / metric[2L])
          }), recursive = FALSE)
        } else {
          fb <- row$.cut_fallback_pos %||% NA_real_
          if (!is.na(fb) && identical(profile$name, "tick"))
            ggchord_anchor_mark(profile, "site", fb, c(NA_real_, NA_real_),
              widths[[as.character(row$seq_id)]]) else list()
        }
      } else {
        boundaries <- c(row[["cut_top"]] %||% NA_real_, row[["cut_bottom"]] %||% NA_real_)
        if (all(is.na(boundaries)) && identical(params$unknown_cut, "error"))
          ggchord_stop(caller, ": no documented cut for source row ", index)
        marks <- ggchord_anchor_mark(profile, "cut", row$pos, boundaries,
          widths[[as.character(row$seq_id)]])
      }
      for (part in address$blocks) {
        for (mark in marks) {
          edges <- ggchord_grid_cut_edges(mark$pos, part, observed, available, field)
          along_dx <- (mark$along %||% numeric(length(mark$normal))) * metric[1L]
          for (edge in edges) {
            geometry[[length(geometry) + 1L]] <- data.frame(x = edge + along_dx,
              y = part$y[1L] + mark$normal * metric[2L], group = length(geometry) + 1L,
              seq_id = row$seq_id, row_id = targets[index], source_row = index,
              feature_shape = profile$name, .shape_spec = shape_spec, .shape_part = mark$part,
              .shape_paint = NA_character_, .block_size = mark$width, .component = mark$component)
          }
        }
      }
      next
    }
    if (site && "boundary" %in% names(layer$ggchord_input_mapping)) {
      boundary_val <- row$.site_edge %||% row$boundary
      glyph <- ggchord_anchor_mark(profile, "site", boundary_val, c(NA_real_, NA_real_),
        widths[[as.character(row$seq_id)]])
      marks <- if (!identical(params$side %||% "auto", "auto") || isTRUE((params$gap %||% 0) > 0)) {
        directions <- switch(params$side %||% "auto", both = c(1, -1), negative = -1, 1)
        unlist(lapply(directions, function(s) ggchord_place_mark(glyph, s, params$gap %||% 0)),
          recursive = FALSE)
      } else glyph
      for (part in address$blocks) {
        for (mark in marks) {
          edges <- ggchord_grid_cut_edges(mark$pos, part, observed, available, field)
          along_dx <- (mark$along %||% numeric(length(mark$normal))) * metric[1L]
          for (edge in edges) {
            geometry[[length(geometry) + 1L]] <- data.frame(x = edge + along_dx,
              y = part$y[1L] + mark$normal * metric[2L], group = length(geometry) + 1L,
              seq_id = row$seq_id, row_id = targets[index], source_row = index,
              feature_shape = profile$name, .shape_spec = shape_spec, .shape_part = mark$part,
              .shape_paint = NA_character_, .block_size = mark$width, .component = mark$component)
          }
        }
      }
      next
    }
    ends <- if (site) rep(row$pos, 2L) else c(row$start, row$end)
    ggchord_project_integer(ends, "positions", caller)
    source_direction <- 1
    if (field == "source") {
      interval <- ggchord_grid_range_rows(address$source, ends[1L], ends[2L])
      if (!length(interval)) next
      ends <- range(observed$column[interval])
      source_direction <- if (observed$strand[1L] == "-") -1 else 1
    }
    visible <- available[ggchord_grid_range_rows(address$column, ends[1L], ends[2L]), , drop = FALSE]
    if (!nrow(visible)) next
    width <- widths[[as.character(row$seq_id)]] * metric[2L]
    for (block in unique(visible$block)) {
      part <- visible[visible$block == block, , drop = FALSE]
      center <- part$y[1L]
      add <- function(x, y, component, role, paint = NA_character_, size = NA_real_) {
        geometry[[length(geometry) + 1L]] <<- data.frame(x = x, y = y,
          group = length(geometry) + 1L, seq_id = row$seq_id, row_id = targets[index], source_row = index,
          feature_shape = profile$name, .shape_spec = shape_spec, .shape_part = role,
          .shape_paint = paint, .block_size = size, .component = component)
      }
      if (site) {
        marks <- ggchord_anchor_mark(profile, "site", part$x[1L], c(NA_real_, NA_real_),
          widths[[as.character(row$seq_id)]])
        if (!identical(params$side %||% "auto", "auto") || isTRUE((params$gap %||% 0) > 0)) {
          directions <- switch(params$side %||% "auto", both = c(1, -1), negative = -1, 1)
          marks <- unlist(lapply(directions, function(s)
            ggchord_place_mark(marks, s, params$gap %||% 0)), recursive = FALSE)
        }
        for (mark in marks) {
          along_dx <- (mark$along %||% numeric(length(mark$normal))) * metric[1L]
          add(mark$pos + along_dx, center + mark$normal * metric[2L], mark$component, mark$part,
            size = mark$width)
        }
      } else {
        runs <- split(seq_len(nrow(part)), cumsum(c(TRUE, diff(part$x) != 1)))
        for (run in runs) {
          piece <- part[run, , drop = FALSE]
          orientation <- sign(tail(piece$column, 1L) - piece$column[1L])
          if (orientation == 0 && nrow(available) > 1L)
            orientation <- sign(tail(available$column, 1L) - available$column[1L])
          if (orientation == 0) orientation <- 1
          reverse <- (if (row$strand == "-") -1 else 1) * orientation * source_direction < 0
          limits <- range(piece$x) + c(-.5, .5)
          if (reverse) limits <- rev(limits)
          directed <- row$.feature_biological_strand != "."
          both <- row$.feature_biological_strand == "+/-"
          direction <- (if (row$strand == "-") -1 else 1) * source_direction
          tip <- ends[if (direction > 0) 2L else 1L]
          tail_col <- ends[if (direction > 0) 1L else 2L]
          parts <- ggchord_feature_geometry(profile$name, limits[1L], limits[2L], 1,
            width, 1, NULL, draw_head = directed && tip %in% piece$column,
            draw_start_head = both && tail_col %in% piece$column, bidirectional = both,
            profile = profile, along_metric = metric[1L], normal_metric = metric[2L])
          for (shape_part in parts)
            add(shape_part$angle, center + shape_part$radius - 1, "polygon",
              shape_part$part %||% NA_character_, shape_part$paint %||% NA_character_)
        }
      }
    }
  }
  out <- ggchord_rbind_fill(geometry)
  if (!NROW(out)) return(reconstruct_layer(layer, layer$data[FALSE, , drop = FALSE], aes()))
  ggchord_draw_layer(layer, ggchord_attach_input_columns(out, input), input)
}

ggchord_grid_ticks <- function(domain) {
  spec <- domain$scale$ggchord_axis_spec
  guide <- domain$scale$ggchord_axis_guide
  ids <- domain$columns
  if (identical(guide$sequences, character()) || is.null(spec$breaks))
    return(data.frame(x = numeric(), block = integer(), label = character()))
  groups <- split(ids, (seq_along(ids) - 1L) %/% domain$width)
  breaks <- spec$breaks
  if (is_waiver(breaks))
    breaks <- unlist(lapply(groups, ggchord_alignment_breaks), use.names = FALSE)
  if (is.function(breaks)) breaks <- breaks(ids)
  ggchord_project_integer(breaks, "breaks", "scale_seq_discrete()")
  labels <- spec$labels
  if (is_waiver(labels)) labels <- as.character(breaks)
  if (is.function(labels)) labels <- labels(breaks)
  if (is.null(labels)) labels <- rep("", length(breaks))
  if (length(labels) != length(breaks) || anyDuplicated(breaks))
    ggchord_stop("scale_seq_discrete(): supply one label per distinct break")
  addr <- ggchord_grid_addresses(domain, rep("", length(breaks)), breaks)
  addr$label <- labels
  addr[!is.na(addr$x), , drop = FALSE]
}

ggchord_grid_wrapped_axis <- function(plot) {
  domain <- plot$ggchord$grid_domain
  guide <- domain$scale$ggchord_axis_guide
  if (domain$count < 2L || identical(guide$sequences, character()) ||
      is.null(domain$scale$ggchord_axis_spec$breaks)) return(NULL)
  themed <- ggchord_seq_axis_plot(plot, guide)
  settings <- ggchord_seq_axis_settings(themed, guide)
  mm <- function(x) ggchord_unit_inches(x) * 25.4
  line <- ggchord_theme_element(themed, "ggchord.axis.line")
  mark <- ggchord_theme_element(themed, "ggchord.axis.ticks")
  label <- ggchord_theme_element(themed, "ggchord.axis.text")
  tick <- if (inherits(mark, "element_line")) mm(settings$ticks.length) else 0
  text <- NULL
  height <- pad <- 0
  ticks <- ggchord_grid_ticks(domain)
  if (inherits(label, "element_text") && nrow(ticks) && any(nzchar(as.character(ticks$label)))) {
    text <- list(size = label$size / ggplot2::.pt, family = label$family,
      fontface = label$face, lineheight = label$lineheight, hjust = .5, vjust = .5,
      colour = label$colour, angle = if (is.numeric(guide$angle)) guide$angle else
        if (guide$orientation == "perpendicular") 90 else 0)
    height <- ggchord_track_axis_extent(ticks$label, text, c(0, 1))
    pad <- mm(settings$text.offset)
  }
  gap <- mm(settings$gap)
  list(ticks = ticks, line = line, mark = mark, text = text, length_mm = tick,
    gap = gap, label_distance = max(tick, 0) + pad + height,
    extent = gap + max(tick, 0) + pad + 2 * height,
    sign = if (guide$side == "negative") 1 else -1)
}

ggchord_grid_axes <- function(plot, frame, metric) {
  domain <- plot$ggchord$grid_domain
  wrapped <- plot$ggchord$grid_axis
  ticks <- wrapped$ticks %||% ggchord_grid_ticks(domain)
  guide <- domain$scale$ggchord_axis_guide
  angle <- if (is.numeric(guide$angle)) guide$angle else if (guide$orientation == "perpendicular") 90 else 0
  axis <- ggplot2::guide_axis(angle = angle, check.overlap = guide$check.overlap, theme = guide$theme)
  names <- frame$labels$row_id
  format <- plot$ggchord$grid_row_labels
  if (is.function(format)) names <- format(names) else if (!is.null(format) && !is_waiver(format)) {
    if (!is.null(names(format))) {
      at <- match(names, names(format))
      names[!is.na(at)] <- format[at[!is.na(at)]]
    } else if (length(format) == length(domain$rows)) {
      at <- match(names, domain$rows)
      names[!is.na(at)] <- format[at[!is.na(at)]]
    }
    else ggchord_stop("Supply one row label per sequence")
  }
  if (!domain$layout$repeat_labels) names[frame$labels$block > 1L] <- ""
  title <- domain$scale$name
  if (is_waiver(title)) title <- plot$labels$x %||% "Column"
  if (!is.null(wrapped)) {
    normal <- wrapped$sign * metric[2L]
    edge <- frame$axis_edge + normal * wrapped$gap
    segment <- function(data, element) ggplot2::geom_segment(
      aes(x = x, y = y, xend = xend, yend = yend), data = data, inherit.aes = FALSE,
      colour = element$colour, linewidth = element$linewidth, linetype = element$linetype,
      lineend = element$lineend %||% "butt")
    if (inherits(wrapped$line, "element_line")) {
      widths <- pmin(domain$width, length(domain$columns) - (seq_len(domain$count) - 1L) * domain$width)
      ruler <- data.frame(x = .5, xend = widths + .5, y = edge, yend = edge)
      plot$layers <- c(plot$layers, list(segment(ruler, wrapped$line)))
    }
    ticks$y <- edge[ticks$block]
    if (nrow(ticks) && wrapped$length_mm != 0) {
      ticks$xend <- ticks$x
      ticks$yend <- ticks$y + normal * wrapped$length_mm
      plot$layers <- c(plot$layers, list(segment(ticks, wrapped$mark)))
    }
    if (nrow(ticks) && !is.null(wrapped$text)) {
      ticks$y <- ticks$y + normal * wrapped$label_distance
      labels <- do.call(ggplot2::geom_text, c(list(mapping = aes(x = x, y = y, label = label),
        data = ticks, inherit.aes = FALSE, check_overlap = guide$check.overlap), wrapped$text))
      plot$layers <- c(plot$layers, list(labels))
    }
  } else if (nrow(ticks) && !is.null(guide$gap)) {
    side <- if (guide$side == "negative") "top" else "bottom"
    element <- ggplot2::calc_element(paste0("axis.text.x.", side),
      ggplot2::theme_get() + plot$theme + (guide$theme %||% theme()))
    if (!inherits(element, "element_blank")) {
      distance <- ggchord_unit_inches(guide$gap) * 72.27
      element$margin <- if (side == "top") margin(b = distance) else margin(t = distance)
      axis$params$theme <- (guide$theme %||% theme()) +
        do.call(theme, setNames(list(element), paste0("axis.text.x.", side)))
    }
  }
  plot$scales$add(scale_x_continuous(name = title,
    breaks = if (domain$count == 1L) ticks$x else NULL,
    labels = if (domain$count == 1L) ticks$label else NULL,
    position = if (guide$side == "negative") "top" else "bottom",
    guide = if (!nrow(ticks)) "none" else axis, expand = expansion(add = .15)))
  plot$scales$add(scale_y_continuous(name = NULL, breaks = frame$labels$y, labels = names,
    expand = expansion(add = .1)))
  plot
}

# The label anchor is independent of the text location. Only an observed
# cell (or its unambiguous interbase edge) can establish a source position.
ggchord_grid_label_source_anchor <- function(part, observed, x, anchor, kind) {
  cell <- observed[match(part$column, observed$column), , drop = FALSE]
  at <- which(abs(part$x - x) <= .5 + 1e-9 & !is.na(cell$pos))
  scope <- unique(observed$source_scope)
  value <- NA_real_
  coordinate_type <- NA_character_
  if (identical(scope, "source") && length(at)) {
    middle <- at[abs(part$x[at] - x) < 1e-9]
    if (length(middle) == 1L) {
      value <- cell$pos[middle]
      coordinate_type <- "residue"
    } else {
      direction <- if (nrow(part) > 1L && part$column[1L] > tail(part$column, 1L)) -1 else 1
      if (identical(as.character(observed$strand[1L]), "-")) direction <- -direction
      edge <- cell$pos[at] - .5 + direction * (x - part$x[at])
      if (length(unique(edge)) == 1L && abs(edge[1L] - round(edge[1L])) < 1e-9) {
        value <- round(edge[1L])
        coordinate_type <- "interbase"
      }
    }
  }
  list(seq_id = as.character(observed$seq_id[1L]), pos = value,
    anchor = anchor, kind = kind, coordinate_type = coordinate_type,
    source_scope = scope, column = part$column[at])
}

# Search the feasible rectangle in centre coordinates. Include each
# occupied-box edge as a candidate so a moved label is checked again
# against all existing labels and the final region.
ggchord_grid_label_candidate <- function(preferred, limits, width, height, occupied,
    metric, padding, repel, allow_overlap, contains = NULL) {
  half <- c(width, height) / 2
  lo <- limits[c(1L, 3L)] + half
  hi <- limits[c(2L, 4L)] - half
  if (any(!is.finite(c(preferred, lo, hi))) || any(lo > hi + 1e-9)) return(NULL)
  centre <- pmin(hi, pmax(lo, preferred))
  if (!repel && any(abs(centre - preferred) > 1e-9)) return(NULL)
  gap <- if (repel) padding * metric else c(0, 0)
  # Only boxes that can collide with a centre inside this region participate.
  hx <- (occupied$width + width) / 2 + gap[1L]
  hy <- (occupied$height + height) / 2 + gap[2L]
  relevant <- occupied$x + hx > lo[1L] & occupied$x - hx < hi[1L] &
    occupied$y + hy > lo[2L] & occupied$y - hy < hi[2L]
  occupied <- lapply(occupied, `[`, relevant)
  hx <- hx[relevant]; hy <- hy[relevant]
  hit_at <- function(point) abs(occupied$x - point[1L]) < hx - 1e-9 &
    abs(occupied$y - point[2L]) < hy - 1e-9
  valid <- function(point) is.null(contains) || contains(point)
  permitted <- NULL
  if (valid(centre)) {
    hit <- hit_at(centre)
    if (!any(hit)) return(list(centre = centre, overlap = FALSE))
    if (allow_overlap && all(occupied$allow[hit]))
      permitted <- list(centre = centre, overlap = TRUE)
  }
  if (!repel) return(permitted)

  x <- unique(c(centre[1L], lo[1L], hi[1L], mean(c(lo[1L], hi[1L])),
    occupied$x - hx, occupied$x + hx))
  x <- x[x >= lo[1L] - 1e-9 & x <= hi[1L] + 1e-9]
  x_cost <- ((x - preferred[1L]) / metric[1L])^2
  best <- Inf
  winner <- NULL
  for (i in order(x_cost)) {
    if (x_cost[i] > best) break
    active <- abs(occupied$x - x[i]) < hx - 1e-9
    # Derive candidate y values only from obstacles intersecting this x.
    # This avoids materializing an x-by-y candidate matrix.
    y <- unique(c(centre[2L], lo[2L], hi[2L], mean(c(lo[2L], hi[2L])),
      occupied$y[active] - hy[active], occupied$y[active] + hy[active]))
    y <- y[y >= lo[2L] - 1e-9 & y <= hi[2L] + 1e-9]
    cost <- x_cost[i] + ((y - preferred[2L]) / metric[2L])^2
    for (j in order(cost)) {
      if (cost[j] >= best) break
      if (any(abs(occupied$y[active] - y[j]) < hy[active] - 1e-9)) next
      point <- c(x[i], y[j])
      if (!valid(point)) next
      winner <- list(centre = point, overlap = FALSE)
      best <- cost[j]
      break
    }
  }
  winner %||% permitted
}

ggchord_grid_label <- function(layer, plot, frame, metric, label_state = NULL) {
  params <- layer$ggchord_params
  cells <- plot$ggchord_alignment
  row_index <- label_state$row_index %||% ggchord_grid_annotation_rows(cells, frame$blocks)
  caller <- "geom_feature_label() in coord_grid()"
  kind <- params$label_kind %||% "feature"
  layout <- params$label_layout
  automatic <- is_waiver(layout)
  if (automatic) layout <- label_layout_fixed(orientation = "horizontal", offset = 3)
  repel <- inherits(layout, "LabelLayoutRepel")
  regions <- if (repel) c(layout$region, layout$fallback) else "fixed"
  if (any(!regions %in% c("on_feature", "adjacent", "fixed")))
    ggchord_stop(caller, ": inside/outside regions require a circular reference; use on_feature or adjacent in Grid")
  if (!is.null(params$source_stat)) ggchord_stop(caller, ": Grid labels require identity Stat")
  if (ggchord_local_position(params$feature_position) &&
      !identical(params$feature_position$strategy, "identity"))
    ggchord_stop(caller, ": Grid labels use label_layout() offsets; independent Position is unsupported")
  if (identical(params$anchor, "center")) ggchord_stop("A centre label requires coord_circular()")
  prepared <- plot$ggchord$grid_label_inputs[[layer$ggchord_layer_id]]
  if (is.null(prepared)) return(list())
  input <- prepared$input
  kind <- prepared$kind
  source <- prepared$source
  matched <- prepared$matched
  owner_params <- prepared$owner_params
  field <- ggchord_grid_annotation_space(owner_params, source)
  targets <- ggchord_grid_target_rows(cells, source$seq_id, source[["row_id"]] %||% source[["instance_id"]], caller)
  labels <- prepared$labels
  styles <- prepared$styles
  settings <- ggchord_label_row_settings(layout, kind, source, plot,
    list(seqs = unique(as.character(cells$seq_id))))
  side <- rep_len(settings$side %||% layout$side, nrow(source))
  offset <- rep_len(settings$offset %||% layout$offset, nrow(source)) * ifelse(side == "negative", -1, 1)
  along <- rep_len(settings$along %||% layout$along %||% 0, nrow(source))
  anchor <- params$anchor
  if (anchor == "auto") anchor <- if (identical(params$anchor_role, "primer")) "head" else "middle"
  cut <- kind == "site" && identical(params$anchor_location %||%
    ggchord_annotation_location(source, caller = caller), "cut")
  if (cut) boundary <- ggchord_site_label_boundary(source)
  rows <- list()
  anchors <- list()
  footprints <- list()
  owner_geometry <- if (!is.null(params$anchor_layer) && !is.null(label_state))
    label_state$features[[params$anchor_layer]]$data else NULL
  priority <- input$position_priority %||% rep(0, nrow(input))
  if (anyNA(priority) || any(!is.finite(priority)))
    ggchord_stop(caller, ": position_priority must contain finite numbers")
  for (i in seq_len(nrow(input))) {
    if (is.na(labels[i]) || !nzchar(labels[i])) next
    before <- length(rows)
    address <- ggchord_grid_annotation_row(row_index, targets[i])
    available <- address$available
    observed <- address$observed
    for (part in address$blocks) {
      block <- part$block[1L]
      visible <- integer()
      if (cut) {
        edges <- ggchord_grid_cut_edges(boundary[i], part, observed, available, field)
        if (!length(edges)) next
        ax <- edges[1L]
      } else if (kind == "site") {
        column <- if (field == "column") source$pos[i] else
          observed$column[match(source$pos[i], observed$pos)]
        ax <- part$x[match(column, part$column)]
      } else {
        pos <- if (field == "column" || kind == "sequence") part$column else
          observed$pos[match(part$column, observed$column)]
        visible <- if (kind == "sequence") seq_along(pos) else
          which(pos >= source$start[i] & pos <= source$end[i])
        if (!length(visible)) next
        limits <- range(part$x[visible]) + c(-.5, .5)
        reverse <- if (length(visible) > 1L) pos[visible[1L]] > pos[tail(visible, 1L)] else
          is.unsorted(available$column) != (kind == "feature" && field == "source" &&
            identical(as.character(observed$strand[1L]), "-"))
        if (reverse) limits <- rev(limits)
        if (anchor %in% c("head", "tail")) {
          strand <- as.character(source$strand[i])
          if (!length(strand) || !strand %in% c("+", "-"))
            ggchord_stop("head and tail anchors require a known biological strand")
          if (strand == "-") limits <- rev(limits)
        }
        ax <- switch(anchor, start = , tail = limits[1L], end = , head = limits[2L], mean(limits))
      }
      if (!is.finite(ax)) next
      ay <- part$y[1L]
      f_xmin <- if (length(visible)) min(part$x[visible]) - .5 else ax - .5
      f_xmax <- if (length(visible)) max(part$x[visible]) + .5 else ax + .5
      f_ymin <- ay - .5
      f_ymax <- ay + .5
      polygons <- list()
      if (is.data.frame(owner_geometry) && nrow(owner_geometry)) {
        own <- owner_geometry[owner_geometry$source_row == matched[i] &
          owner_geometry$row_id == targets[i] & owner_geometry$.component == "polygon", , drop = FALSE]
        if (nrow(own)) {
          groups <- split(own, own$group)
          centres <- unique(available$y)
          polygons <- Filter(function(d) {
            centre <- mean(range(d$y))
            identical(which.min(abs(centres - centre)), which.min(abs(centres - ay)))
          }, groups)
          if (length(polygons)) {
            f_xmin <- min(vapply(polygons, function(d) min(d$x), numeric(1)))
            f_xmax <- max(vapply(polygons, function(d) max(d$x), numeric(1)))
            f_ymin <- min(vapply(polygons, function(d) min(d$y), numeric(1)))
            f_ymax <- max(vapply(polygons, function(d) max(d$y), numeric(1)))
          }
        }
      }
      rows[[length(rows) + 1L]] <- data.frame(index = i, block = block,
        seq_id = as.character(source$seq_id[i]), row_id = targets[i],
        instance = as.character(part$instance[1L]), anchor_x = ax, anchor_y = ay,
        x = ax + along[i] * metric[1L], y = ay + offset[i] * metric[2L],
        label = labels[i], size = styles$size[i],
        feat_xmin = f_xmin, feat_xmax = f_xmax,
        feat_ymin = f_ymin, feat_ymax = f_ymax, stringsAsFactors = FALSE)
      anchors[[length(rows)]] <- ggchord_grid_label_source_anchor(part, observed, ax, anchor, kind)
      footprints[[length(rows)]] <- polygons
    }
    if (length(rows) == before) {
      rows[[length(rows) + 1L]] <- data.frame(index = i, block = NA_integer_,
        seq_id = as.character(source$seq_id[i]), row_id = targets[i],
        instance = NA_character_, anchor_x = NA_real_, anchor_y = NA_real_,
        x = NA_real_, y = NA_real_, label = labels[i], size = styles$size[i],
        feat_xmin = NA_real_, feat_xmax = NA_real_, feat_ymin = NA_real_, feat_ymax = NA_real_)
      anchors[[length(rows)]] <- list(seq_id = as.character(source$seq_id[i]),
        pos = NA_real_, anchor = anchor, kind = kind, coordinate_type = NA_character_)
      footprints[[length(rows)]] <- list()
    }
  }
  if (!length(rows)) return(list())
  df <- do.call(rbind, rows)
  keep <- rep(FALSE, nrow(df))
  ang <- styles$angle[df$index]
  ang[is.na(ang)] <- if (layout$orientation %in% c("vertical", "normal")) 90 else 0
  hj <- styles$hjust[df$index]; hj[is.na(hj)] <- .5
  vj <- styles$vjust[df$index]; vj[is.na(vj)] <- .5
  fam <- styles$family[df$index]; fam[is.na(fam)] <- ""
  face <- styles$fontface[df$index]; face[is.na(face)] <- 1L
  lh <- styles$lineheight[df$index]; lh[is.na(lh)] <- 1.2
  cx <- cy <- width <- height <- rot_w_mm <- rot_h_mm <- rep(NA_real_, nrow(df))
  measured <- rep(FALSE, nrow(df))
  selected <- fit_applied <- fallback_reason <- rep(NA_character_, nrow(df))
  status <- rep("unplaced", nrow(df))
  reason <- rep("source_not_visible", nrow(df))
  overflow <- rep(FALSE, nrow(df))
  overflow_mode <- layout$overflow %||% "report"
  overlap_mode <- layout$overlap %||% "repel"
  padding <- layout$padding %||% 0
  panel <- c(range(frame$x), range(frame$y))
  if (!is.null(plot$coordinates$user_xlim))
    panel[1:2] <- c(max(panel[1], min(plot$coordinates$user_xlim)), min(panel[2], max(plot$coordinates$user_xlim)))
  if (!is.null(plot$coordinates$user_ylim))
    panel[3:4] <- c(max(panel[3], min(plot$coordinates$user_ylim)), min(panel[4], max(plot$coordinates$user_ylim)))
  for (k in order(-priority[df$index], seq_len(nrow(df)))) {
    if (is.na(df$block[k])) next
    bkey <- as.character(df$block[k])
    occupied <- if (!is.null(label_state)) label_state$placed[[bkey]] else NULL
    occupied <- occupied %||% list(x = numeric(), y = numeric(),
      width = numeric(), height = numeric(), allow = logical())
    row <- df[k, ]
    sign <- if (side[row$index] == "negative") -1 else 1
    sides <- if (side[row$index] == "both") c(1, -1) else sign
    candidates <- ggchord_label_fit_variants(row$label, row$size, layout, FALSE)
    rad <- ang[k] * pi / 180
    # Maintain both the physical footprint and its axis-aligned bounds.
    # The same measured size and justification are passed to geom_text.
    found <- permitted <- NULL
    first_failure <- NULL
    for (region in regions) {
      for (j in seq_len(nrow(candidates))) {
        variant <- candidates[j, ]
        measurement <- ggchord_grid_label_measure(variant$label, variant$size,
          fam[k], face[k], lh[k])
        mm <- measurement$mm
        device_measured <- measurement$measured
        dims <- c(abs(mm[1L] * cos(rad)) + abs(mm[2L] * sin(rad)),
          abs(mm[1L] * sin(rad)) + abs(mm[2L] * cos(rad)))
        wh <- dims * metric
        shift <- c((.5 - hj[k]) * mm[1L], (.5 - vj[k]) * mm[2L])
        delta <- c(shift[1L] * cos(rad) - shift[2L] * sin(rad),
          shift[1L] * sin(rad) + shift[2L] * cos(rad)) * metric
        for (direction in if (region == "adjacent") sides else sign) {
          limits <- panel
          desired <- c(row$x, row$y)
          if (region == "on_feature") {
            limits <- c(max(panel[1], row$feat_xmin), min(panel[2], row$feat_xmax),
              max(panel[3], row$feat_ymin), min(panel[4], row$feat_ymax))
          } else if (region == "adjacent") {
            # Stay on the requested side, between the owner and the next
            # visible row (or the boundary of this wrapped block).
            ys <- frame$labels$y[frame$labels$block == row$block]
            block_top <- frame$content_top[row$block]
            block_bottom <- frame$content_bottom[row$block]
            if (direction > 0) {
              next_row <- ys[ys > row$anchor_y]
              limits[3:4] <- c(max(limits[3], row$feat_ymax), min(limits[4], block_top, next_row - .5))
              desired[2L] <- row$feat_ymax + abs(offset[row$index]) * metric[2L]
            } else {
              next_row <- ys[ys < row$anchor_y]
              limits[3:4] <- c(max(limits[3], block_bottom, next_row + .5), min(limits[4], row$feat_ymin))
              desired[2L] <- row$feat_ymin - abs(offset[row$index]) * metric[2L]
            }
          } else if (automatic) {
            desired[2L] <- desired[2L] + direction * .5
          }
          polygons <- footprints[[k]]
          contains <- if (region == "on_feature" && length(polygons)) function(point) {
            box <- data.frame(cx = point[1L] / metric[1L], cy = point[2L] / metric[2L],
              ow = mm[1L], oh = mm[2L], angle = rad)
            pp <- lapply(polygons, function(d) {
              d$x <- d$x / metric[1L]; d$y <- d$y / metric[2L]; d$source_row <- 1L
              d
            })
            ggchord_feature_contains_label(box, pp, 1L)
          } else NULL
          allow <- if (repel) identical(overflow_mode, "overlap") else identical(overlap_mode, "allow")
          trial <- ggchord_grid_label_candidate(desired + delta, limits, wh[1L], wh[2L],
            occupied, metric, padding, repel, allow, contains)
          if (!is.null(trial)) {
            option <- list(trial = trial, delta = delta, region = region, variant = variant,
              dims = dims, wh = wh, measured = device_measured)
            if (trial$overlap && repel) permitted <- permitted %||% option else {
              found <- option
              break
            }
          }
          first_failure <- first_failure %||% region
        }
        if (!is.null(found)) break
      }
      if (!is.null(found)) break
    }
    found <- found %||% permitted
    if (is.null(found)) {
      reason[k] <- if (!repel && overlap_mode == "hide") "hidden_overlap" else
        if (overflow_mode == "hide") "hidden_overflow" else "unplaced_report"
      overflow[k] <- reason[k] != "hidden_overlap"
      next
    }
    keep[k] <- TRUE
    status[k] <- "placed"
    reason[k] <- if (found$trial$overlap) "overlap_allowed" else NA_character_
    selected[k] <- found$region
    if (found$region != regions[1L]) fallback_reason[k] <- paste0(first_failure, "_unavailable")
    fit_applied[k] <- found$variant$fit
    df$label[k] <- found$variant$label
    df$size[k] <- found$variant$size
    df$x[k] <- found$trial$centre[1L] - found$delta[1L]
    df$y[k] <- found$trial$centre[2L] - found$delta[2L]
    cx[k] <- found$trial$centre[1L]; cy[k] <- found$trial$centre[2L]
    width[k] <- found$wh[1L]; height[k] <- found$wh[2L]
    rot_w_mm[k] <- found$dims[1L]; rot_h_mm[k] <- found$dims[2L]
    measured[k] <- found$measured
    if (!is.null(label_state)) label_state$placed[[bkey]] <- list(
      x = c(occupied$x, cx[k]), y = c(occupied$y, cy[k]),
      width = c(occupied$width, width[k]), height = c(occupied$height, height[k]),
      allow = c(occupied$allow, if (repel) overflow_mode == "overlap" else overlap_mode == "allow"))
  }
  if (!is.null(label_state)) {
    diag_df <- data.frame(
      layer_id = layer$ggchord_layer_id %||% NA_character_,
      block = df$block,
      label = df$label,
      x = ifelse(keep, df$x, NA_real_),
      y = ifelse(keep, df$y, NA_real_),
      cx = cx,
      cy = cy,
      width = width,
      height = height,
      width_mm = rot_w_mm,
      height_mm = rot_h_mm,
      measurement = ifelse(measured, "device", "estimated"),
      status = ifelse(!keep, reason, status),
      overflow = overflow,
      region = ifelse(is.na(selected), regions[1L], selected),
      overflow_policy = overflow_mode,
      stringsAsFactors = FALSE
    )
    label_state$diagnostics[[length(label_state$diagnostics) + 1L]] <- diag_df
    pos_df <- data.frame(
      owner_layer = rep(layer$ggchord_layer_id %||% NA_character_, nrow(df)),
      entity_id = as.character((source$feature_id %||% source$site_id %||% source$entity_id %||% input$feature_id %||% labels)[df$index]),
      placement_unit_id = paste0(layer$ggchord_layer_id %||% "label", ":", df$block, ":", df$index),
      request_id = paste0(layer$ggchord_layer_id %||% "label", ":", seq_len(nrow(df))),
      source_members = I(lapply(df$index, function(i) {
        members <- source$source_members[[i]] %||% source$record_key[i] %||%
          source$.source_row[i] %||% matched[i]
        unique(unlist(members, use.names = FALSE))
      })),
      source_anchor = I(anchors),
      anchor_owner = rep(params$anchor_layer %||% NA_character_, nrow(df)),
      PANEL = rep(1L, nrow(df)),
      reference_id = df$seq_id,
      display_instance = df$instance,
      block = df$block,
      position_priority = priority[df$index],
      candidate_regions = I(rep(list(regions), nrow(df))),
      selected_region = selected,
      fallback_reason = fallback_reason,
      fit_applied = fit_applied,
      resolved_label_layout = I(rep(list(layout), nrow(df))),
      status = ifelse(keep, "placed", "unplaced"),
      reason_code = reason,
      display_anchor = I(lapply(seq_len(nrow(df)), function(k) if (is.finite(df$anchor_x[k])) c(x = df$anchor_x[k], y = df$anchor_y[k]) else NULL)),
      text_position = I(lapply(seq_len(nrow(df)), function(k) if (keep[k]) c(x = df$x[k], y = df$y[k], angle = ang[k]) else NULL)),
      stringsAsFactors = FALSE
    )
    label_state$positions[[length(label_state$positions) + 1L]] <- pos_df
  }
  df <- df[keep, , drop = FALSE]
  if (!nrow(df)) return(list())
  out_layers <- list()
  leader_mode <- params$leader %||% "auto"
  moved <- abs(df$x - df$anchor_x) > 1e-6 | abs(df$y - df$anchor_y) > 1e-6
  if ((leader_mode %in% c("straight", "elbow") || (repel && leader_mode == "auto")) && any(moved)) {
    seg_df <- df[moved, , drop = FALSE]
    lstyle <- params$leader_style %||% list()
    if (leader_mode == "elbow") {
      first <- seg_df
      first$x <- first$anchor_x
      seg_df$anchor_y <- seg_df$y
      seg_df <- rbind(first, seg_df)
    }
    seg_layer <- ggplot2::geom_segment(
      data = seg_df,
      mapping = aes(x = anchor_x, y = anchor_y, xend = x, yend = y),
      inherit.aes = FALSE,
      colour = lstyle$colour %||% "#555555",
      linewidth = lstyle$linewidth %||% 0.3,
      linetype = lstyle$linetype %||% "solid",
      alpha = lstyle$alpha %||% 0.85
    )
    out_layers[[length(out_layers) + 1L]] <- seg_layer
  }
  mapping <- aes(x = x, y = y, label = label)
  args <- list(inherit.aes = FALSE, show.legend = layer$show.legend,
    na.rm = isTRUE(layer$geom_params$na.rm))
  for (key in c("colour", "alpha", "size")) {
    q <- layer$ggchord_input_mapping[[key]] %||% if (isTRUE(layer$inherit.aes)) plot$mapping[[key]]
    fixed <- layer$aes_params[[key]]
    if (key == "size" && (params$label_size_fixed || is.null(params$size_source_values)))
      fixed <- df$size
    if (!is.null(q) && is.null(fixed)) {
      mapping[[key]] <- q
    } else args[[key]] <- fixed %||% switch(key, colour = "#1A1A1A", size = params$label_size)
  }
  styles$angle[is.na(styles$angle)] <- if (layout$orientation %in% c("vertical", "normal")) 90 else 0
  styles$hjust[is.na(styles$hjust)] <- .5
  styles$vjust[is.na(styles$vjust)] <- .5
  for (key in c("angle", "hjust", "vjust", "family", "fontface", "lineheight"))
    args[[key]] <- styles[[key]][df$index]
  text <- input[df$index, , drop = FALSE]
  text[c("x", "y", "label")] <- df[c("x", "y", "label")]
  text_layer <- do.call(ggplot2::geom_text, c(list(data = text, mapping = mapping), args))
  if ("size" %in% names(mapping) && !is.null(params$size_source_values)) {
    # Train the user's scale and guide on the source values, but draw and
    # export the exact physical sizes chosen by the placement solver.
    columns <- tail(make.unique(c(names(text), ".ggchord_grid_size_input",
      ".ggchord_grid_size_final")), 2L)
    raw <- rep_len(params$size_source_values, nrow(input))
    text[[columns[1L]]] <- raw[df$index]
    text[[columns[2L]]] <- df$size
    text_layer$data <- text
    final <- columns[2L]
    defaults <- ggplot2::GeomText$default_aes
    defaults[[final]] <- new_quosure(NA_real_, emptyenv())
    text_layer$mapping[[final]] <- new_quosure(call("I", sym(final)), baseenv())
    text_layer$geom <- ggproto(NULL, ggplot2::GeomText, default_aes = defaults,
      use_defaults = function(self, data, ...) {
        data <- ggproto_parent(ggplot2::GeomText, self)$use_defaults(data, ...)
        data$size <- as.numeric(data[[final]])
        data[[final]] <- NULL
        data
      })
    parent <- text_layer
    raw_column <- columns[1L]
    text_layer <- ggproto(NULL, parent, compute_aesthetics = function(self, data, plot) {
      start <- self$computed_mapping
      start$size <- new_quosure(sym(raw_column), emptyenv())
      evaluation <- ggproto(NULL, self, computed_mapping = start)
      ggproto_parent(parent, evaluation)$compute_aesthetics(data, plot)
    })
  }
  text_layer$ggchord_layer_id <- layer$ggchord_layer_id
  out_layers[[length(out_layers) + 1L]] <- text_layer
  out_layers
}

ggchord_grid_project <- function(plot, space, metric) {
  domain <- plot$ggchord$grid_domain
  frame <- ggchord_grid_frame(domain, space, metric)
  plot$scales <- plot$scales$clone()
  plot$scales$scales <- Filter(function(scale) !any(scale$aesthetics %in% c("x", "y")),
    plot$scales$scales)
  coordinates <- plot$coordinates
  plot$coordinates <- ggproto(NULL, coordinates, grid_frame = frame)
  plot$mapping <- ggchord_alignment_mappings(plot$mapping)
  logo_index <- 0L
  consensus_index <- 0L
  label_state <- new.env(parent = emptyenv())
  label_state$placed <- list()
  label_state$diagnostics <- list()
  label_state$positions <- list()
  feature_layers <- Filter(function(layer) (layer$ggchord_type %||% "") %in%
    c("gene_poly", "restriction_site"), plot$layers)
  label_layers <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_params$type, "domain_label"), logical(1)))
  if (length(feature_layers) || length(label_layers))
    label_state$row_index <- ggchord_grid_annotation_rows(plot$ggchord_alignment, frame$blocks)
  label_state$features <- setNames(lapply(feature_layers, ggchord_grid_feature,
    plot = plot, frame = frame, metric = metric, row_index = label_state$row_index),
    vapply(feature_layers, function(layer) layer$ggchord_layer_id, character(1)))
  fixed <- vapply(plot$layers[label_layers], function(layer)
    !inherits(layer$ggchord_params$label_layout, "LabelLayoutRepel"), logical(1))
  labels <- list()
  for (i in label_layers[order(!fixed)]) {
    layer <- plot$layers[[i]]
    labels[[layer$ggchord_layer_id]] <- ggchord_grid_label(layer, plot, frame, metric, label_state)
  }
  plot$layers <- unlist(lapply(plot$layers, function(layer) {
    type <- layer$ggchord_type %||% ""
    if (type == "seq") return(list(ggplot2::geom_blank(data = data.frame(), inherit.aes = FALSE)))
    if (type == "seq_group_label") {
      geometry <- ggchord_grid_group_labels(layer, domain, frame, metric, plot$ggchord_alignment)
      return(list(ggchord_grid_materialized_layer(layer, geometry, ggchord_effective_mapping(layer))))
    }
    if (type == "track") return(list(layer))
    if (type %in% c("gene_poly", "restriction_site"))
      return(list(label_state$features[[layer$ggchord_layer_id]]))
    if (identical(layer$ggchord_params$type, "domain_label"))
      return(labels[[layer$ggchord_layer_id]])
    if (!is.null(layer$ggchord_params$grid_arc_space))
      return(list(ggchord_grid_link_arcs(layer, plot, frame, metric)))
    if (type == "link") return(list(ggchord_project_grid_link(layer, plot, frame)))
    if (type == "ribbon") return(list(ggchord_project_grid_ribbon(layer, plot, frame, metric)))
    if (nzchar(type) || (identical(layer$ggchord_character_space, "backbone") &&
        !is.null(layer$ggchord_pair_member)))
      ggchord_stop("This layer cannot be drawn in coord_grid()")
    data <- layer$layer_data(plot$data)
    if (!is.null(layer$grid_logo)) {
      address <- ggchord_grid_addresses(domain, rep("", nrow(data)), data$column)
      keep <- !is.na(address$x) & is.finite(data$height) & data$height != 0
      data <- data[keep, , drop = FALSE]
      blk <- address$block[keep]
      base <- frame$content_top[blk] - (logo_index + 1) * 12 * metric[2L]
      logo_index <<- logo_index + 1L
      min_h <- attr(layer$data, "min_height") %||% 0
      max_h <- attr(layer$data, "max_height")
      span_h <- max(max_h - min_h, 1e-9)
      data$.grid_xmin <- address$x[keep] - .45
      data$.grid_xmax <- address$x[keep] + .45
      data$.grid_ymin <- base + (data$ymin - min_h) / span_h * 11 * metric[2L]
      data$.grid_ymax <- base + (data$ymax - min_h) / span_h * 11 * metric[2L]
      if (identical(layer$grid_logo$method, "weight")) {
        # The zero baseline follows declared visible columns, including
        # those whose weights produce no glyphs. Split at gaps and wraps.
        layer$geom_params$zero_lines <- NULL
        visible <- unique(address[!is.na(address$x), c("block", "x"), drop = FALSE])
        visible <- visible[order(visible$block, visible$x), , drop = FALSE]
        if (nrow(visible)) {
          runs <- cumsum(c(TRUE, diff(visible$block) != 0 | diff(visible$x) != 1))
          spans <- split(visible, runs)
          first <- vapply(spans, function(d) min(d$x) - .5, numeric(1))
          last <- vapply(spans, function(d) max(d$x) + .5, numeric(1))
          blocks <- vapply(spans, function(d) as.integer(d$block[1L]), integer(1))
          zero <- frame$content_top[blocks] - logo_index * 12 * metric[2L] +
            (0 - min_h) / span_h * 11 * metric[2L]
          layer$geom_params$zero_lines <- data.frame(x = first, xend = last, y = zero, yend = zero)
          if (!nrow(data)) {
            # The native Layer skips empty geometry. Draw the baseline of
            # an all-zero visible logo without introducing a dummy glyph.
            parent <- ggchord_grid_materialized_layer(layer, data)
            layer <- ggproto(NULL, parent, draw_geom = function(self, data, layout) {
              lapply(layout$panel_params, function(panel)
                self$geom$draw_panel(data, panel, layout$coord,
                  zero_lines = self$geom_params$zero_lines))
            })
            return(list(layer))
          }
        }
      }
      return(list(ggchord_grid_materialized_layer(layer, data)))
    }
    if (all(c("row_id", "column") %in% names(data))) {
      summary <- NULL
      if (isTRUE(layer$grid_consensus)) {
        consensus_index <<- consensus_index + 1L
        summary <- frame$consensus[consensus_index]
      }
      visual <- layer$ggchord_grid_visual_source
      keys <- if (!is.null(visual)) ggchord_grid_cell_key(data)
      data <- ggchord_grid_cells(data, frame, summary)
      out <- ggchord_grid_materialized_layer(layer, data,
        mapping = ggchord_alignment_mappings(layer$mapping))
      if (!is.null(visual))
        out$ggchord_grid_visual_source <- ggchord_visual_rows(visual,
          match(ggchord_grid_cell_key(data), keys))
      return(list(out))
    }
    list(layer)
  }), recursive = FALSE)
  if (length(plot$ggchord$track_entries)) {
    plot <- ggchord_project_grid_tracks(plot, frame, metric, space)
  }
  if (length(plot$ggchord$scoped_scales))
    plot <- ggchord_apply_scoped_scales(plot, ggchord_drawing_scopes(plot))
  plot$layers <- c(plot$layers, list(ggplot2::geom_blank(
    data = data.frame(x = frame$x, y = frame$y), mapping = aes(x = x, y = y), inherit.aes = FALSE)))
  plot <- ggchord_grid_axes(plot, frame, metric)
  if (length(label_state$diagnostics)) {
    plot$ggchord$grid_label_diagnostics <- do.call(rbind, label_state$diagnostics)
  }
  if (length(label_state$positions)) {
    plot$ggchord$grid_label_positions <- ggchord_rbind_fill(label_state$positions)
  }
  ggchord_build_native(ggchord_frame_facets(plot))
}

ggchord_build_grid <- function(plot) {
  plot <- ggchord_grid_inputs(plot)
  native_theme <- plot$ggchord$native_theme
  if (!isTRUE(attr(native_theme, "complete"))) {
    # Grid starts with these elements blank. A partial override takes any
    # missing properties from its parent elements in the theme hierarchy.
    for (name in c("axis.line", "axis.ticks", "axis.title.y"))
      plot$theme[[name]] <- native_theme[[name]] %||% element_blank()
  }
  domain <- plot$ggchord$grid_domain
  plot$ggchord$grid_axis <- ggchord_grid_wrapped_axis(plot)
  label_layers <- Filter(function(layer) identical(layer$ggchord_params$type, "domain_label"),
    plot$layers)
  plot$ggchord$grid_label_inputs <- setNames(lapply(label_layers,
    ggchord_grid_label_inputs, plot = plot),
    vapply(label_layers, function(layer) layer$ggchord_layer_id, character(1)))
  plot <- ggchord_prepare_site_size_scales(plot, grid_labels = plot$ggchord$grid_label_inputs)
  for (layer in plot$layers) {
    id <- layer$ggchord_layer_id %||% ""
    prepared <- plot$ggchord$grid_label_inputs[[id]]
    if (!is.null(prepared))
      plot$ggchord$grid_label_inputs[[id]]$styles <- ggchord_label_styles(layer, prepared$input, plot)
  }
  space <- ggchord_grid_spacing(plot)
  canvas <- ggchord_render_dimensions()
  canvas[!is.finite(canvas)] <- 160
  ratio <- plot$coordinates$ratio
  metric <- c(domain$width, domain$count * (length(domain$rows) + space$consensus)) / canvas
  if (!is.null(ratio)) metric <- max(metric * c(1, ratio)) / c(1, ratio)
  physical <- any(unlist(space[setdiff(names(space), c("consensus", "axis_top"))]) > 0) ||
    domain$count > 1L ||
    any(vapply(plot$layers, function(l) isTRUE(l$ggchord_params$physical_layout), logical(1)))
  # Measure the same gtable that will be rendered. The Track statistics
  # have already been computed once, independently of physical spacing.
  # Subtract known fixed mm margins so Iteration 1 starts near the true fixed point
  if (physical && is.list(space) && length(canvas) == 2L && all(is.finite(canvas)) && all(canvas > 0)) {
    pad_x <- (space$left %||% 0) + (space$right %||% 0)
    pad_y <- domain$count * ((space$top %||% 0) + (space$bottom %||% 0) +
      (space$logo %||% 0) + (space$axis %||% 0)) + max(0, domain$count - 1) * (space$block_gap %||% 0)
    avail <- pmax(canvas * 0.25, canvas - c(pad_x, pad_y))
    n_rows_est <- max(1, length(domain$rows))
    c_xy <- c(max(1, domain$width), max(1, domain$count * (n_rows_est + (space$consensus %||% 0))))
    est <- c_xy / avail
    if (!is.null(ratio) && is.finite(ratio) && ratio > 0) {
      est <- max(est * c(1, ratio)) / c(1, ratio)
    }
    if (all(is.finite(est)) && all(est > 0)) metric <- est
  }
  budget <- if (physical && dev.cur() != 1L) 12L else 1L
  residual <- NA_real_
  status <- if (physical) "estimated" else "not_required"
  previous <- NULL
  grid_frame_only <- inherits(plot$facet, "FacetNull") &&
    all(vapply(plot$layers, function(l) !is.null(l$ggchord_type) ||
      inherits(l, "LayerResidue") || !is.null(l$grid_logo), logical(1)))
  for (i in seq_len(budget)) {
    built <- ggchord_grid_project(plot, space, unname(metric))
    if (!physical || dev.cur() == 1L) break
    measure_tbl <- if (grid_frame_only) ggchord_base_gtable(built, frame_only = TRUE) else ggplot_gtable(built)
    context <- ggchord_panel_context(measure_tbl, built)
    if (!identical(context$status, "measured")) break
    updated <- unname(context$units_per_mm)
    residual <- max(abs(updated / metric - 1))
    status <- if (is.finite(residual) && residual < .001) "measured" else "nonconverged"
    if (status == "measured" || !is.finite(residual)) break
    # In one fixed-aspect branch the physical margins produce an affine
    # relation between the assumed and measured scale. Infer its fixed
    # point from two measurements, then verify on the actual panel.
    step <- updated - metric
    next_metric <- updated
    if (!is.null(previous)) {
      delta <- step - previous$step
      stable <- is.finite(delta) & abs(delta) > 1e-10 * metric
      candidate <- metric
      candidate[stable] <- metric[stable] - step[stable] *
        (metric[stable] - previous$metric[stable]) / delta[stable]
      use <- stable & is.finite(candidate) & candidate > 0 &
        candidate < 8 * pmax(updated, metric)
      if (!is.null(ratio) && all(use)) {
        candidate <- max(candidate * c(1, ratio)) / c(1, ratio)
        next_metric <- candidate
      } else if (is.null(ratio)) next_metric[use] <- candidate[use]
    }
    previous <- list(metric = metric, step = step)
    metric <- next_metric
  }
  built$plot$ggchord$grid_refinement <- list(status = status, residual = residual,
    budget = budget, iterations = i, tolerance = .001)
  if (identical(status, "nonconverged"))
    warning("Grid layout did not converge; geometry is approximate", call. = FALSE)
  ggchord_check_grid_ribbon_limits(plot, built$layout$coord$grid_frame)
  ggchord_check_grid_link_limits(plot, built$layout$coord$grid_frame)
  built
}

# Resolve an optional display row without ever replacing a scientific ID.
ggchord_grid_target_rows <- function(cells, ids, rows = NULL, caller) {
  if ((!is.character(ids) && !is.factor(ids)) || anyNA(ids))
    ggchord_stop(caller, ": seq_id must name a registered source sequence")
  ids <- as.character(ids)
  rows <- if (is.null(rows)) rep(NA_character_, length(ids)) else as.character(rows)
  if (length(rows) != length(ids)) ggchord_stop(caller, ": supply one row_id per observation")
  keys <- unique(cells[c("seq_id", "row_id")])
  declared <- !is.na(rows)
  idx <- match(rows[declared], keys$row_id)
  if (anyNA(idx) || any(keys$seq_id[idx] != ids[declared]))
    ggchord_stop(caller, ": row_id does not belong to the declared seq_id")
  by_source <- split(keys$row_id, keys$seq_id)
  choices <- unname(by_source[ids[!declared]])
  n <- lengths(choices)
  if (any(n == 0L)) ggchord_stop(caller, ": unknown registered seq_id")
  if (any(n > 1L)) ggchord_stop(caller, ": ambiguous source sequence; supply row_id")
  if (any(!declared)) rows[!declared] <- unlist(choices, use.names = FALSE)
  rows
}
