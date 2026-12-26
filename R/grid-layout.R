# Derived or projected tables replace the render's source snapshot. Do not
# call the original layer_data() again or discard the new display coordinates.
ggchord_grid_materialized_layer <- function(layer, data, mapping = layer$mapping) {
  ggproto(NULL, layer, data = data, mapping = mapping,
    layer_data = function(self, plot_data) self$data)
}

ggchord_grid_reference_claim <- function(layer, cells) {
  ggchord_reference_claim(ggchord_layer_input_data(layer, cells), layer$ggchord_input_mapping,
    "geom_seq()", topology = layer$ggchord_params$seq_topology, seq_unit = layer$ggchord_params$seq_unit)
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
  cells <- ggchord_character_data(plot)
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
    } else if (!is.null(layer$ggchord_params$seq_topology) || !is.null(layer$ggchord_params$seq_unit)) {
      # Handled after default reference derivation below.
    }
  }
  if (!is.null(reference)) ggchord_grid_check_reference(cells, reference)
  if (is.null(reference)) {
    ids <- unique(as.character(cells$seq_id))
    lens <- vapply(ids, function(id) {
      sub <- cells[cells$seq_id == id, , drop = FALSE]
      sl <- sub$source_length[!is.na(sub$source_length)]
      if (length(sl)) max(sl) else max(c(1, sub$pos[!is.na(sub$pos)]))
    }, numeric(1))
    units <- vapply(ids, function(id) {
      u <- unique(as.character(cells$seq_unit[cells$seq_id == id]))
      u <- u[!is.na(u) & nzchar(u)]
      if (length(u)) u[1L] else "bp"
    }, character(1))
    circ <- vapply(ids, function(id) {
      vals <- cells$source_circular[cells$seq_id == id]
      if (is.null(vals) || all(is.na(vals))) NA_character_
      else if (any(!is.na(vals) & vals)) "circular" else "linear"
    }, character(1))
    reference <- data.frame(seq_id = ids, length = lens, seq_unit = units,
      topology = circ, stringsAsFactors = FALSE)
    for (layer in plot$layers) {
      if (!identical(layer$ggchord_type, "seq") || !is.null(layer$ggchord_input_data)) next
      reference <- ggchord_apply_seq_metadata(reference, layer$ggchord_params$seq_topology, "topology", "geom_seq()")
      reference <- ggchord_apply_seq_metadata(reference, layer$ggchord_params$seq_unit, "seq_unit", "geom_seq()")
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
    fields <- c("seq_id", "pos", "letter", "strand", "seq_unit",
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
    if (is_waiver(layer$data) && !has_local_address) return(layer)
    lgaps <- layer$ggchord_gap_chars %||% plot_gaps
    lalpha <- layer$ggchord_alphabet %||% plot_alpha
    raw_layer_data <- if (is_waiver(layer$data)) {
      if (is.data.frame(raw_plot_data) && !inherits(raw_plot_data, "ggchord_grid_df")) raw_plot_data else cells
    } else if (isTRUE(layer$ggchord_grid_evaluated)) {
      layer$data
    } else {
      layer$layer_data(cells)
    }
    mapped <- ggchord_character_table(raw_layer_data,
      lmap, "geom_grid()",
      alphabet = lalpha, gap_chars = lgaps, aligned = layer$ggchord_aligned)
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
    if (isTRUE(layer$ggchord_grid_evaluated)) {
      layer$data <- d
      layer
    } else {
      ggchord_grid_materialized_layer(layer, d)
    }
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
    frequency <- !consensus && ("frequency" %in% names(mapping) ||
      (is_waiver(layer$data) == FALSE && "frequency" %in% names(data) &&
        !all(c("seq_id", "row_id", "column") %in% names(data))))
    raw_source <- if (is_waiver(layer$data)) cells else data
    raw_unaligned <- !frequency &&
      identical(attr(raw_source, "ggchord_conversion", exact = TRUE)$format, "unaligned characters") &&
      !"alignment_id" %in% names(raw_source)
    if (raw_unaligned && (!consensus || !isFALSE(layer$ggchord_aligned))) {
      if (consensus) {
        ggchord_stop("geom_consensus(): input is explicitly unaligned (as_ggchord_grid()); use as_ggchord_alignment() or pass aligned = FALSE for exploratory column summaries")
      } else {
        ggchord_stop("geom_logo(): input is explicitly unaligned (as_ggchord_grid()); use as_ggchord_alignment() or supply a precomputed frequency table")
      }
    }
    if (!frequency && is_waiver(layer$data) && !length(layer$ggchord_address)) {
      data <- cells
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
      raw_waiver <- if (is.data.frame(raw_plot_data) && !inherits(raw_plot_data, "ggchord_grid_df")) raw_plot_data else cells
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
    data <- if (consensus) ggchord_grid_consensus_data(data, gap_chars = lgaps) else
      ggchord_grid_logo_data(data, layer$grid_logo$method, layer$grid_logo$correction,
        alphabet = lalpha, gap_chars = lgaps)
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
    margin <- max(unlist(policy$offset %||% 3)) + max(params$label_size)
    if (any(sides != "negative")) space$row_top <- pmax(space$row_top, margin)
    if ("negative" %in% sides) space$row_bottom <- pmax(space$row_bottom, margin)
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

ggchord_grid_feature <- function(layer, plot, frame, metric) {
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
  slots <- frame$blocks
  geometry <- list()
  for (index in seq_len(NROW(input))) {
    row <- input[index, , drop = FALSE]
    available <- slots[slots$row_id == targets[index], , drop = FALSE]
    observed <- cells[cells$row_id == targets[index], , drop = FALSE]
    if (!nrow(available)) next
    shape_spec <- rep_len(shape, NROW(input))[index]
    profile <- ggchord_parse_feature_shape(shape_spec)
    if (site && at_cut) {
      if (any(observed$seq_unit == "aa", na.rm = TRUE))
        ggchord_stop(caller, ": cleavage boundaries require bp coordinates")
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
      for (block in unique(available$block)) {
        part <- available[available$block == block, , drop = FALSE]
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
      for (block in unique(available$block)) {
        part <- available[available$block == block, , drop = FALSE]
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
      positions <- observed$pos
      interval <- which(!is.na(positions) & positions >= ends[1L] & positions <= ends[2L])
      if (!length(interval)) next
      ends <- range(observed$column[interval])
      source_direction <- if (observed$strand[1L] == "-") -1 else 1
    }
    visible <- available[available$column >= ends[1L] & available$column <= ends[2L], , drop = FALSE]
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

ggchord_grid_label <- function(layer, plot, frame, metric, label_state = NULL) {
  params <- layer$ggchord_params
  cells <- plot$ggchord_alignment
  caller <- "geom_feature_label() in coord_grid()"
  kind <- params$label_kind %||% "feature"
  slots <- frame$blocks
  layout <- params$label_layout
  automatic <- is_waiver(layout)
  if (automatic) layout <- label_fixed(orientation = "horizontal", offset = 3)
  repel <- inherits(layout, "LabelLayoutRepel")
  if (identical(params$anchor, "center")) ggchord_stop("A centre label requires coord_circular()")
  if (kind == "sequence" && is.null(layer$ggchord_input_data) && is.null(params$reference)) {
    refs <- unique(cells[c("seq_id", "row_id")])
    input <- ggchord_resolve_layer_input(layer, data = refs)
  } else {
    input <- ggchord_resolve_layer_input(layer, cells)
  }
  if (!NROW(input)) return(list())
  kind <- ggchord_label_kind(params, input)
  source <- input
  owner_params <- params
  if (!is.null(params$anchor_data)) {
    matched <- ggchord_label_match(input, params$anchor_data, kind,
      isTRUE(params$anchor_same_source), params$anchor_location)
    source <- params$anchor_data[matched, , drop = FALSE]
    owner <- match(params$anchor_layer, vapply(plot$layers, function(x) x$ggchord_layer_id %||% "", ""))
    owner_params <- plot$layers[[owner]]$ggchord_params
  }
  field <- ggchord_grid_annotation_space(owner_params, source)
  targets <- ggchord_grid_target_rows(cells, source$seq_id, source[["row_id"]], caller)
  labels <- as.character(input$label %||% source$label %||% source$seq_id)
  if (identical(layout$fit, "wrap")) labels <- ggchord_label_wrap_text(labels, layout$wrap)
  styles <- ggchord_label_styles(layer, input, plot)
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
  for (i in seq_len(nrow(input))) {
    if (is.na(labels[i]) || !nzchar(labels[i])) next
    available <- slots[slots$row_id == targets[i], , drop = FALSE]
    observed <- cells[cells$row_id == targets[i], , drop = FALSE]
    for (block in unique(available$block)) {
      part <- available[available$block == block, , drop = FALSE]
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
      if (automatic || repel) ay <- ay + if (side[i] == "negative") -.5 else .5
      f_xmin <- if (kind == "feature" && length(visible)) min(part$x[visible]) - .5 else ax - .5
      f_xmax <- if (kind == "feature" && length(visible)) max(part$x[visible]) + .5 else ax + .5
      rows[[length(rows) + 1L]] <- data.frame(index = i, block = block,
        seq_id = as.character(source$seq_id[i]),
        row_id = as.character(observed$row_id[1L] %||% source$seq_id[i]),
        anchor_x = ax, anchor_y = ay, x = ax + along[i] * metric[1L],
        y = ay + offset[i] * metric[2L], label = labels[i], size = styles$size[i],
        feat_xmin = f_xmin, feat_xmax = f_xmax,
        feat_ymin = part$y[1L] - .5, feat_ymax = part$y[1L] + .5,
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(list())
  df <- do.call(rbind, rows)
  keep <- rep(TRUE, nrow(df))
  measured <- dev.cur() > 1L
  ang <- styles$angle[df$index]
  ang[is.na(ang)] <- if (layout$orientation %in% c("vertical", "normal")) 90 else 0
  hj <- styles$hjust[df$index]; hj[is.na(hj)] <- .5
  vj <- styles$vjust[df$index]; vj[is.na(vj)] <- .5
  if (measured) {
    fam <- styles$family[df$index]; fam[is.na(fam)] <- ""
    face <- styles$fontface[df$index]; face[is.na(face)] <- 1L
    lh <- styles$lineheight[df$index]; lh[is.na(lh)] <- 1.2
    inches <- tryCatch(
      ggchord_text_inches(df$label, df$size, fam, face, lh, "text"),
      error = function(e) NULL
    )
    if (!is.null(inches) && all(is.finite(inches))) {
      w_mm <- inches[1L, ] * 25.4
      h_mm <- inches[2L, ] * 25.4
    } else {
      measured <- FALSE
    }
  }
  if (!measured) {
    w_mm <- pmax(1.0, nchar(df$label, type = "width") * .55 * df$size)
    h_mm <- pmax(0.5, 1.2 * df$size)
  }
  # Rotate in physical mm FIRST, then project onto separately scaled x/y axes.
  rad <- ang * pi / 180
  rot_w_mm <- abs(w_mm * cos(rad)) + abs(h_mm * sin(rad))
  rot_h_mm <- abs(w_mm * sin(rad)) + abs(h_mm * cos(rad))
  width <- rot_w_mm * metric[1L]
  height <- rot_h_mm * metric[2L]
  # Visual box centre accounts for hjust/vjust and rotation in physical mm.
  dx_mm <- (0.5 - hj) * w_mm
  dy_mm <- (0.5 - vj) * h_mm
  cx <- df$x + (dx_mm * cos(rad) - dy_mm * sin(rad)) * metric[1L]
  cy <- df$y + (dx_mm * sin(rad) + dy_mm * cos(rad)) * metric[2L]
  region_name <- layout$region %||% "auto"
  overflow_mode <- layout$overflow %||% "report"
  overlap_mode <- layout$overlap %||% if (repel) "repel" else "allow"
  status <- rep("placed", nrow(df))
  reason <- rep(NA_character_, nrow(df))
  is_on_feature <- identical(region_name, "on_feature")
  feat_over <- is_on_feature & (
    (cx - width / 2 < df$feat_xmin) | (cx + width / 2 > df$feat_xmax) |
    (cy - height / 2 < df$feat_ymin) | (cy + height / 2 > df$feat_ymax)
  )
  for (block in unique(df$block)) {
    bkey <- as.character(block)
    prev <- if (!is.null(label_state)) label_state$placed[[bkey]] else NULL
    px <- if (!is.null(prev)) prev$x else numeric()
    py <- if (!is.null(prev)) prev$y else numeric()
    pw <- if (!is.null(prev)) prev$width else numeric()
    ph <- if (!is.null(prev)) prev$height else numeric()
    for (k in which(df$block == block)) {
      if (is_on_feature && feat_over[k] && identical(overflow_mode, "hide")) {
        keep[k] <- FALSE
        status[k] <- "unplaced"
        reason[k] <- "hidden_overflow"
        next
      }
      if (length(px)) {
        near <- which(abs(px - cx[k]) < (pw + width[k]) / 2 - 1e-9)
        direction <- if (side[df$index[k]] == "negative") -1 else 1
        if (repel && !(is_on_feature && identical(overflow_mode, "overlap"))) {
          for (j in near[order(direction * py[near])]) {
            gap <- (height[k] + ph[j]) / 2
            if (abs(cy[k] - py[j]) >= gap - 1e-9) next
            shift_y <- (py[j] + direction * (gap + (layout$padding %||% 0) * metric[2L])) - cy[k]
            df$y[k] <- df$y[k] + shift_y
            cy[k] <- cy[k] + shift_y
            status[k] <- "repelled"
            reason[k] <- "repelled"
          }
        } else if (identical(overlap_mode, "hide")) {
          hit <- any(vapply(near, function(j)
            abs(cy[k] - py[j]) < (height[k] + ph[j]) / 2 - 1e-9, logical(1)))
          if (hit) {
            keep[k] <- FALSE
            status[k] <- "unplaced"
            reason[k] <- "hidden_overlap"
            next
          }
        } else if (length(near)) {
          hit <- any(vapply(near, function(j)
            abs(cy[k] - py[j]) < (height[k] + ph[j]) / 2 - 1e-9, logical(1)))
          if (hit) {
            status[k] <- "placed"
            reason[k] <- "overlap_allowed"
          }
        }
      }
      if (keep[k]) {
        px <- c(px, cx[k]); py <- c(py, cy[k])
        pw <- c(pw, width[k]); ph <- c(ph, height[k])
      }
    }
    if (!is.null(label_state)) {
      label_state$placed[[bkey]] <- list(x = px, y = py, width = pw, height = ph)
    }
  }
  fx <- range(frame$x, na.rm = TRUE); fy <- range(frame$y, na.rm = TRUE)
  # Check actual frame overflow only for on_feature labels or true x-axis bounds;
  # adjacent labels placed slightly above/below rows are checked against canvas bounds.
  overflow <- if (is_on_feature) {
    feat_over
  } else {
    (cx - width / 2 < fx[1L]) | (cx + width / 2 > fx[2L]) |
      (cy - height / 2 < fy[1L]) | (cy + height / 2 > fy[2L])
  }
  if (!is.null(label_state)) {
    diag_df <- data.frame(
      layer_id = layer$ggchord_layer_id %||% NA_character_,
      block = df$block,
      label = df$label,
      x = df$x,
      y = df$y,
      cx = cx,
      cy = cy,
      width = width,
      height = height,
      width_mm = rot_w_mm,
      height_mm = rot_h_mm,
      measurement = if (measured) "device" else "estimated",
      status = ifelse(!keep, reason, status),
      overflow = overflow,
      region = region_name,
      overflow_policy = overflow_mode,
      stringsAsFactors = FALSE
    )
    label_state$diagnostics[[length(label_state$diagnostics) + 1L]] <- diag_df
    pos_df <- data.frame(
      owner_layer = rep(layer$ggchord_layer_id %||% NA_character_, nrow(df)),
      entity_id = as.character(input$feature_id[df$index] %||% df$label),
      placement_unit_id = paste0(layer$ggchord_layer_id %||% "label", ":", df$block, ":", df$index),
      request_id = paste0(layer$ggchord_layer_id %||% "label", ":", seq_len(nrow(df))),
      source_members = I(as.list(df$index)),
      PANEL = rep(1L, nrow(df)),
      reference_id = df$seq_id,
      display_instance = df$row_id,
      selected_region = rep(region_name, nrow(df)),
      status = ifelse(keep, "placed", "unplaced"),
      reason_code = ifelse(!is.na(reason), reason,
        ifelse(keep & overflow & is_on_feature, "overflow_reported", NA_character_)),
      display_anchor = I(lapply(seq_len(nrow(df)), function(k) c(x = df$anchor_x[k], y = df$anchor_y[k]))),
      text_position = I(lapply(seq_len(nrow(df)), function(k) c(x = df$x[k], y = df$y[k], angle = ang[k]))),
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
    q <- layer$ggchord_input_mapping[[key]]
    fixed <- layer$aes_params[[key]]
    if (key == "size" && params$label_size_fixed) fixed <- params$label_size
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
  plot$layers <- unlist(lapply(plot$layers, function(layer) {
    type <- layer$ggchord_type %||% ""
    if (type == "seq") return(list(ggplot2::geom_blank(data = data.frame(), inherit.aes = FALSE)))
    if (type == "seq_group_label") {
      geometry <- ggchord_grid_group_labels(layer, domain, frame, metric, plot$ggchord_alignment)
      return(list(ggchord_grid_materialized_layer(layer, geometry, ggchord_effective_mapping(layer))))
    }
    if (type == "track") return(list(layer))
    if (type %in% c("gene_poly", "restriction_site"))
      return(list(ggchord_grid_feature(layer, plot, frame, metric)))
    if (identical(layer$ggchord_params$type, "domain_label"))
      return(ggchord_grid_label(layer, plot, frame, metric, label_state = label_state))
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
      keep <- !is.na(address$x) & data$height > 0
      data <- data[keep, , drop = FALSE]
      base <- frame$content_top[address$block[keep]] - (logo_index + 1) * 12 * metric[2L]
      logo_index <<- logo_index + 1L
      limit <- attr(layer$data, "max_height")
      data$.grid_xmin <- address$x[keep] - .45
      data$.grid_xmax <- address$x[keep] + .45
      data$.grid_ymin <- base + data$ymin / limit * 11 * metric[2L]
      data$.grid_ymax <- base + data$ymax / limit * 11 * metric[2L]
      return(list(ggchord_grid_materialized_layer(layer, data)))
    }
    if (all(c("row_id", "column") %in% names(data))) {
      summary <- NULL
      if (isTRUE(layer$grid_consensus)) {
        consensus_index <<- consensus_index + 1L
        summary <- frame$consensus[consensus_index]
      }
      data <- ggchord_grid_cells(data, frame, summary)
      return(list(ggchord_grid_materialized_layer(layer, data,
        mapping = ggchord_alignment_mappings(layer$mapping))))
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
  budget <- if (physical && dev.cur() != 1L) 12L else 1L
  residual <- NA_real_
  status <- if (physical) "estimated" else "not_required"
  previous <- NULL
  for (i in seq_len(budget)) {
    built <- ggchord_grid_project(plot, space, unname(metric))
    if (!physical || dev.cur() == 1L) break
    context <- ggchord_panel_context(ggplot_gtable(built), built)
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
