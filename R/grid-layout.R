# Derived or projected tables replace the render's source snapshot. Do not
# call the original layer_data() again or discard the new display coordinates.
ggchord_grid_materialized_layer <- function(layer, data, mapping = layer$mapping) {
  ggproto(NULL, layer, data = data, mapping = mapping,
    layer_data = function(self, plot_data) self$data)
}

ggchord_grid_reference_claim <- function(layer, cells) {
  ggchord_reference_table(ggchord_layer_input_data(layer, cells), "geom_seq()")
}

ggchord_grid_inputs <- function(plot) {
  cells <- ggchord_character_data(plot)
  plot$data <- cells
  plot <- ggchord_cache_render_inputs(plot)
  plot$ggchord_alignment <- cells
  reference <- NULL
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "seq")) next
    if (!layer$ggchord_params$seq_style %in% c("none", "auto"))
      ggchord_stop("geom_seq(): coord_grid() accepts only geometry = 'auto' or 'none'")
    if (!is.null(layer$ggchord_input_data)) {
      claim <- ggchord_grid_reference_claim(layer, cells)
      if (!is.null(reference)) ggchord_check_reference_claim(reference, claim, character(), TRUE, "geom_seq()")
      else reference <- claim
    }
  }
  if (!is.null(reference)) ggchord_grid_check_reference(cells, reference)
  plot$ggchord$data$seq_data <- reference
  plot$layers <- lapply(plot$layers, function(layer) {
    if (identical(layer$ggchord_type, "annotation")) layer <- ggchord_materialize_annotation(layer, plot)
    layer
  })
  # Freeze character callbacks once per build and validate even when no
  # connections are drawn. Selection may remove cells, never redefine them.
  keys <- ggchord_grid_cell_key(cells)
  check_cells <- function(data, caller) {
    data <- ggchord_alignment_cells(data, caller)
    at <- match(ggchord_grid_cell_key(data), keys)
    fields <- c("seq_id", "pos", "letter", "alphabet", "strand", "alignment_id",
      "seq_unit", "source_scope", "source_length", "source_circular")
    matches <- function(field) isTRUE(all.equal(data[[field]], cells[[field]][at],
      tolerance = 0, check.attributes = FALSE))
    if (anyNA(at) || !all(vapply(fields, matches, logical(1))))
      ggchord_stop(caller, ": cells conflict with the declared grid domain")
    data
  }
  plot$layers <- lapply(plot$layers, function(layer) {
    if (!identical(layer$ggchord_character_space, "alignment") || isTRUE(layer$grid_consensus))
      return(layer)
    if (is_waiver(layer$data)) return(layer)
    d <- check_cells(layer$layer_data(cells), "geom_grid()")
    ggchord_grid_materialized_layer(layer, d)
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
    data <- layer$layer_data(cells)
    if (!is.data.frame(data)) ggchord_stop("Grid summaries require a prepared table")
    if (!consensus && ggchord_logo_frequency_table(data)) {
      if (any(!data$column %in% cells$column) || any(!data$alphabet %in% cells$alphabet) ||
          any(!data[["alignment_id"]] %in% cells[["alignment_id"]]))
        ggchord_stop("geom_logo(): frequency table conflicts with the declared grid domain")
    } else if (!is_waiver(layer$data)) {
      data <- check_cells(data, if (consensus) "geom_consensus()" else "geom_logo()")
    }
    data <- if (consensus) ggchord_grid_consensus_data(data) else
      ggchord_grid_logo_data(data, layer$grid_logo$method, layer$grid_logo$correction)
    ggchord_grid_materialized_layer(layer, data)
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
  ggchord_prepare_grid_connections(plot, domain)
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
  space$row_gap <- rep(domain$layout$row_gap, length(domain$rows))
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

ggchord_grid_feature <- function(layer, plot, frame, metric) {
  params <- layer$ggchord_params
  site <- layer$ggchord_type == "restriction_site"
  cells <- plot$ggchord_alignment
  input <- ggchord_resolve_layer_input(layer, cells)
  caller <- "geom_feature() in coord_grid()"
  field <- params$space %||% "auto"
  if (field == "auto") field <- "source"
  if (!identical(params$feature_position$strategy %||% "identity", "identity") ||
      !is.null(params$source_stat))
    ggchord_stop(caller, ": use identity Stat and Position")
  if (site && identical(params$annotation_location, "cut"))
    ggchord_stop(caller, ": cuts require a continuous sequence coordinate")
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
    shape_spec <- rep_len(shape, NROW(input))[index]
    profile <- ggchord_parse_feature_shape(shape_spec)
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
        if (profile$name == "cut") ggchord_stop(caller, ": cuts require a continuous sequence coordinate")
        marks <- ggchord_anchor_mark(profile, "site", part$x[1L], c(NA_real_, NA_real_),
          widths[[as.character(row$seq_id)]])
        for (mark in marks)
          add(mark$pos, center + mark$normal * metric[2L], mark$component, mark$part, size = mark$width)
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
  plot$layers <- lapply(plot$layers, function(layer) {
    type <- layer$ggchord_type %||% ""
    if (type == "seq") return(ggplot2::geom_blank(data = data.frame(), inherit.aes = FALSE))
    if (type == "track") return(layer)
    if (type %in% c("gene_poly", "restriction_site"))
      return(ggchord_grid_feature(layer, plot, frame, metric))
    if (!is.null(layer$ggchord_params$grid_arc_space))
      return(ggchord_grid_link_arcs(layer, plot, frame, metric))
    if (type == "link") return(ggchord_project_grid_link(layer, plot, frame))
    if (type == "ribbon") return(ggchord_project_grid_ribbon(layer, plot, frame, metric))
    if (nzchar(type) || identical(layer$ggchord_character_space, "backbone"))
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
      return(ggchord_grid_materialized_layer(layer, data))
    }
    if (all(c("row_id", "column") %in% names(data))) {
      summary <- NULL
      if (isTRUE(layer$grid_consensus)) {
        consensus_index <<- consensus_index + 1L
        summary <- frame$consensus[consensus_index]
      }
      data <- ggchord_grid_cells(data, frame, summary)
      return(ggchord_grid_materialized_layer(layer, data,
        mapping = ggchord_alignment_mappings(layer$mapping)))
    }
    layer
  })
  if (length(plot$ggchord$track_entries)) {
    plot <- ggchord_project_grid_tracks(plot, frame, metric, space)
  }
  if (length(plot$ggchord$scoped_scales))
    plot <- ggchord_apply_scoped_scales(plot, ggchord_drawing_scopes(plot))
  plot$layers <- c(plot$layers, list(ggplot2::geom_blank(
    data = data.frame(x = frame$x, y = frame$y), mapping = aes(x = x, y = y), inherit.aes = FALSE)))
  plot <- ggchord_grid_axes(plot, frame, metric)
  class(plot) <- setdiff(class(plot), c("ggchord_grid_plot", "ggchord_alignment_plot"))
  ggplot_build(ggchord_frame_facets(plot))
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
  budget <- if (physical && dev.cur() != 1L) 6L else 1L
  residual <- NA_real_
  status <- if (physical) "estimated" else "not_required"
  for (i in seq_len(budget)) {
    built <- ggchord_grid_project(plot, space, unname(metric))
    if (!physical || dev.cur() == 1L) break
    context <- ggchord_panel_context(ggplot_gtable(built), built)
    if (!identical(context$status, "measured")) break
    updated <- unname(context$units_per_mm)
    residual <- max(abs(updated / metric - 1))
    status <- if (is.finite(residual) && residual < .001) "measured" else "nonconverged"
    if (status == "measured" || !is.finite(residual)) break
    metric <- updated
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
