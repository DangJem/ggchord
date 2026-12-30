#' Project matching positions and alignment intervals onto two reference axes
#'
#' Draw observed position pairs with [geom_dotplot_point()] and reported
#' local alignments with [geom_dotplot_segment()]. The layers share axes.
#'
#' @param ratio Positive ratio of y to x units on the device, or NULL.
#' @param xlim,ylim Optional increasing pairs of view limits.
#' @param expand Whether to expand automatic view limits.
#' @param clip Panel clipping, `"on"` or `"off"`.
#' @param fit Fit geometry, include labels, or require manual limits.
#' @return A coordinate system for a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_dotplot_segment(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, colour = identity_pct),
#'     data = links
#'   ) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(ratio = 1)
coord_dotplot <- function(ratio = 1, xlim = NULL, ylim = NULL,
    expand = FALSE, clip = "on", fit = "geometry") {

  ggchord_check_argument_names(sys.call(), sys.function())
  settings <- ggchord_coord_settings(ratio, xlim, ylim, expand, clip, fit)
  ggproto("CoordDotplot", ggplot2::CoordCartesian, !!!settings, ggchord_dotplot = TRUE)
}

ggchord_dotplot_axis <- function(seqs, ids, orientation, gap, axis) {
  if (!is.character(ids) || !length(ids) || anyNA(ids) || anyDuplicated(ids) ||
      any(!ids %in% seqs$seq_id))
    ggchord_stop("coord_dotplot(): ", axis, "_seqs must be unique known accessions")
  orientation <- ggchord_layout_values(orientation, ids, field = paste0(axis, "_orientation"), default = 1)
  gap <- ggchord_layout_values(gap, ids, field = paste0(axis, "_gap"), default = 0)
  if (any(!orientation %in% c(-1, 1))) ggchord_stop("Dotplot orientation must be 1 or -1")
  idx <- match(ids, seqs$seq_id)
  lens <- seqs$length[idx]
  unit <- ggchord_sequence_unit(seqs[idx, , drop = FALSE], paste("Dotplot", axis, "axis"))
  is_cont <- ggchord_is_continuous_unit(unit)
  # Position 1 is a point for discrete sequences; continuous domains start at 0.
  # Offsets use length + gap, preserving one source unit between positions.
  offset <- c(0, head(cumsum(lens + gap), -1L))
  data.frame(axis = axis, seq_id = ids, length = lens,
    offset = offset, orientation = orientation,
    min = offset + if (is_cont) 0 else 1, max = offset + lens, seq_unit = unit,
    source_seq_id = if (".source_seq_id" %in% names(seqs)) seqs$.source_seq_id[idx] else ids,
    source_origin = if (".source_origin" %in% names(seqs)) seqs$.source_origin[idx] else if (is_cont) 0 else 1,
    stringsAsFactors = FALSE)
}

ggchord_dotplot_project <- function(frame, seq_id, position, inverse = FALSE, edge = FALSE) {
  idx <- match(seq_id, frame$seq_id)
  if (anyNA(idx)) ggchord_stop("Dotplot projection: accession is not on this axis")
  offset <- frame$offset[idx]; len <- frame$length[idx]; dir <- frame$orientation[idx]
  is_cont <- ggchord_is_continuous_unit(frame$seq_unit[idx])
  if (inverse) {
    local <- position - offset
    if (is_cont) {
      result <- ifelse(dir == 1, local, len - local)
      result[local < 0 | local > len] <- NA_real_
    } else {
      result <- ifelse(dir == 1, local, len + 1 - local)
      result[local < 1 | local > len] <- NA_real_
    }
  } else {
    if (is_cont) {
      if (any(!is.finite(position)) || any(position < 0 | position > len))
        ggchord_stop("Dotplot projection: positions must be within sequence length")
      result <- offset + ifelse(dir == 1, position, len - position)
    } else {
      margin <- if (edge) .5 else 0
      if (any(!is.finite(position)) || any(position < 1-margin | position > len+margin))
        ggchord_stop("Dotplot projection: positions must be within sequence length")
      result <- offset + ifelse(dir == 1, position, len + 1 - position)
    }
  }
  unname(result)
}

ggchord_is_dotplot_layer <- function(layer) {
  identical(layer$ggchord_type, "alignment") ||
    identical(layer$ggchord_type, "ribbon") ||
    identical(layer$ggchord_type, "link")
}

ggchord_dotplot_is_point <- function(layer) {
  identical(layer$ggchord_type, "link") ||
    identical(layer$ggchord_params$dotplot_mark, "point")
}

ggchord_dotplot_is_rect <- function(layer) {
  identical(layer$ggchord_params$dotplot_mark, "rect")
}

ggchord_dotplot_geometry <- function(plot, for_drawing = FALSE) {
  ggchord_validate_coord_contract(plot)
  keys <- ggchord_facet_vars(plot)
  seqs <- plot$ggchord$data$seq_data
  seq_is_cont <- !is.null(seqs$seq_unit) & as.character(seqs$seq_unit %||% "bp") %in% ggchord_continuous_units
  bad_len <- ifelse(seq_is_cont, seqs$length <= 0, seqs$length < 1)
  if (anyNA(seqs$seq_id) || anyDuplicated(seqs$seq_id) || !is.numeric(seqs$length) ||
      any(!is.finite(seqs$length)) || any(bad_len))
    ggchord_stop("coord_dotplot(): sequence accessions must be unique with positive finite lengths")
  units <- setNames(seqs$seq_unit, seqs$seq_id)
  inputs <- list()
  for (layer in plot$layers) {
    if (is.null(layer$ggchord_type) || identical(layer$ggchord_type, "seq_group_label")) next
    if (identical(layer$ggchord_type, "seq")) {
      seq_shape <- layer$ggchord_params$seq_profile$name %||% "auto"
      if (seq_shape %in% c("auto", "none")) next
    }
    if (!ggchord_is_dotplot_layer(layer))
      ggchord_stop("coord_dotplot(): use geom_dotplot_point(), geom_dotplot_segment(), geom_link_line(), or geom_link_ribbon(); unsupported layer: ", layer$ggchord_type)
    fallback <- ggchord_layer_fallback(layer, plot$ggchord$data)
    source <- ggchord_layer_source(layer, fallback)
    input <- ggchord_resolve_layer_input(layer, fallback, data = source)
    point <- ggchord_dotplot_is_point(layer)
    role <- if (point) "point_link" else "interval_link"
    fields <- ggchord_schema[[role]]$required
    if (is.null(input)) {
      input <- data.frame(seq_id = character(), seq_id2 = character())
      for (field in setdiff(fields, names(input))) input[[field]] <- numeric()
    }
    caller <- ggchord_layer_input_context(layer)
    ggchord_require_columns(input, fields, caller)
    ggchord_validate_layer_table(input[fields], role, seqs, caller)
    if (length(keys)) {
      ggchord_check_panel_layout(layer)
      for (key in intersect(keys, names(source))) if (!identical(as.character(input[[key]]), as.character(source[[key]])))
        ggchord_stop(caller, ": prepare canonical ", key, " values before faceting")
    }
    for (side in c("q", "s")) {
      ids <- as.character(input[[ggchord_endpoint_field(side, "seq_id")]])
      unit <- input[[ggchord_endpoint_field(side, "seq_unit")]] %||% input$seq_unit
      bad_unit <- !is.na(unit) & unit != units[ids]
      if (any(bad_unit)) ggchord_stop(caller, ": ", side, " endpoint sequence unit disagrees with the reference",
        ggchord_input_rows(bad_unit))
    }
    inputs[[layer$ggchord_layer_id]] <- list(alignment = input)
    if (for_drawing) inputs[[layer$ggchord_layer_id]]$source <- source
  }
  config <- plot$ggchord$dotplot_layout %||% layout_dotplot()
  facet <- if (length(keys)) {
    frames <- lapply(inputs, `[[`, "alignment")
    native <- Filter(function(l) is.null(l$ggchord_type), plot$layers)
    frames <- c(frames, lapply(native, function(l) l$layer_data(plot$data)))
    ggchord_facet_panels(plot, frames)
  }
  panels <- facet$panels
  free <- plot$facet$params$free
  count <- if (is.null(panels)) 1L else nrow(panels)
  membership <- if (!is.null(panels)) ggchord_facet_backbones(plot, panels, facet$params)
  build_axis <- function(axis) {
    ids <- config[[paste0(axis, "_order")]] %||% seqs$seq_id
    direction <- ggchord_layout_values(config[[paste0(axis, "_orientation")]], ids, field = "orientation", default = 1)
    gap <- ggchord_layout_values(config[[paste0(axis, "_gap")]], ids, field = "gap", default = 0)
    groups <- ggchord_resolve_groups(config[[paste0(axis, "_group_by")]], seqs,
      data.frame(instance_id = seqs$seq_id, seq_id = seqs$seq_id), ids, direction)
    if (!is.null(groups)) {
      ids <- groups$key
      direction <- setNames(groups$orientation, ids)
      gap <- ggchord_group_boundary_gap(gap[ids], groups$seq_group_id,
        config[[paste0(axis, "_group_gap")]])
    }
    frame <- ggchord_dotplot_axis(seqs, ids, direction, gap, axis)
    if (!is.null(groups)) frame$seq_group_id <- groups$seq_group_id
    if (!isTRUE(free[[axis]])) return(rep(list(frame), count))
    key <- paste0("SCALE_", toupper(axis))
    scales <- panels[[key]]
    frames <- lapply(unique(scales), function(group) {
      selected <- unique(unlist(lapply(membership[scales == group], `[[`, "displayed")))
      local <- frame[frame$seq_id %in% selected, , drop = FALSE]
      if (!nrow(local)) ggchord_stop("No complete reference for free Dotplot ", axis, " axis")
      ggchord_dotplot_axis(seqs, local$seq_id, setNames(local$orientation, local$seq_id),
        gap[local$seq_id], axis)
    })
    frames[match(scales, unique(scales))]
  }
  x <- build_axis("x")
  y <- build_axis("y")
  alignment_layers <- setNames(Filter(ggchord_is_dotplot_layer, plot$layers), names(inputs))
  geometries <- list(); reports <- list()
  for (id in names(inputs)) {
    input <- inputs[[id]]$alignment
    caller <- ggchord_layer_input_context(alignment_layers[[id]])
    point <- ggchord_dotplot_is_point(alignment_layers[[id]])
    rect <- ggchord_dotplot_is_rect(alignment_layers[[id]])
    if (!point && !rect) {
      aggregated <- ggchord_link_is_summary(input)
      if (any(aggregated)) ggchord_stop(caller, ": aggregated intervals are not HSPs",
        ggchord_input_rows(aggregated))
      direction <- ggchord_reference_direction(input, caller)
      if (anyNA(direction)) ggchord_stop(caller, ": missing HSP direction",
        ggchord_input_rows(is.na(direction)))
    }
    if (is.null(panels)) {
      members <- data.frame(.ggchord_row = seq_len(nrow(input)), PANEL = rep(1L, nrow(input)))
    } else {
      rows <- input[intersect(keys, names(input))]
      rows$.ggchord_row <- seq_len(nrow(input))
      attr(rows, "layout") <- alignment_layers[[id]]$layout
      members <- plot$facet$map_data(rows, panels, facet$params)
    }
    drawn <- vector("list", count); skipped <- vector("list", count)
    for (i in seq_len(count)) {
      rows <- members$.ggchord_row[as.integer(members$PANEL) == i]
      d <- input[rows, , drop = FALSE]
      keep <- d$seq_id %in% x[[i]]$seq_id & d$seq_id2 %in% y[[i]]$seq_id
      skipped[[i]] <- data.frame(layer_id = rep(id, length(rows)), source_row = rows,
        PANEL = rep(i, length(rows)), retained = keep,
        reason = ifelse(keep, "retained", "outside_axis_selection"))
      d <- d[keep, , drop = FALSE]
      p <- alignment_layers[[id]]$ggchord_params
      loc1 <- p$location_type %||% p$route$location_type
      loc2 <- p$location_type2 %||% p$route$location_type2
      project <- function(axis, ids, cell, type) {
        if (ggchord_is_continuous_unit(axis$seq_unit)) {
          ggchord_dotplot_project(axis, ids, cell, edge = FALSE)
        } else {
          ggchord_dotplot_project(axis, ids, ggchord_cell_edge(cell, type) + .5, edge = TRUE)
        }
      }
      if (point) {
        d$x <- project(x[[i]], d$seq_id, d$pos, loc1)
        d$y <- project(y[[i]], d$seq_id2, d$pos2, loc2)
      } else if (rect) {
        x1 <- project(x[[i]], d$seq_id, d$start, loc1[1L])
        x2 <- project(x[[i]], d$seq_id, d$end, loc1[2L])
        y1 <- project(y[[i]], d$seq_id2, d$start2, loc2[1L])
        y2 <- project(y[[i]], d$seq_id2, d$end2, loc2[2L])
        d$xmin <- pmin(x1, x2); d$xmax <- pmax(x1, x2)
        d$ymin <- pmin(y1, y2); d$ymax <- pmax(y1, y2)
      } else {
        slope <- direction[rows[keep]]
        q <- loc1; s <- loc2
        d$x <- project(x[[i]], d$seq_id, d$start, q[1L])
        d$xend <- project(x[[i]], d$seq_id, d$end, q[2L])
        d$y <- project(y[[i]], d$seq_id2, ifelse(slope > 0, d$start2, d$end2),
          ifelse(slope > 0, s[1L], s[2L]))
        d$yend <- project(y[[i]], d$seq_id2, ifelse(slope > 0, d$end2, d$start2),
          ifelse(slope > 0, s[2L], s[1L]))
      }
      d$source_row <- rows[keep]; d$layer_id <- rep(id, nrow(d))
      d$component <- rep(if (point) "point" else if (rect) "rect" else "alignment", nrow(d))
      d$PANEL <- rep(i, nrow(d))
      drawn[[i]] <- d
    }
    geometries[[id]] <- do.call(rbind, drawn)
    reports[[id]] <- do.call(rbind, skipped)
  }
  report <- ggchord_rbind_fill(reports) %||% data.frame()
  axis_panels <- lapply(seq_len(count), function(i) {
    out <- rbind(x[[i]], y[[i]])
    out$PANEL <- i
    out
  })
  axis <- if (any(unlist(free))) do.call(rbind, axis_panels) else {
    out <- axis_panels[[1L]]
    out$PANEL <- NULL
    out
  }
  list(dotplot = TRUE, axis_layout = axis, alignment = geometries,
    layer_inputs = inputs, connection_report = report, facet_layout = facet$panels,
    seq_unit = if (length(unique(axis$seq_unit)) == 1L) axis$seq_unit[1L] else NA_character_,
    seqs = as.character(seqs$seq_id),
    axis_panels = axis_panels, free_axes = free,
    xlim = c(min(vapply(x, function(d) min(d$min), numeric(1))),
             max(vapply(x, function(d) max(d$max), numeric(1)))),
    ylim = c(min(vapply(y, function(d) min(d$min), numeric(1))),
             max(vapply(y, function(d) max(d$max), numeric(1)))),
    rotation = 0, ratio = plot$coordinates$ratio)
}

ggchord_prepare_dotplot <- function(plot) {
  plot <- ggchord_prepare_position_scales(ggchord_register_layers(plot))
  plot$scales <- plot$scales$clone()
  layout <- ggchord_dotplot_geometry(plot, for_drawing = TRUE)
  group_sides <- character()
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (is.null(layer$ggchord_type)) next
    if (identical(layer$ggchord_type, "seq")) {
      plot$layers[[i]] <- ggplot2::geom_blank(data = data.frame(), inherit.aes = FALSE)
      next
    }
    if (identical(layer$ggchord_type, "seq_group_label")) {
      geometry <- ggchord_axis_group_labels(layer, layout$axis_layout, layout)
      group_sides <- unique(c(group_sides, attr(geometry, "ggchord_dotplot_group_sides")))
      plot$layers[[i]] <- reconstruct_layer(layer, geometry, ggchord_effective_mapping(layer))
      layout$layer_geometry[[layer$ggchord_layer_id]] <- list(seq_group_label = geometry)
      next
    }
    layer <- ggchord_resolve_style_defaults(layer, plot$mapping)
    layer <- ggchord_bind_visual_mapping(layer, plot)
    inputs <- layout$layer_inputs[[layer$ggchord_layer_id]]
    layout$layer_inputs[[layer$ggchord_layer_id]]$source <- NULL
    layer$ggchord_resolved_input <- inputs$alignment
    geometry <- layout$alignment[[layer$ggchord_layer_id]]
    drawing <- inputs$alignment[geometry$source_row, , drop = FALSE]
    if (is.null(layer$ggchord_params$source_stat) &&
        identical(NROW(inputs$source), NROW(inputs$alignment))) {
      restore <- names(inputs$source)
      drawing[restore] <- inputs$source[geometry$source_row, restore, drop = FALSE]
    }
    mapping <- ggchord_effective_mapping(layer)
    is_point <- ggchord_dotplot_is_point(layer)
    is_rect <- ggchord_dotplot_is_rect(layer)
    if (identical(layer$ggchord_type, "ribbon")) {
      layer$geom <- GeomAlignmentSegment
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      has_colour <- "colour" %in% c(names(mapping), names(layer$aes_params)) &&
        !identical(layer$aes_params$colour, NA)
      has_fill <- "fill" %in% c(names(mapping), names(layer$aes_params)) &&
        !identical(layer$aes_params$fill, NA)
      if (!has_colour && has_fill) layer$aes_params$colour <- NA
      mapping$group <- NULL
    } else if (identical(layer$ggchord_type, "link")) {
      layer$geom <- ggplot2::GeomPoint
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      layer$aes_params <- layer$aes_params[intersect(names(layer$aes_params),
        layer$geom$aesthetics())]
      mapping$group <- NULL
    }
    # Keep user columns (including x, y or source_row) visible to visual
    # mappings. Only the geom's position aesthetics use projected data.
    axes <- if (is_point) c("x", "y") else if (is_rect) c("xmin", "xmax", "ymin", "ymax") else c("x", "y", "xend", "yend")
    for (axis in axes) {
      field <- tail(make.unique(c(names(drawing), paste0(".ggchord_", axis))), 1L)
      drawing[[field]] <- geometry[[axis]]
      mapping[[axis]] <- new_quosure(sym(field), emptyenv())
    }
    if (!is.null(layout$facet_layout)) drawing$.ggchord_panel <- geometry$PANEL
    plot$layers[[i]] <- reconstruct_layer(layer, drawing, mapping)
    if (!is.null(layout$facet_layout)) plot$layers[[i]]$layout <- NULL
  }
  plot <- ggchord_add_link_scales(plot)
  for (axis in c("x", "y")) {
    axis_data <- layout$axis_panels[[1L]]
    frame <- axis_data[axis_data$axis == axis, , drop = FALSE]
    unit <- frame$seq_unit[1L]
    if (plot$scales$has_scale(axis)) {
      # Native scales still need a public fallback for the projected x/y fields.
      # Leave explicitly named scales, labs() and intentionally blank titles alone.
      if (is_waiver(plot$scales$get_scales(axis)$name) && !axis %in% names(plot$labels)) {
        role <- if (axis == "x") "Query" else "Subject"
        what <- if (nrow(frame) == 1L && !isTRUE(layout$free_axes[[axis]]))
          paste0(": ", frame$seq_id) else " position"
        plot$labels[[axis]] <- paste0(role, what, " (", unit, ")")
      }
      next
    }
    if (isTRUE(layout$free_axes[[axis]])) {
      scale <- if (axis == "x") scale_x_continuous else scale_y_continuous
      name <- paste0(if (axis == "x") "Query position" else "Subject position", " (", unit, ")")
      plot$scales$add(scale(name = name))
      next
    }
    breaks <- labels <- vector("list", nrow(frame))
    total_span <- max(frame$max) - min(frame$min)
    is_cont_axis <- ggchord_is_continuous_unit(unit)
    axis_origin <- if (is_cont_axis) 0 else 1
    for (i in seq_len(nrow(frame))) {
      extent <- c(axis_origin, frame$length[i])
      if (nrow(frame) > 1L) {
        pos <- pretty(extent, n = 2)
        min_edge <- max(0.28 * frame$length[i], 0.08 * total_span)
        interior <- pos[pos >= extent[1L] + min_edge & pos <= extent[2L] - min_edge]
        if (length(interior) > 1L) {
          mid <- mean(extent)
          interior <- interior[which.min(abs(interior - mid))]
        }
        pos <- sort(unique(c(extent, interior)))
      } else {
        pos <- pretty(extent, n = 3)
        pos <- sort(unique(c(extent, pos[pos >= extent[1L] & pos <= extent[2L]])))
      }
      breaks[[i]] <- ggchord_dotplot_project(frame, rep(frame$seq_id[i], length(pos)), pos)
      pos_fmt <- if (is_cont_axis) round(pos, 1) else pos
      labels[[i]] <- format(pos_fmt, trim = TRUE, scientific = FALSE,
        big.mark = if (nrow(frame) > 1L && !is_cont_axis) "," else "")
    }
    scale <- if (axis == "x") scale_x_continuous else scale_y_continuous
    # Blank expansion geometry trains complete axis extents without censoring
    # additional ordinary annotation layers or changing the source HSP data.
    len_fmt <- if (is_cont_axis) format(round(frame$length, 1), trim = TRUE, scientific = FALSE) else
      format(frame$length, trim = TRUE, scientific = FALSE, big.mark = ",")
    unit_suffix <- if (identical(unit, "continuous")) "" else paste0(" ", unit)
    segment_labels <- paste0(frame$seq_id, "\n", axis_origin, "-", len_fmt, unit_suffix)
    centers <- (frame$min + frame$max) / 2
    if (nrow(frame) > 1L) {
      # Sequence identity is a separate tier from local numeric positions.
      # The secondary axis is an identity transform, never a new coordinate domain.
      header <- ggplot2::dup_axis(name = NULL, breaks = centers, labels = segment_labels,
        guide = guide_axis(check.overlap = FALSE))
      if (axis == "x") {
        plot$scales$add(scale(name = paste0("Query position (", unit, ")"),
          breaks = unlist(breaks), labels = unlist(labels), sec.axis = header,
          guide = guide_axis(check.overlap = TRUE, n.dodge = 2)))
      } else {
        local <- ggplot2::dup_axis(name = paste0("Subject position (", unit, ")"),
          breaks = unlist(breaks), labels = unlist(labels), guide = guide_axis(check.overlap = TRUE))
        plot$scales$add(scale(name = "Subject sequence", breaks = centers,
          labels = segment_labels, sec.axis = local,
          guide = guide_axis(check.overlap = FALSE)))
      }
    } else {
      plot$scales$add(scale(name = paste0(if (axis == "x") "Query" else "Subject",
        ": ", frame$seq_id, " (", unit, ")"),
        breaks = unlist(breaks), labels = unlist(labels),
        guide = guide_axis(check.overlap = TRUE)))
    }
  }
  blank <- do.call(rbind, lapply(layout$axis_panels, function(frame) {
    data.frame(x = c(min(frame$min[frame$axis == "x"]), max(frame$max[frame$axis == "x"])),
      y = c(min(frame$min[frame$axis == "y"]), max(frame$max[frame$axis == "y"])),
      .ggchord_panel = frame$PANEL[1L])
  }))
  plot$layers[[length(plot$layers) + 1L]] <- ggplot2::geom_blank(
    data = blank, aes(x, y), inherit.aes = FALSE)
  if (!is.null(layout$facet_layout))
    plot$facet <- ggchord_precomputed_facet(plot$facet, layout$facet_layout)
  frame <- layout$axis_panels[[1L]]
  xf <- frame[frame$axis == "x", , drop = FALSE]
  yf <- frame[frame$axis == "y", , drop = FALSE]
  if (!any(unlist(layout$free_axes)) && (nrow(xf) > 1L || nrow(yf) > 1L)) {
    cells <- expand.grid(query = seq_len(nrow(xf)), subject = seq_len(nrow(yf)))
    cells$xmin <- xf$min[cells$query]; cells$xmax <- xf$max[cells$query]
    cells$ymin <- yf$min[cells$subject]; cells$ymax <- yf$max[cells$subject]
    # White gaps represent display spacing only. Each rectangle is the actual
    # query/subject extent, so short sequences retain proportionally smaller cells.
    cells$background <- ifelse((cells$query + cells$subject) %% 2 == 0, "#F0F6F3", "#FFFFFF")
    layer <- ggplot2::geom_rect(data = cells,
      aes(xmin = !!sym("xmin"), xmax = !!sym("xmax"),
          ymin = !!sym("ymin"), ymax = !!sym("ymax"),
          fill = I(!!sym("background"))),
      inherit.aes = FALSE, show.legend = FALSE,
      colour = "#A9BBB4", linewidth = .35)
    plot$layers <- c(list(layer), plot$layers)
  }
  if (length(group_sides) && !any(unlist(layout$free_axes))) {
    # Pin panel limits to the matrix extent so outside group brackets never
    # expand the panel box and create empty strips along the outer edges.
    if (is.null(plot$coordinates$limits$x)) plot$coordinates$limits$x <- layout$xlim
    if (is.null(plot$coordinates$limits$y)) plot$coordinates$limits$y <- layout$ylim
    plot$coordinates$clip <- "off"
  }
  base <- ggplot2::theme_gray()
  axes <- base[grepl("^axis\\.", names(base))]
  plot$theme <- plot$theme + do.call(theme, axes) + theme(
    axis.line = ggchord_theme_element(plot, "ggchord.axis.line"),
    axis.text = ggchord_theme_element(plot, "ggchord.axis.text"),
    axis.ticks = ggchord_theme_element(plot, "ggchord.axis.ticks"))
  if ("top" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.text.x.top = element_text(margin = margin(t = 9, b = 2, unit = "mm")))
  if ("right" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.y.right = element_text(margin = margin(l = 2, r = 11, unit = "mm")))
  if ("bottom" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.x.bottom = element_text(margin = margin(t = 2, b = 9, unit = "mm")))
  if ("left" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.y.left = element_text(margin = margin(l = 9, r = 2, unit = "mm")))
  if (!is.null(plot$ggchord$native_theme)) plot$theme <- plot$theme + plot$ggchord$native_theme
  ggchord_cache_layout(plot, layout)
  plot
}

