# Protect static inner/axis text after the shared exterior queue has settled.
# Positions and real feature anchors are unchanged; only collided leader pieces
# can acquire a short deterministic polyline detour.
ggchord_annotation_text_obstacles <- function(registry, layout, include_axis = TRUE,
    scale = c(1, 1), endpoints_only = FALSE, include_outer = TRUE, painted = FALSE,
    clear_axis = FALSE) {
  all <- list()
  unit <- if (identical(scale, c(1, 1))) layout$text_units_per_inch %||% .35 else 1
  add <- function(text, owner) {
    if (!nrow(text)) return()
    keep <- !is.na(text$label) & nzchar(text$label)
    if (!include_outer && "annotation_side" %in% names(text))
      keep <- keep & !text$annotation_side %in% "outer"
    text <- text[keep, , drop = FALSE]
    if (!nrow(text)) return()
    prepared <- which(text$.label_renderer %in% "arc")
    if (length(prepared)) {
      glyphs <- lapply(prepared, function(i) {
        glyph <- text$.label_glyphs[[i]]
        if (!NROW(glyph)) return(NULL)
        rows <- text[rep(i, nrow(glyph)), , drop = FALSE]
        rows$x <- glyph$text_x; rows$y <- glyph$text_y
        rows$angle <- glyph$text_angle; rows$label <- glyph$text
        rows$hjust <- rows$vjust <- .5
        rows$.arc_units <- NA_real_
        rows
      })
      text <- ggchord_rbind_fill(c(list(text[-prepared, , drop = FALSE]), glyphs))
    }
    text$text <- text$label
    text$text_x <- text$x / scale[1L]; text$text_y <- text$y / scale[2L]
    text$text_angle <- text$angle %||% 0
    arc <- is.finite(text$.arc_units %||% rep(NA_real_, nrow(text)))
    arc_text <- ggchord_arc_text_layout(text[arc, , drop = FALSE],
      units_per_inch = unit, boxes_only = TRUE)
    boxes <- ggchord_rbind_fill(list(
      ggchord_text_boxes(text[!arc, , drop = FALSE], units_per_inch = unit, box_padding = 0),
      arc_text$boxes))
    rows <- c(which(!arc), which(arc)[arc_text$owners])
    boxes$owner <- owner
    boxes$source_row <- (text$source_row %||% rep(NA_integer_, nrow(text)))[rows]
    object <- if ('.arc_parent_group' %in% names(text)) as.character(text$.arc_parent_group) else
      if ('source_row' %in% names(text)) as.character(text$source_row) else as.character(seq_len(nrow(text)))
    boxes$text_object <- paste(owner, object[rows], sep = '/')
    all[[length(all)+1L]] <<- boxes
  }
  for (owner in names(registry)) {
    d <- registry[[owner]]$gene_label_repel
    if (is.data.frame(d) && nrow(d)) {
      keep <- d$.component %in% c('text', 'arc_text')
      if ('.draw_as_arc' %in% names(d)) keep <- keep &
        !(d$.component %in% 'text' & d$.draw_as_arc %in% TRUE)
      add(d[keep, , drop = FALSE], owner)
    }
    d <- registry[[owner]]$restriction_site
    if (is.data.frame(d) && nrow(d)) add(d[d$restriction_component %in% 'label', , drop = FALSE], owner)
    d <- registry[[owner]]$seq_center_label
    if (is.data.frame(d) && nrow(d)) add(d, owner)
    d <- registry[[owner]]$seq_label
    if (is.data.frame(d) && nrow(d)) add(d, owner)
    d <- registry[[owner]]$domain_label
    if (is.data.frame(d) && nrow(d)) {
      labels <- d[d$.component %in% "text", , drop = FALSE]
      if (painted && length(labels$.label_boxes)) {
        prepared <- which(lengths(labels$.label_boxes) > 0L)
        for (i in prepared) {
          box <- labels$.label_boxes[[i]]
          box <- box[which(is.finite(box$angle) & box$w > 0 & box$h > 0), , drop = FALSE]
          if (!nrow(box)) next
          edge <- if (labels$.label_renderer[i] %in% "box") .47 / 25.4 else 0
          box$ow <- box$w + 2 * edge
          box$oh <- box$h + 2 * edge
          dx <- (abs(cos(box$angle)) * box$ow + abs(sin(box$angle)) * box$oh) / 2
          dy <- (abs(sin(box$angle)) * box$ow + abs(cos(box$angle)) * box$oh) / 2
          box$xmin <- box$cx - dx; box$xmax <- box$cx + dx
          box$ymin <- box$cy - dy; box$ymax <- box$cy + dy
          box$owner <- owner
          box$source_row <- labels$source_row[i]
          box$text_object <- labels$request_id[i]
          all[[length(all) + 1L]] <- box
        }
        if (length(prepared)) labels <- labels[-prepared, , drop = FALSE]
      }
      add(labels, owner)
    }
  }
  if (include_axis) {
    axis_layout <- layout
    axis_layout$layer_geometry <- registry
    axis <- ggchord_axis_geometry(axis_layout, clear = clear_axis)
    keep <- axis$.component %in% 'text'
    if (endpoints_only) keep <- keep & ggchord_axis_endpoints(axis)
    if (any(keep)) add(axis[keep, , drop = FALSE], '.axis')
  }
  ggchord_rbind_fill(all) %||% data.frame()
}

ggchord_annotation_metric <- function(layout) {
  metric <- ggchord_render_context()$units_per_mm
  if (length(metric) != 2L || any(!is.finite(metric) | metric <= 0))
    metric <- rep((layout$text_units_per_inch %||% .35) / 25.4, 2L)
  setNames(metric, c("x", "y"))
}

# Solver routes have equal-length numeric coordinate columns. Keep the row
# names of named scalar coordinates, as data.frame() does for a single point.
ggchord_coordinate_frame <- function(columns) {
  n <- length(columns[[1L]])
  named <- lapply(columns, names)
  if (any(lengths(columns) != n) || any(vapply(columns, is.object, logical(1))))
    return(do.call(data.frame, columns))
  at <- which(lengths(named) > 0L)
  if (!length(at)) return(list2DF(columns))
  if (n != 1L || anyNA(named[[at[1L]]]) || !nzchar(named[[at[1L]]]))
    return(do.call(data.frame, columns))
  columns[at] <- lapply(columns[at], unname)
  structure(columns, row.names = named[[at[1L]]], class = "data.frame")
}

ggchord_annotation_segments <- function(data, scale = c(1, 1)) {
  if (!NROW(data)) return(data.frame())
  valid <- is.finite(data$x) & is.finite(data$y) &
    is.finite(data$xend) & is.finite(data$yend)
  ggchord_coordinate_frame(list(x0 = data$x[valid] / scale[1L], y0 = data$y[valid] / scale[2L],
    x1 = data$xend[valid] / scale[1L], y1 = data$yend[valid] / scale[2L]))
}

# A reference centreline is not a drawing. Work from registered paths,
# after layer selection, offsets, and double/band construction. Keep
# references and path groups separate: a jump is not a crossing.
ggchord_annotation_backbones <- function(plot, layout, scale) {
  paths <- bands <- list()
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "seq")) next
    owner <- layer$ggchord_layer_id
    d <- layout$layer_geometry[[owner]][["seq"]]
    if (!NROW(d)) next
    style <- layer$aes_params
    alpha_zero <- length(style$alpha) && all(style$alpha %in% 0)
    stroke <- !(length(style$colour) && all(is.na(style$colour))) &&
      !(length(style$linetype) && all(style$linetype %in% c(0, "blank")))
    fill <- !alpha_zero && !(length(style$fill) && all(is.na(style$fill)))
    for (at in split(seq_len(nrow(d)), d$group)) {
      if (length(at) < 2L) next
      band <- identical(d$.component[at[1L]], "band")
      # GeomPolygon applies alpha to the fill only; a band outline
      # can still be visible when an ordinary path would be invisible.
      if (if (band) !stroke && !fill else !stroke || alpha_zero) next
      id <- as.character(d$seq_id[at[1L]])
      # A trained zero-alpha or empty colour can remove a mapped path.
      if (isFALSE(ggchord_ink_visible(layer, id))) next
      x <- d$x[at]; y <- d$y[at]
      if (band) {
        if (fill) bands[[length(bands) + 1L]] <- data.frame(
          x = x / scale[1L], y = y / scale[2L], source_row = NA_integer_,
          .label_polygon_owner = paste0("backbone:", owner))
        x <- c(x, x[1L]); y <- c(y, y[1L])
      }
      segments <- data.frame(x0 = head(x, -1L), y0 = head(y, -1L),
        x1 = tail(x, -1L), y1 = tail(y, -1L))
      paths[[id]] <- rbind(paths[[id]], segments)
    }
  }
  lines <- lapply(paths, function(d) data.frame(
    x0 = d$x0 / scale[1L], y0 = d$y0 / scale[2L],
    x1 = d$x1 / scale[1L], y1 = d$y1 / scale[2L]))
  list(paths = paths, lines = lines, bands = bands)
}

ggchord_annotation_polygons <- function(registry, scale) {
  polygons <- list()
  for (owner in names(registry)) {
    d <- registry[[owner]]$gene_poly
    if (!NROW(d)) next
    d <- d[d$.component %in% "polygon", , drop = FALSE]
    if (!nrow(d)) next
    d$x <- d$x / scale[1L]; d$y <- d$y / scale[2L]
    d$.label_polygon_owner <- owner
    polygons <- c(polygons, unname(split(d, d$group)))
  }
  polygons
}

# Routing can break a leader into several segments. A crossing belongs to its
# source label, so preserve one line type through every bend.
ggchord_mark_leader_crossings <- function(registry, layout, paths) {
  text_boxes <- NULL
  metric <- ggchord_annotation_metric(layout) * 25.4
  for (id in names(registry)) {
    data <- registry[[id]]$domain_label
    if (!NROW(data)) next
    leaders <- which(data$.component %in% "leader")
    if (!length(leaders)) next
    starts <- split(leaders, data$source_row[leaders])
    for (at in starts) {
      path <- paths[[data$seq_id[at[1L]]]]
      line <- ggchord_annotation_segments(data[at, , drop = FALSE])
      if (NROW(path))
        data$.leader_crosses_backbone[at] <- ggchord_inner_leaders_cross(line, path)
      if (isTRUE(layout$circular)) {
        if (is.null(text_boxes)) text_boxes <- ggchord_annotation_text_obstacles(
          registry, layout, include_axis = FALSE, scale = metric, painted = TRUE)
        other <- !(text_boxes$owner %in% id & text_boxes$source_row %in% data$source_row[at[1L]])
        physical_line <- ggchord_annotation_segments(data[at, , drop = FALSE], metric)
        data$.leader_crosses_text[at] <- ggchord_inner_leader_hits(physical_line,
          text_boxes[other, , drop = FALSE])
      }
    }
    registry[[id]]$domain_label <- data
  }
  registry
}

# The exterior queue already provides direct or one-shoulder routes.
# Preserve those routes instead of turning collisions into multi-bend graph
# detours. Text positions and fixed source roots remain coordinate-owned.
ggchord_detour_annotation_leaders <- function(registry, layout) {
  if (!isTRUE(layout$circular)) return(registry)
  ggchord_measure_external_leader_crossings(registry)
}
