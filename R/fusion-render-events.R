# One rendering ledger for ordinary, overlapping and decorated compositions.
ggchord_fusion_render_events <- function(render_events, connection_grobs, overlay_grobs, canvas, overlap_mode) {
  if (overlap_mode) {
    containers <- Filter(Negate(is.null), lapply(render_events, `[[`, "container_bounds"))
    clip_regions <- function(regions) lapply(regions, function(bounds)
      ggchord_fusion_clip_connections(connection_grobs, bounds, canvas))
    children <- clip_regions(ggchord_fusion_rect_subtract(c(0,canvas[1],0,canvas[2]), containers))
    for (i in seq_along(render_events)) {
      event <- render_events[[i]]
      children <- c(children, list(event$background))
      if (!is.null(event$bounds) && (!is.null(event$panel_id) || isTRUE(event$composition_background))) {
        later <- if (i < length(render_events)) Filter(Negate(is.null),
          lapply(render_events[seq.int(i+1L,length(render_events))], `[[`, "container_bounds")) else list()
        # Connections are composition geometry and must cross a child's
        # ordinary margins to reach the neighbouring canvas. Native child
        # geoms keep their own panel clip; later containers still cover them.
        paint_bounds <- if (isTRUE(event$composition_background)) event$bounds else
          event$container_bounds %||% event$bounds
        children <- c(children, clip_regions(ggchord_fusion_rect_subtract(paint_bounds, later)))
      }
      children <- c(children, list(event$foreground),
        unname(overlay_grobs[names(overlay_grobs) == event$panel_id]))
    }
  } else children <- c(lapply(render_events, `[[`, "background"), connection_grobs,
    lapply(render_events, ggchord_fusion_grid_foreground), unname(overlay_grobs))
  grob <- do.call(grobTree, c(unname(children), list(vp = viewport(xscale=c(0,1),yscale=c(0,1)))))
  grob
}

# Keep endpoint traces local to the leaf that owns their Grid front. Parent
# connections precede already registered nested ones, as in the main ledger.
ggchord_fusion_grid_lines <- function(events, traces) {
  for (i in seq_along(events)) {
    e <- events[[i]]
    if (is.null(e$panel_id) || is.null(traces[[e$panel_id]])) next
    local <- lapply(traces[[e$panel_id]], function(trace) {
      offset <- e$bounds[c(1L, 3L)]
      trace$grob$x <- trace$grob$x - unit(offset[1L], "mm")
      trace$grob$y <- trace$grob$y - unit(offset[2L], "mm")
      trace$edge <- trace$edge - offset
      trace
    })
    events[[i]]$grid_lines <- c(local, e$grid_lines)
  }
  events
}

# Keep the stored event untouched so an overlapping parent can apply its
# explicit occlusion policy to the original layers, including nested ones.
ggchord_fusion_grid_foreground <- function(event) {
  if (!length(event$grid_lines)) return(event$foreground)
  attach_bridges <- function(g) {
    if (inherits(g, "ggchord_residue_grob") && !isTRUE(g$consensus)) {
      g$grid_bridges <- event$grid_lines
    } else if (!is.null(g$grobs)) {
      g$grobs <- lapply(g$grobs, attach_bridges)
    } else if (length(g$children)) {
      g$children <- do.call(gList, lapply(g$children, attach_bridges))
    }
    g
  }
  attach_bridges(event$foreground)
}

# Restore only the parts of the original stroke erased by opaque tiles.
# The facing edge clips the source side; the original line's arrow, dash
# phase and width are retained. Coalesce neighbouring tiles on each row
# rather than replaying a long curve separately for every character.
ggchord_grid_tile_bridges <- function(traces, tiles, panel, text, fit) {
  fill <- tiles$gp$fill
  if (!is.character(fill)) return(nullGrob())
  opaque <- !is.na(fill) & col2rgb(fill, alpha = TRUE)[4L, ] == 255L
  # Keep only registered display rows that own an endpoint. Wrapped rows
  # can share a source ID, so the physical instance matters here.
  rows <- vapply(traces, function(trace) as.numeric(trace$row), numeric(1))
  opaque <- opaque & as.numeric(text$y) %in% rows
  if (!any(opaque)) return(nullGrob())
  x <- as.numeric(tiles$x) * panel[1L]
  y <- as.numeric(tiles$y) * panel[2L]
  w <- as.numeric(tiles$width) * panel[1L] / 2
  h <- as.numeric(tiles$height) * panel[2L] / 2
  # A very thick native outline can leave no safe ink-free text box.
  # Never conceal that outline with the glyph substrate.
  at <- which(opaque & fit)
  box <- matrix(0, nrow = length(fit), ncol = 2L)
  if (length(at)) {
    size <- ggchord_residue_glyph_metrics(text[at, , drop = FALSE])
    pen <- ifelse(is.na(tiles$gp$col[at]), 0, tiles$gp$lwd[at] * 25.4 / 96)
    box[at, 1L] <- pmin(size[, 1L] * 1.15, 2 * w[at] - pen - .1)
    box[at, 2L] <- pmin(size[, 2L] * 1.3, 2 * h[at] - pen - .1)
    opaque[at] <- box[at, 1L] > size[, 1L] & box[at, 2L] > size[, 2L]
  }
  cells <- which(opaque)
  if (!length(cells)) return(nullGrob())
  cells <- cells[order(y[cells], x[cells])]
  left <- x[cells] - w[cells]
  right <- x[cells] + w[cells]
  contiguous <- abs(diff(y[cells])) < 1e-7 & abs(diff(h[cells])) < 1e-7 &
    abs(tail(left, -1L) - head(right, -1L)) < 1e-7
  first <- cells[c(TRUE, !contiguous)]
  last <- cells[c(!contiguous, TRUE)]
  pieces <- lapply(traces, function(trace) {
    g <- trace$grob
    if (is.na(g$gp$col) || col2rgb(g$gp$col, alpha = TRUE)[4L] == 0 ||
        g$gp$lty %in% c("blank", 0)) return(NULL)
    pad <- g$gp$lwd * 25.4 / 192
    bx <- range(convertWidth(g$x, "mm", valueOnly = TRUE)) + c(-pad, pad)
    by <- range(convertHeight(g$y, "mm", valueOnly = TRUE)) + c(-pad, pad)
    bx[if (trace$direction > 0) 1L else 2L] <- trace$edge[1L]
    own <- as.numeric(text$y[first]) == trace$row &
      abs(y[first] - trace$edge[2L]) < 1e-6 & abs(h[first] - trace$half) < 1e-6
    xmin <- pmax(x[first] - w[first], bx[1L], 0)
    xmax <- pmin(x[last] + w[last], bx[2L], panel[1L])
    ymin <- pmax(y[first] - h[first], by[1L], 0)
    ymax <- pmin(y[first] + h[first], by[2L], panel[2L])
    at <- which(own & xmax - xmin > 1e-7 & ymax - ymin > 1e-7)
    lapply(at, function(i) ggchord_fusion_clip_connections(list(g),
      c(xmin[i], xmax[i], ymin[i], ymax[i]), panel))
  })
  parts <- do.call(c, pieces)
  if (!length(parts)) return(nullGrob())
  # Keep native text readable. Reinstate its own fully opaque substrate
  # only inside each fitted glyph's measured clear box, before the text.
  at <- which(fit & opaque)
  if (length(at)) {
    parts[[length(parts) + 1L]] <- rectGrob(x = x[at], y = y[at],
      width = box[at, 1L], height = box[at, 2L], default.units = "mm",
      gp = gpar(col = NA, fill = fill[at]))
  }
  do.call(grobTree, parts)
}
