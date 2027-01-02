# Serialize plotmath labels for the geometry table while retaining their type.
ggchord_axis_label_text <- function(labels) {
  if (!is.expression(labels)) return(as.character(labels))
  vapply(as.list(labels), function(label) {
    if (is.atomic(label) && length(label) == 1L && is.na(label)) return(NA_character_)
    paste(deparse(label), collapse = " ")
  }, character(1))
}

# Sequence-axis lines, ticks and labels.
ggchord_layout_axis_step <- function(
    axis_breaks, axis_labels, axis_minor_breaks, axisGap, axisLabelOrientation, axisMaj, axisMajLen,
    axisMin, axisMinLen, circular, ends, labelOffset, labelSize, lens, nSeg, orientation, seq_refs,
    seqBackboneOuter, seqs, show_axis, starts, axis_text_style, domain_type = NULL) {
  # Step 5: generate axes (lines, ticks, labels)
  # ====================================================================
  axis_lines <- data.frame(x = numeric(0), y = numeric(0),
                            seq_id = character(0),
                            stringsAsFactors = FALSE)
  axis_ticks <- data.frame(x0 = numeric(0), y0 = numeric(0),
                           x1 = numeric(0), y1 = numeric(0),
                           label = character(0), label_x = numeric(0),
                           label_y = numeric(0), size = numeric(0),
                           label_angle = numeric(0),
                           label_angle_relative = logical(0),
                           label_along_axis = logical(0),
                           label_gap = numeric(0),
                           seq_id = character(0),
                           stringsAsFactors = FALSE)

  if (show_axis) {
    # The circular baseline attaches at the visible edge of the actual
    # stroke, including explicit sequence thickness and offset.
    radius <- function(id) {
      reference_radius <- seq_refs[[id]]$r0
      if (!isTRUE(circular)) return(reference_radius - axisGap[id])
      backbone <- axis_text_style$backbone
      edge <- if (isTRUE(axis_text_style$inward)) "inner" else "outer"
      unname(backbone[[edge]][match(id, backbone$seq_id)] %||% reference_radius) +
        if (edge == "inner") -abs(axisGap[id]) else abs(axisGap[id])
    }
    circular_xy <- function(angle, radius) {
      cbind(x = cos(angle) * radius, y = sin(angle) * radius)
    }
    axis_lines <- do.call(rbind, lapply(seqs, function(id) {
      backbone <- axis_text_style$backbone
      if (isTRUE(circular) && axisGap[id] == 0 &&
          isTRUE(backbone$rendered[match(id, backbone$seq_id)])) return(axis_lines)
      ref <- seq_refs[[id]]
      angles <- seq(starts[id], ends[id], length.out = nSeg)
      pts <- if (isTRUE(circular)) circular_xy(angles, radius(id)) else
        map_to_curve_many(angles, radius(id), ref)
      data.frame(x = pts[, 1], y = pts[, 2], seq_id = id, stringsAsFactors = FALSE)
    }))

    # Tick marks
    axis_ticks <- do.call(rbind, lapply(seqs, function(id) {
      ref <- seq_refs[[id]]
      r0 <- ref$r0 - axisGap[id]

      path <- ref$path
      curve_length <- sum(sqrt(diff(path$x)^2 + diff(path$y)^2))
      metric <- ggchord_render_context()$units_per_mm
      available <- if (!is.null(metric) && all(is.finite(metric))) curve_length/max(metric) else NULL
      is_pt_id <- ggchord_cell_width(id, domain_type) == 0
      origin_id <- if (is_pt_id) 0 else 1
      majors <- axis_breaks[[id]] %||% breakPointsFunc(lens[id], axisMaj[id], available_mm=available, continuous = is_pt_id)
      major_labels <- axis_labels[[id]] %||% as.character(majors)
      plotmath <- is.expression(major_labels)
      major_labels <- ggchord_axis_label_text(major_labels)
      seam_position <- numeric()
      automatic_breaks <- is.null(axis_breaks[[id]]) ||
        isTRUE(attr(axis_breaks[[id]], 'ggchord_automatic_breaks'))
      seam_tol <- 1e-10 * max(1, lens[id])
      at_start <- which(abs(majors - origin_id) <= seam_tol)
      at_end <- which(abs(majors - lens[id]) <= seam_tol)
      if (isTRUE(circular) && abs(abs(ends[id]-starts[id])-2*pi)<1e-7 &&
          lens[id] > origin_id && length(at_start) && length(at_end)) {
        # One seam cue names both actual ends (e.g. "-50 / 50" or "0.025 / 0.2")
        # without stacking two labels.
        i_start <- at_start[1L]; i_end <- at_end[1L]
        first <- major_labels[i_start]
        last <- major_labels[i_end]
        seam <- c(first, last)
        seam <- seam[!is.na(seam)]
        if (length(seam) == 2L) seam <- if (plotmath)
          paste0("paste(", seam[1L], ', " / ", ', seam[2L], ")") else
          paste(seam, collapse = " / ")
        major_labels[i_start] <- if (length(seam)) seam else NA_character_
        keep <- seq_along(majors) != i_end
        majors <- majors[keep]; major_labels <- major_labels[keep]
        seam_position <- majors[i_start]
      }
      minors <- axis_minor_breaks[[id]]
      if (is.null(minors)) {
        minors <- unlist(lapply(seq_len(max(0L, length(majors) - 1L)), function(i) {
          seq(majors[i], majors[i + 1], length.out = axisMin[id] + 2)[-c(1, axisMin[id] + 2)]
        }))
      }
      pts <- data.frame(
        pos = c(majors, minors),
        is_major = c(rep(TRUE, length(majors)), rep(FALSE, length(minors))),
        display_label = c(as.character(major_labels), rep(NA_character_, length(minors)))
      )
      if (!nrow(pts)) return(axis_ticks)
      origin_tick <- isTRUE(circular) &
        pts$is_major & abs(pts$pos) < sqrt(.Machine$double.eps) &
        !(0 %in% seam_position)
      # Circular maps use the seam itself as the origin cue unless merged into "0 / L".
      pts$display_label[origin_tick] <- NA_character_

      # Label orientation for this sequence. "horizontal" keeps the text
      # horizontal in the rendered plot; "parallel" aligns the text with the
      # axis (tangent direction); "perpendicular" aligns it with the radial
      # direction; numeric values are absolute angles in degrees (ggplot2
      # convention: counter-clockwise from horizontal).
      orient_val <- axisLabelOrientation[[id]]
      relative_angle <- is.character(orient_val) &&
        tolower(orient_val) %in% c("parallel", "perpendicular")
      along_axis <- is.character(orient_val) &&
        tolower(orient_val) == "parallel"

      along <- pmax(0, ggchord_residue_center(pts$pos, continuous = is_pt_id))
      along[pts$is_major & pts$pos %in% seam_position] <- 0
      frac <- if (orientation[id] == 1) along / lens[id] else 1 - along / lens[id]
      angle <- starts[id] + frac * (ends[id] - starts[id])

      # Tangent direction at each tick position (used for "parallel" and
      # "perpendicular" orientations).
      fi <- findInterval(angle, ref$angles)
      fi <- pmax(1, pmin(fi, length(ref$angles) - 1))
      idx <- ifelse(abs(ref$angles[fi] - angle) <=
                      abs(ref$angles[fi + 1] - angle), fi, fi + 1)
      idx_next <- pmin(idx + 1, nrow(ref$path))
      idx_prev <- pmax(idx - 1, 1)
      dx_t <- ref$path$x[idx_next] - ref$path$x[idx]
      dy_t <- ref$path$y[idx_next] - ref$path$y[idx]
      last <- idx == nrow(ref$path)
      if (any(last)) {
        dx_t[last] <- ref$path$x[idx[last]] - ref$path$x[idx_prev[last]]
        dy_t[last] <- ref$path$y[idx[last]] - ref$path$y[idx_prev[last]]
      }
      base_angle <- atan2(dy_t, dx_t) * 180 / pi

      if (is.character(orient_val) && tolower(orient_val) == "horizontal") {
        label_angle <- rep(0, nrow(pts))
      } else if (is.character(orient_val) &&
                 tolower(orient_val) == "parallel") {
        label_angle <- base_angle
      } else if (is.character(orient_val) &&
                 tolower(orient_val) == "perpendicular") {
        label_angle <- base_angle + 90
      } else {
        label_angle <- suppressWarnings(as.numeric(orient_val))
        if (is.na(label_angle)) label_angle <- 0
        label_angle <- rep(label_angle, nrow(pts))
      }

      dir <- axis_text_style$tick_direction %||% -1
      len <- ifelse(pts$is_major, axisMajLen[id], axisMinLen[id])
      len[origin_tick] <- len[origin_tick] * 2.2
      if (isTRUE(circular)) {
        direction <- if (isTRUE(axis_text_style$inward)) -1 else 1
        r_axis <- radius(id)
        base <- circular_xy(angle, r_axis)
        tip <- circular_xy(angle, r_axis + direction * len)
        lbl <- circular_xy(angle, r_axis + direction * (len + labelOffset[id]))
      } else {
        base <- map_to_curve_many(angle, r0, ref)
        tip <- map_to_curve_many(angle, r0 + len * dir, ref)
        lbl <- map_to_curve_many(
          angle, r0 + (len + labelOffset[id]) * dir, ref
        )
      }

      data.frame(
        x0 = base[, 1], y0 = base[, 2],
        x1 = tip[, 1], y1 = tip[, 2],
        label = pts$display_label,
        label_x = lbl[, 1], label_y = lbl[, 2],
        .axis_plotmath = plotmath & pts$is_major,
        size = labelSize[[id]],
        family = axis_text_style$family %||% "",
        fontface = axis_text_style$fontface %||% "plain",
        lineheight = axis_text_style$lineheight %||% 1.2,
        label_angle = label_angle,
        label_angle_relative = relative_angle,
        label_along_axis = rep(along_axis, nrow(pts)),
        label_gap = rep(labelOffset[id], nrow(pts)),
        .axis_seam_combined = pts$pos %in% seam_position,
        .axis_automatic_breaks = automatic_breaks,
        .axis_offset_explicit = isTRUE(axis_text_style$offset_explicit),
        .axis_allow_clearance = isTRUE(axis_text_style$allow_clearance),
        .axis_inward = isTRUE(circular) && isTRUE(axis_text_style$inward),
        is_major = pts$is_major,
        is_origin = origin_tick,
        is_endpoint = pts$is_major & pts$pos %in% c(1, lens[id]),
        seq_id = id,
        stringsAsFactors = FALSE
      )
    }))
  }

  list(axis_lines = axis_lines, axis_ticks = axis_ticks)
}

# Put the scale title next to the ticks without adding a native position scale.
ggchord_place_shared_axis <- function(layout) {
  shared <- layout$shared_axis
  if (is.null(shared) || !nrow(layout$axis_lines)) return(layout)
  normal <- if (isTRUE(layout$vertical_projected)) "x" else "y"
  base <- layout$axis_lines[[normal]][1L]
  gap <- abs(base - layout$sequence_reference$y[[shared$reference]])
  extent <- paste0(normal, if (shared$outward < 0) "_min" else "_max")
  bound <- if (shared$outward < 0) min else max
  edge <- layout$extremes[[extent]] + shared$outward * gap
  layout$axis_lines[[normal]] <- edge
  ticks <- layout$axis_ticks
  if (nrow(ticks)) {
    anchor <- paste0(normal, "0")
    tip <- paste0(normal, "1")
    label <- paste0("label_", normal)
    ticks[[tip]] <- edge + shared$outward * abs(ticks[[tip]] - ticks[[anchor]])
    ticks[[label]] <- edge + shared$outward * abs(ticks[[label]] - ticks[[anchor]])
    ticks[[anchor]] <- edge
    if (normal == "x") {
      ticks$label_hjust <- if (shared$outward < 0) 1 else 0
      ticks$label_vjust <- .5
    } else {
      ticks$label_hjust <- .5
      ticks$label_vjust <- if (shared$outward < 0) 1 else 0
    }
    edge <- bound(edge, ticks[[tip]], ticks[[label]], na.rm = TRUE)
  }
  layout$axis_ticks <- ticks
  layout$extremes[[extent]] <- edge
  layout
}

ggchord_axis_heading <- function(plot, layout) {
  if (!isTRUE(layout$show_axis)) return(NULL)
  scale <- plot$scales$get_scales("seq_position")
  if (is.null(scale)) return(NULL)
  title <- scale$name
  if (is_waiver(title)) {
    if (!is.null(layout$shared_axis)) {
      title <- "Position"
    } else {
      return(NULL)
    }
  }
  if (is.null(title)) return(NULL)
  view <- ggchord_seq_axis_plot(plot, scale$ggchord_axis_guide)
  element <- ggchord_theme_element(view, "ggchord.axis.title")
  if (inherits(element, "element_blank")) return(NULL)
  ticks <- layout$axis_ticks
  selection <- layout$axis_selection
  ids <- if (is.null(selection)) layout$seqs else selection$seq_id[selection$selected]
  if (!length(ids)) return(NULL)
  selected <- ticks[ticks$seq_id == ids[1L], , drop = FALSE]
  from_shared <- !is.null(layout$shared_axis) && nrow(layout$axis_lines) > 0L
  if (from_shared) {
    horizontal <- !isTRUE(layout$vertical_projected)
    xy <- vapply(layout$axis_lines[c("x", "y")], function(x) mean(range(x)), numeric(1L))
    normal <- layout$shared_axis$outward * if (horizontal) c(0, 1) else c(1, 0)
    xy[if (horizontal) 2L else 1L] <- layout$extremes[[paste0(
      if (horizontal) "y" else "x", if (layout$shared_axis$outward < 0) "_min" else "_max")]]
  } else if (NROW(selected)) {
    majors <- which(selected$is_major)
    j <- if (length(majors)) majors[ceiling(length(majors) / 2)] else ceiling(nrow(selected) / 2)
    tick <- selected[j, , drop = FALSE]
    xy <- c(tick$label_x, tick$label_y)
    normal <- c(tick$x1 - tick$x0, tick$y1 - tick$y0)
  } else {
    id <- ids[1L]
    frame <- ggchord_panel_backbone_frame(layout, id, layout$sequence_reference$lens[id] / 2)
    xy <- drop(frame$xy)
    normal <- drop(frame$normal)
    if (identical(scale$ggchord_axis_guide$side, "negative")) normal <- -normal
  }
  magnitude <- sqrt(sum(normal^2))
  if (!is.finite(magnitude) || magnitude == 0) return(NULL)
  normal <- normal / magnitude
  mm <- ggchord_track_units(matrix(normal, nrow = 1L), layout)
  hjust <- if (abs(normal[1L]) > 0.35) if (normal[1L] < 0) 1 else 0 else 0.5
  vjust <- if (abs(normal[2L]) > 0.35) if (normal[2L] < 0) 1 else 0 else 0.5
  gap_mm <- if (from_shared) 3.5 else if (abs(normal[1L]) > 0.35) 5.5 else 4.5
  xy <- xy + normal * mm * gap_mm
  heading <- data.frame(label = ggchord_axis_label_text(title), .axis_plotmath = is.expression(title),
    label_x = xy[1L], label_y = xy[2L],
    label_angle = 0, label_hjust = hjust, label_vjust = vjust, seq_id = ids[1L],
    family = if (inherits(element, "element_text")) element$family %||% "" else "",
    fontface = if (inherits(element, "element_text")) element$face %||% "plain" else "plain",
    lineheight = if (inherits(element, "element_text")) element$lineheight %||% 1.2 else 1.2,
    size = ggchord_theme_text_size(view, "ggchord.axis.title", 3), group = "axis-title")
  ggchord_clear_vertical_heading(plot, layout, heading, normal, scale$ggchord_axis_guide)
}

# Only move an overlapping horizontal title of a single vertical ruler.
# Preserve all tick choices, locked offsets and panels with other marks.
ggchord_clear_vertical_heading <- function(plot, layout, heading, normal, guide) {
  coord <- plot$coordinates
  context <- ggchord_render_context()
  if (!identical(context$status, "measured") || !isTRUE(layout$vertical_projected) ||
      !identical(coord$collinear_seq_axis, "vertical") || !identical(coord$fit, "geometry") ||
      !is.null(coord$ratio) || !is.null(coord$user_xlim) || !is.null(coord$user_ylim) ||
      !inherits(plot$facet, "FacetNull") || length(layout$seqs) != 1L ||
      length(plot$layers) != 1L || !identical(plot$layers[[1L]]$ggchord_type, "seq") ||
      length(plot$layers[[1L]]$aes_params) || length(plot$mapping) || NROW(layout$obstacles) ||
      !is.null(guide$gap) || !is.null(guide$theme) || !identical(guide$angle, "auto") ||
      abs(normal[2L]) > 1e-6 || isTRUE(heading$.axis_plotmath)) return(heading)
  backbone <- plot$layers[[1L]]
  if (!identical(backbone$ggchord_params$seq_style, "single") ||
      !inherits(backbone$ggchord_params$feature_position, "PositionIdentity") ||
      length(backbone$ggchord_input_mapping) || isTRUE(layout$curved_backbone) ||
      !identical(guide$orientation, "auto") || !NROW(layout$axis_ticks)) return(heading)
  ticks <- layout$axis_ticks
  ticks <- ticks[!is.na(ticks$label) & nzchar(ticks$label), , drop = FALSE]
  if (!nrow(ticks) || any(ticks$.axis_plotmath %in% TRUE)) return(heading)
  ux <- context$units_per_mm[["x"]]; uy <- context$units_per_mm[["y"]]
  box <- function(x) {
    x$label_x <- x$label_x / ux
    x$label_y <- x$label_y / uy
    ggchord_text_boxes(x, "label_x", "label_y", "label", "label_angle",
      hjust_col = "label_hjust", vjust_col = "label_vjust", units_per_inch = 25.4)
  }
  title <- box(heading)
  marks <- box(ticks)
  overlap <- marks$ymax > title$ymin & marks$ymin < title$ymax
  if (!any(overlap & marks$xmax > title$xmin & marks$xmin < title$xmax)) return(heading)
  shift <- if (normal[1L] > 0) max(marks$xmax[overlap]) + .8 - title$xmin else
    min(marks$xmin[overlap]) - .8 - title$xmax
  xr <- context$x_range / ux; yr <- context$y_range / uy
  if (length(xr) != 2L || length(yr) != 2L || !all(is.finite(c(xr, yr, shift))) ||
      title$xmin + shift < min(xr) + 1 || title$xmax + shift > max(xr) - 1 ||
      title$ymin < min(yr) + 1 || title$ymax > max(yr) - 1) return(heading)
  heading$label_x <- heading$label_x + shift * ux
  heading
}
