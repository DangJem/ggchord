#' Declare reusable reference groups
#'
#' @param by A column name, named source-to-group vector, or table keyed by
#'   seq_id, instance_id or row_id with a seq_group_id column.
#' @param order Optional explicit group order.
#' @param orientation Group display orientation, 1 or -1, optionally named.
#' @return A grouping declaration for layout functions.
#' @examples
#' groups <- seq_groups(c(A = "sample1", B = "sample1", C = "sample2"))
#' refs <- data.frame(seq_id = c("A", "B", "C"), length = c(20, 30, 40))
#' ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() + layout_sequences(group_by = groups) + coord_collinear()
#' @export
seq_groups <- function(by, order = NULL, orientation = 1) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(order)) ggchord_id_vector(order, "group order")
  if (!is.numeric(orientation) || !length(orientation) ||
      any(!orientation %in% c(1, -1)) ||
      (is.null(names(orientation)) && length(orientation) != 1L) ||
      anyDuplicated(names(orientation)))
    ggchord_stop("Group orientation requires a scalar or named 1/-1 values")
  if (is.data.frame(by)) {
    keys <- intersect(c("seq_id", "instance_id", "row_id"), names(by))
    if (length(keys) != 1L || !"seq_group_id" %in% names(by))
      ggchord_stop("Group table requires exactly one member key and seq_group_id")
    ggchord_id_vector(as.character(by[[keys]]), "group member IDs")
  } else if (!is.character(by) || !length(by) ||
      (is.null(names(by)) && length(by) != 1L) || anyNA(by) ||
      any(!nzchar(trimws(by)))) {
    ggchord_stop("by requires a column name, member-to-group vector or group table")
  } else if (!is.null(names(by))) ggchord_id_vector(names(by), "group member IDs")
  structure(list(by = by, order = order, orientation = orientation), class = "ggchord_seq_groups")
}

ggchord_resolve_groups <- function(declaration, source, members, order, orientation,
    grid = FALSE) {
  if (is.null(declaration)) return(NULL)
  if (!inherits(declaration, "ggchord_seq_groups")) declaration <- seq_groups(declaration)
  by <- declaration$by
  key <- if (grid) "row_id" else "instance_id"
  ids <- members[[key]]
  source_id <- members$seq_id
  source_at <- match(source_id, source$seq_id)
  if (is.data.frame(by)) {
    field <- intersect(c("seq_id", "instance_id", "row_id"), names(by))
    value <- if (field == "seq_id") source_id else members[[field]]
    if (is.null(value)) ggchord_stop("Group key ", field, " is unavailable in this view")
    group <- by$seq_group_id[match(value, by[[field]])]
    all_groups <- unique(as.character(by$seq_group_id))
  } else if (!is.null(names(by))) {
    group <- unname(by[match(source_id, names(by))])
    all_groups <- unique(unname(by))
  } else {
    in_members <- members[[by]]
    in_source <- source[[by]][source_at]
    if (!is.null(in_members) && !is.null(in_source) &&
        !identical(as.character(in_members), as.character(in_source)))
      ggchord_stop("Conflicting source and display group column ", by)
    group <- in_members %||% in_source
    all_groups <- unique(as.character(source[[by]] %||% in_members))
  }
  group <- as.character(group)
  if (length(group) != length(ids)) ggchord_stop("Group column not found")
  if (anyNA(group) || any(!nzchar(trimws(group))))
    ggchord_stop("Missing group for ", paste(ids[is.na(group) | !nzchar(trimws(group))], collapse = ", "))
  all_groups <- unique(c(all_groups, group))
  all_groups <- all_groups[!is.na(all_groups)]
  if (is.null(declaration$order)) group_order <- unique(group[order(match(source_id, source$seq_id), seq_along(ids))]) else {
    if (!all(unique(group) %in% declaration$order) || any(!declaration$order %in% all_groups))
      ggchord_stop("Group order must cover all visible groups")
    group_order <- declaration$order
  }
  group_order <- unique(c(group_order, group))
  group_order <- group_order[group_order %in% group]
  value <- declaration$orientation
  if (is.null(names(value))) direction <- setNames(rep(value, length(group_order)), group_order) else {
    if (any(!names(value) %in% all_groups)) ggchord_stop("Unknown group orientation key")
    direction <- setNames(rep(1, length(group_order)), group_order)
    direction[intersect(names(value), group_order)] <- value[intersect(names(value), group_order)]
  }
  if (grid && any(direction == -1)) ggchord_stop("Grid grouping cannot reverse alignment rows")
  idx <- match(order, ids)
  selected <- unlist(lapply(group_order, function(g) {
    rows <- idx[group[idx] == g]
    if (direction[[g]] < 0) rev(rows) else rows
  }), use.names = FALSE)
  groups <- group[selected]
  original_orientation <- setNames(as.numeric(orientation), order)
  data.frame(key = ids[selected], seq_id = source_id[selected], seq_group_id = groups,
    group_order = match(groups, group_order),
    member_order = ave(seq_along(groups), groups, FUN = seq_along),
    group_orientation = unname(direction[groups]),
    orientation = unname(original_orientation[ids[selected]] * direction[groups]),
    stringsAsFactors = FALSE)
}

ggchord_group_boundary_gap <- function(gap, groups, value, closed = FALSE) {
  if (is.null(groups) || is.null(value) || length(unique(groups)) < 2L) return(gap)
  boundary <- groups != c(tail(groups, -1L), if (closed) groups[1L] else tail(groups, 1))
  if (is.null(names(value))) {
    if (length(value) != 1L) ggchord_stop("group_gap must be scalar or named by preceding group")
    gap[boundary] <- value
  } else {
    unknown <- setdiff(names(value), groups[boundary])
    if (length(unknown)) ggchord_stop("Unknown group gap boundary: ", unknown[1L])
    at <- boundary & groups %in% names(value)
    gap[at] <- value[groups[at]]
  }
  gap
}

#' Label reference groups
#'
#' @param mapping A label and visual aesthetic mapping evaluated on group summaries.
#' @param data Optional group data keyed by seq_group_id.
#' @param position Identity position.
#' @param ... Fixed text styles.
#' @param axis Axis selection in [coord_matrix()].
#' @param side Group annotation side.
#' @param anchor Displayed start, center or end of the group.
#' @param label_layout Physical label placement.
#' @param bracket Draw a bracket spanning group members.
#' @param repeat_labels Repeat labels on mirrored sides or wrapped blocks.
#' @param na.rm,show.legend,inherit.aes,id Standard layer controls.
#' @return A group label layer.
#' @examples
#' refs <- data.frame(seq_id = c("A", "B"), length = c(20, 30), sample = "one")
#' ggchord(refs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   layout_sequences(group_by = "sample") + geom_seq_group_label(aes(label = seq_group_id)) +
#'   coord_collinear(fit = "labels")
#' @export
geom_seq_group_label <- function(mapping = NULL, data = NULL, position = "identity", ...,
    axis = NULL, side = "auto", anchor = "center", label_layout = ggplot2::waiver(),
    bracket = FALSE, repeat_labels = NULL, na.rm = FALSE, show.legend = FALSE,
    inherit.aes = FALSE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!ggchord_is_data_identity(position)) ggchord_stop("Group labels require identity Position")
  if (!is.null(axis)) axis <- ggchord_match_choice(axis, c("x", "y", "both"), "axis")
  side <- ggchord_match_choice(side, c("auto", "inside", "outside", "start", "end",
    "top", "bottom", "left", "right"), "side")
  anchor <- ggchord_match_choice(anchor, c("start", "center", "end"), "anchor")
  dots <- list(...)
  bracket_width <- dots$bracket_linewidth %||% .3
  dots$bracket_linewidth <- NULL
  ggchord_check_geom_params(dots, GeomChordAxis, "geom_seq_group_label()")
  mapping <- ggchord_local_mapping(mapping, "label", "geom_seq_group_label()")
  layer <- ggplot2::layer(geom = GeomChordAxis, stat = "identity", position = "identity",
    data = ggchord_empty_seq_scale_geometry(), inherit.aes = inherit.aes, show.legend = show.legend,
    mapping = aes(x = x, y = y, xend = xend, yend = yend, label = label,
      angle = I(angle), hjust = I(hjust), vjust = I(vjust), group = group, .component = .component),
    params = c(list(na.rm = na.rm, line_params = list(linewidth = bracket_width)), dots))
  layer$ggchord_type <- "seq_group_label"
  layer$ggchord_params <- list(id = id, type = "seq_group_label", physical_layout = TRUE,
    axis = axis, side = side, anchor = anchor, label_layout = label_layout, bracket = bracket,
    repeat_labels = repeat_labels, group_data = data, group_mapping = mapping)
  ggchord_capture_layer_input(layer, data.frame(.row = 1L), mapping, "label")
}

ggchord_group_summary <- function(groups, lengths) {
  split <- split(seq_len(nrow(groups)), factor(groups$seq_group_id,
    levels = unique(groups$seq_group_id)))
  do.call(rbind, lapply(split, function(rows) data.frame(
    seq_group_id = groups$seq_group_id[rows[1L]], n_members = length(rows),
    n_sequences = length(unique(groups$seq_id[rows])), total_length = sum(lengths[rows]))))
}

ggchord_group_label_data <- function(layer, summary) {
  group_data <- layer$ggchord_params$group_data
  if (is.function(group_data)) group_data <- group_data(summary)
  if (!is.null(group_data)) {
    ggchord_require_columns(group_data, "seq_group_id", "Group label data")
    if (anyDuplicated(group_data$seq_group_id)) ggchord_stop("Group label keys must be unique")
    at <- match(group_data$seq_group_id, summary$seq_group_id)
    if (anyNA(at)) ggchord_stop("Unknown label group ", group_data$seq_group_id[which(is.na(at))[1L]])
    summary <- summary[at, , drop = FALSE]
    summary[setdiff(names(group_data), names(summary))] <- group_data[setdiff(names(group_data), names(summary))]
  }
  mapping <- layer$ggchord_params$group_mapping
  if (!is.null(mapping$label)) summary$label <- as.character(ggchord_eval_input_mapping(
    "label", mapping$label, summary, "Group label")) else summary$label <- summary$seq_group_id
  summary
}

ggchord_group_label_rows <- function(summary, i, xy, bracket = NULL, text = TRUE,
    angle = 0, hjust = .5, vjust = .5) {
  row <- function(points, component, label) {
    n <- nrow(points)
    out <- summary[rep(i, n), , drop = FALSE]
    out$x <- points[,1L]; out$y <- points[,2L]
    out$xend <- out$x; out$yend <- out$y
    out$.component <- component; out$label <- label
    out$group <- i; out$source_row <- i
    out$angle <- angle; out$hjust <- hjust; out$vjust <- vjust
    out
  }
  ggchord_rbind_fill(list(if (text) row(matrix(xy, nrow = 1L), "text", summary$label[i]),
    if (!is.null(bracket)) row(bracket, "line", NA_character_)))
}

ggchord_path_group_labels <- function(layer, layout, plot) {
  groups <- layout$seq_groups
  if (is.null(groups)) ggchord_stop("Group labels require layout_sequences(group_by = ...)")
  groups <- groups[groups$key %in% (layout$display_instances$seq_id %||% layout$seqs) |
    groups$key %in% layout$seqs, , drop = FALSE]
  if (isTRUE(layout$sankey_projected)) {
    groups <- plot$ggchord$sequence_layout$groups
    lengths <- plot$ggchord$reference_table$length[match(groups$seq_id, plot$ggchord$reference_table$seq_id)]
  } else lengths <- unname(layout$sequence_reference$lens[groups$key])
  summary <- ggchord_group_label_data(layer, ggchord_group_summary(groups, lengths))
  p <- layer$ggchord_params
  metric <- ggchord_render_context()$units_per_mm
  if (length(metric) != 2L || any(!is.finite(metric))) metric <- rep(ggchord_units_per_mm(), 2L)
  offset <- if (is_waiver(p$label_layout)) 2 else p$label_layout$offset %||% 2
  offset <- if (is.numeric(offset)) offset[1L] else 2
  result <- list()
  for (i in seq_len(nrow(summary))) {
    ids <- groups$key[groups$seq_group_id == summary$seq_group_id[i]]
    choices <- if (isTRUE(layout$sankey_projected)) list(paste0("left:", ids), paste0("right:", ids)) else list(ids)
    if (isTRUE(layout$sankey_projected) && (identical(p$repeat_labels, FALSE) || p$side %in% c("left", "top")))
      choices <- choices[1L]
    if (isTRUE(layout$sankey_projected) && p$side %in% c("right", "bottom")) choices <- choices[2L]
    for (members in choices) {
      arcs <- layout$seq_arcs[intersect(members, names(layout$seq_arcs))]
      xy <- do.call(rbind, lapply(arcs, function(a) as.matrix(a[c("x", "y")])))
      if (!nrow(xy)) next
      fraction <- switch(p$anchor, start = 0, center = .5, end = 1)
      arc <- !isTRUE(layout$collinear) || isTRUE(layout$radial_projected)
      if (arc) {
        positions <- atan2(xy[,2L], xy[,1L])
        raw <- diff(positions)
        delta <- (raw + pi) %% (2*pi) - pi
        angles <- c(positions[1L], positions[1L] + cumsum(delta))
        angle <- c(angles[1L], tail(angles, 1L))
        theta <- angle[1L] + fraction * diff(angle)
        radius <- sqrt(rowSums(xy^2))
        r <- if (p$side == "inside") min(radius) - offset * mean(metric) else max(radius) + offset * mean(metric)
        tip <- r * c(cos(theta), sin(theta))
        bracket <- if (p$bracket) {
          a <- seq(angle[1L], angle[2L], length.out = 48L)
          cbind(r*cos(a), r*sin(a))
        }
      } else {
        bounds <- apply(xy, 2L, range)
        vertical <- identical(layout$seq_axis, "vertical")
        side <- p$side
        if (isTRUE(layout$sankey_projected) && side == "auto") {
          first <- startsWith(members[1L], "left:")
          side <- if (plot$coordinates$sankey_axis == "y") {
            if (first) "left" else "right"
          } else if (first) "bottom" else "top"
        }
        if (side == "auto") side <- if (vertical) "bottom" else "left"
        if (side == "start") side <- if (vertical) "bottom" else "left"
        if (side == "end") side <- if (vertical) "top" else "right"
        horizontal <- side %in% c("left", "right")
        axis <- if (horizontal) 1L else 2L
        sign <- if (side %in% c("left", "bottom")) -1 else 1
        line <- bounds[if (sign < 0) 1L else 2L,axis] + sign*offset*metric[axis]
        cross <- bounds[,3L-axis]
        if (diff(cross) < 1e-12 && p$anchor != "center")
          ggchord_stop("A group side with one anchor supports center only")
        tip <- numeric(2)
        tip[axis] <- line; tip[3L-axis] <- cross[1L] + fraction*diff(cross)
        bracket <- if (p$bracket) {
          b <- matrix(0,2,2); b[,axis] <- line; b[,3L-axis] <- cross; b
        }
      }
      result[[length(result)+1L]] <- ggchord_group_label_rows(summary, i, tip, bracket)
    }
  }
  out <- ggchord_rbind_fill(result) %||% ggchord_empty_seq_scale_geometry()
  list(geometry = out, summary = summary)
}

ggchord_axis_group_labels <- function(layer, frame, layout) {
  axes <- layer$ggchord_params$axis %||% "both"
  if (axes == "both") axes <- c("x", "y")
  p <- layer$ggchord_params
  result <- list()
  sides_used <- character()
  for (axis in axes) {
    data <- frame[frame$axis == axis, , drop = FALSE]
    if (!"seq_group_id" %in% names(data) || all(is.na(data$seq_group_id))) {
      if (length(axes) == 1L) ggchord_stop("Group labels require grouping on axis ", axis)
      next
    }
    data <- data[!is.na(data$seq_group_id), , drop = FALSE]
    summary <- ggchord_group_label_data(layer, ggchord_group_summary(data, data$length))
    summary$axis <- axis
    along <- if (axis == "x") 1L else 2L
    across <- 3L - along
    limits <- if (axis == "x") layout$ylim else layout$xlim
    side <- p$side
    if (side == "auto") side <- if (axis == "x") "bottom" else "left"
    allowed <- if (axis == "x") c("top", "bottom") else c("left", "right")
    if (!side %in% allowed) ggchord_stop("Group label side is incompatible with Matrix axis")
    sides_used <- unique(c(sides_used, side))
    multi <- nrow(data) > 1L
    default_offset <- if (!multi) {
      switch(side, top = 3, right = 3, bottom = 12, left = 14)
    } else {
      switch(side, top = 12, right = 21, bottom = 17, left = 25)
    }
    offset_mm <- if (is_waiver(p$label_layout)) default_offset else p$label_layout$offset %||% default_offset
    offset_mm <- if (is.numeric(offset_mm) && length(offset_mm) && is.finite(offset_mm[1L])) offset_mm[1L] else default_offset
    metric <- ggchord_render_context()$units_per_mm
    if (length(metric) != 2L || any(!is.finite(metric))) metric <- c(diff(layout$xlim), diff(layout$ylim)) / 100
    sign <- if (side %in% c("bottom", "left")) -1 else 1
    edge <- limits[if (sign < 0) 1L else 2L] + sign * offset_mm * metric[across]
    tick_mm <- 1.6
    text_gap_mm <- if (isTRUE(p$bracket)) 2.0 else 0
    angle <- switch(side, right = -90, left = 90, 0)
    hjust <- 0.5
    vjust <- switch(side, top = 0, bottom = 1, right = 0, left = 0)
    for (i in seq_len(nrow(summary))) {
      rows <- data$seq_group_id == summary$seq_group_id[i]
      extent <- range(c(data$min[rows], data$max[rows]))
      tip <- numeric(2)
      tip[along] <- extent[1L] + diff(extent) * switch(p$anchor, start = 0, center = .5, end = 1)
      tip[across] <- edge + sign * text_gap_mm * metric[across]
      bracket <- if (p$bracket) {
        b <- matrix(0, 4L, 2L)
        b[, along] <- c(extent[1L], extent[1L], extent[2L], extent[2L])
        b[, across] <- c(edge - sign * tick_mm * metric[across], edge, edge, edge - sign * tick_mm * metric[across])
        b
      }
      row_out <- ggchord_group_label_rows(summary, i, tip, bracket,
        angle = angle, hjust = hjust, vjust = vjust)
      row_out$group <- paste(axis, i, sep = "/")
      result[[length(result) + 1L]] <- row_out
    }
  }
  if (!length(result)) ggchord_stop("Group labels require a grouped Matrix axis")
  out <- ggchord_rbind_fill(result)
  attr(out, "ggchord_matrix_group_sides") <- sides_used
  out
}

ggchord_grid_group_labels <- function(layer, domain, frame, metric, cells) {
  groups <- domain$groups
  if (is.null(groups)) ggchord_stop("Grid group labels require layout_grid(group_by = ...)")
  p <- layer$ggchord_params
  summary <- ggchord_group_label_data(layer, ggchord_group_summary(groups,
    vapply(groups$key, function(id) sum(cells$row_id == id & !is.na(cells$pos)), numeric(1))))
  side <- if (p$side == "auto") "left" else p$side
  if (!side %in% c("left", "right")) ggchord_stop("Grid group labels require left or right side")
  edge <- if (side == "left") frame$x[1L] - 2 * metric[1L] else frame$x[2L] + 2 * metric[1L]
  repeat_labels <- p$repeat_labels %||% domain$layout$repeat_labels
  result <- list()
  for (b in seq_len(domain$count)) for (i in seq_len(nrow(summary))) {
    ids <- groups$key[groups$seq_group_id == summary$seq_group_id[i]]
    y <- frame$labels$y[frame$labels$row_id %in% ids & frame$labels$block == b]
    if (!length(y)) next
    extent <- range(y) + c(-.5, .5)
    tip <- c(edge, extent[2L] - diff(extent) * switch(p$anchor, start=0, center=.5, end=1))
    bracket <- if (p$bracket) cbind(rep(edge,2), extent)
    out <- ggchord_group_label_rows(summary,i,tip,bracket,text = b == 1L || repeat_labels)
    if (NROW(out)) {
      out$group <- paste(b, i, sep = "/")
      result[[length(result)+1L]] <- out
    }
  }
  ggchord_rbind_fill(result) %||% ggchord_empty_seq_scale_geometry()
}
