# Logical annotation requests keep source identity, physical footprints and
# draw geometry together throughout region selection.
ggchord_resolve_label_policy <- function(declared, scenario, kind, role, region, center) {
  if (!inherits(declared, "waiver")) return(list(layout = declared, origin = "explicit"))
  if (isTRUE(center)) return(list(layout = label_layout_fixed(
    orientation = "horizontal", offset = 0), origin = "geom"))
  if (kind == "sequence") return(list(layout = label_layout_fixed(
    orientation = "horizontal", offset = 3), origin = "geom"))
  if (scenario == "plasmid") {
    if (kind == "site" || identical(role, "primer"))
      return(list(layout = label_layout_repel(region = "outside"), origin = "scenario"))
    if (region %in% c("inside", "outside", "backbone")) {
      fallback <- if (region == "inside") c("inside", "outside") else "outside"
      return(list(layout = label_layout_repel(region = "on_feature", fallback = fallback),
        origin = "scenario+anchor_region"))
    }
  }
  list(layout = label_layout_repel(region = "adjacent"), origin = "geom")
}

ggchord_label_styles <- function(layer, input, plot) {
  p <- layer$ggchord_params
  n <- nrow(input)
  visual <- layer$ggchord_input_mapping
  if (isTRUE(layer$inherit.aes))
    for (field in setdiff(names(plot$mapping), names(visual))) visual[[field]] <- plot$mapping[[field]]
  evaluate <- function(field, default) {
    if (is.null(visual[[field]])) return(rep_len(default, n))
    mapping <- ggchord_start_mapping(visual[[field]])
    value <- if (field %in% layer$ggchord_role_aes && field %in% names(input)) input[[field]] else
      if (!is.null(mapping)) ggchord_eval_input_mapping(field, mapping, input, "Label style")
    rep_len(value %||% default, n)
  }
  styles <- list(size = rep_len(p$label_size, n))
  defaults <- list(angle = NA_real_, hjust = NA_real_, vjust = NA_real_, family = "",
    fontface = "plain", lineheight = 1.2)
  for (field in names(defaults)) styles[[field]] <- if (is.null(p$text_style[[field]]))
    evaluate(field, defaults[[field]]) else rep_len(p$text_style[[field]], n)
  if (!isTRUE(p$label_size_fixed) && !is.null(visual$size)) {
    if (!is.null(p$outside_size)) ggchord_stop("outside_size conflicts with mapped size")
    start <- ggchord_start_mapping(visual$size)
    values <- p$size_source_values
    if (is.null(values)) {
      cached <- ggchord_visual_value(p$visual_source, "size", start, input, seq_len(n))
      values <- if (is.null(cached)) evaluate("size", p$label_size) else cached[[1L]]
    }
    if (inherits(values, "AsIs")) styles$size <- ggchord_identity_sizes(values, n)
    else if (!is.null(p$size_scale))
      styles$size <- rep_len(p$size_scale$map(p$size_scale$transform(values)), n)
    styles$size[!is.finite(styles$size)] <- p$label_size
  }
  styles$has_fill <- rep(!is.null(visual$fill) ||
    (!is.null(layer$aes_params$fill) && any(!is.na(layer$aes_params$fill))), n)
  styles$has_fill[is.na(styles$has_fill)] <- FALSE
  for (field in c("hjust", "vjust")) {
    if (is.character(styles[[field]])) {
      positions <- if (field == "hjust") c(left = 0, center = .5, right = 1) else
        c(bottom = 0, center = .5, middle = .5, top = 1)
      home <- styles[[field]]
      styles[[field]] <- unname(positions[home])
      bad <- !is.na(home) & is.na(styles[[field]])
      if (any(bad)) ggchord_stop("Label candidate ", field,
        " must be numeric or one of ", paste(names(positions), collapse = ", "))
    }
  }
  styles
}

# Resolve overrides on the matched source row before constructing each label request.
ggchord_label_row_settings <- function(policy, kind, source, plot, layout) {
  result <- list()
  ids <- as.character(source$seq_id)
  n_rows <- length(ids)
  is_fixed <- inherits(policy, "LabelLayoutFixed")
  use_strand <- kind == "feature" && is_fixed
  defaults <- list(offset = 1, along = 0)
  if (is_fixed) {
    defaults$side <- "positive"
    defaults$orientation <- "feature"
  }
  for (field in intersect(names(defaults), names(policy))) {
    value <- policy[[field]]
    if (!is.list(value) && length(value) == 1L && is.null(names(value))) next
    # Per-row vectorized override for label_layout_fixed() when length matches source rows
    # without colliding with per-sequence display-order vectors.
    if (is_fixed && !is.list(value) && is.null(names(value)) &&
        length(value) == n_rows && n_rows > 1L &&
        (field == "orientation" || length(value) != length(layout$seqs))) {
      result[[field]] <- value
      next
    }
    default <- defaults[[field]]
    values <- ggchord_geometry_parameter(value, layout$seqs, plot$ggchord,
      paste("label", field), default, strands = use_strand)
    if (use_strand) {
      strand <- source$.feature_biological_strand %||% source$strand %||% rep(".", length(ids))
      result[[field]] <- vapply(seq_along(ids), function(i) {
        pair <- values[[ids[i]]]
        if (strand[i] %in% c("+", "-")) return(unname(pair[strand[i]]))
        if (pair[1L] == pair[2L]) unname(pair[1L]) else default
      }, default)
    } else result[[field]] <- unname(values[ids])
  }
  result
}

ggchord_label_center_resources <- function(plot, layout) {
  policy <- ggchord_annotation_policy(plot)
  metric <- ggchord_annotation_metric(layout) * 25.4
  padding <- policy$center_padding / 25.4
  layers <- Filter(function(layer) identical(layer$ggchord_type, "domain_label") &&
    identical(layer$ggchord_params$anchor, "center"), plot$layers)
  boxes <- lapply(layers, function(layer) {
    input <- ggchord_resolve_layer_input(layer, plot$ggchord$data$seq_data)
    if (!NROW(input)) return(NULL)
    p <- layer$ggchord_params
    styles <- ggchord_label_styles(layer, input, plot)
    text <- as.character(input$label %||% input$source_seq_id %||% input$seq_id)
    strategy <- ggchord_resolve_label_policy(p$label_layout, policy$scenario,
      "sequence", NULL, NA_character_, TRUE)$layout
    row_settings <- ggchord_label_row_settings(strategy, "sequence", input, plot, layout)
    strategy[names(row_settings)] <- row_settings
    if (strategy$fit == "wrap") text <- ggchord_label_wrap_text(text, strategy$wrap)
    hjust <- ifelse(is.finite(styles$hjust), styles$hjust, .5)
    vjust <- ifelse(is.finite(styles$vjust), styles$vjust, .5)
    angle <- ifelse(is.finite(styles$angle), styles$angle,
      ifelse(rep_len(strategy$orientation, nrow(input)) %in% c("vertical", "normal"), 90, 0))
    row <- data.frame(text = text, size = styles$size, family = styles$family,
      fontface = styles$fontface, lineheight = styles$lineheight,
      hjust = hjust, vjust = vjust, text_angle = angle,
      text_x = rep_len(strategy$along, nrow(input)) / 25.4,
      text_y = rep_len(strategy$offset, nrow(input)) *
        ifelse(strategy$side == "negative", -1, 1) / 25.4)
    ggchord_text_boxes(row, units_per_inch = 1, box_padding = padding)
  })
  boxes <- ggchord_rbind_fill(boxes) %||% ggchord_text_boxes(data.frame())
  radius <- if (nrow(boxes)) max(sqrt(rowSums(ggchord_boxes_corners(boxes)^2))) * 25.4 else 0
  circle <- if (is.null(policy$center_radius)) 0 else policy$center_radius + policy$center_padding
  list(radius_mm = max(radius, circle), circle_mm = circle, boxes = boxes, metric = metric)
}

ggchord_site_label_boundary <- function(data, lengths = NULL) {
  if (!is.null(data$.site_edge)) {
    if (anyNA(data$.site_edge)) ggchord_stop("A cut label requires a known member")
    return(data$.site_edge)
  }
  ends <- lapply(ggchord_annotation_cut_columns, function(field) {
    value <- data[[field]] %||% rep(NA_real_, nrow(data))
    if (!ggchord_interbase_numeric(value) || any(ggchord_invalid_interbase(value)) ||
        (!is.null(lengths) && any(value > lengths, na.rm = TRUE)))
      ggchord_stop("Site label: ", field, " must be a whole boundary from zero to the reference length")
    value
  })
  boundary <- ifelse(is.na(ends[[1L]]), ends[[2L]], ends[[1L]])
  if (anyNA(boundary)) ggchord_stop("A Cut label requires a documented cleavage boundary")
  as.numeric(boundary)
}

ggchord_event_labels <- function(input, target, params) {
  keys <- ggchord_annotation_key(target$seq_id, target$.event_key)
  query <- ggchord_annotation_key(input$seq_id, input$.event_key %||% input$feature_id)
  groups <- split(seq_along(keys), keys)
  label_groups <- split(seq_along(query), query)
  rows <- which(!duplicated(query))
  matched <- match(query, keys)
  if (anyNA(matched)) ggchord_stop("No matching cleavage event for label")
  edge <- rep(NA_real_, nrow(input))
  for (i in rows) {
    indices <- groups[[query[i]]]
    labels <- label_groups[[query[i]]]
    anchor <- params$event_anchor %||% "auto"
    if (anchor != "auto") {
      if (is.null(target$.event_start)) ggchord_stop("Interval anchor requires an interval event")
      a <- target$.event_start[indices[1L]]
      b <- target$.event_end[indices[1L]]
      edge[labels] <- switch(anchor, start = a, center = (a + b) / 2, end = b)
    } else {
      member <- params$pair_member %||% target$.preferred_member[indices[1L]]
      values <- target[[paste0(".member_", member)]][indices]
      hit <- which(!is.na(values))
      if (!length(hit)) {
        # Automatically generated requests follow visible cleavage events.
        # An event with no known member has no cleavage anchor, even if the
        # same recognition match has another, visible pair.
        absent <- isTRUE(params$anchor_default_data) && is.null(params$pair_member) &&
          all(is.na(target$.member_first[indices]) & is.na(target$.member_second[indices]))
        if (absent || any(target[[paste0(".member_", member, "_status")]][indices] == "clipped") ||
            (member == "first" && any(target$.preferred_member[indices] == "first"))) {
          rows <- setdiff(rows, i)
          next
        }
        ggchord_stop("A cut label requires a known ", member, " member")
      }
      matched[labels] <- indices[hit[1L]]
      edge[labels] <- values[hit[1L]]
    }
    if (is.null(params$pair_member) && length(unique(input$label[labels])) > 1L)
      ggchord_stop("Conflicting event labels: select pair_member or provide one event label")
  }
  list(rows = rows, matched = matched, edge = edge)
}

ggchord_label_requests <- function(layer, input, plot, layout, target, target_geometry) {
  if (!NROW(input)) return(list())
  p <- layer$ggchord_params
  kind <- ggchord_label_kind(p, input)
  owner <- p$anchor_layer
  if (!is.null(owner) && !NROW(target)) ggchord_stop(
    "Label layer '", layer$ggchord_layer_id, "': anchor '", owner, "' is absent from this panel")
  anchor <- p$anchor
  if (anchor == "auto") anchor <- if (identical(p$anchor_role, "primer")) "head" else "middle"
  if (kind == "site" && !anchor %in% c("site", "middle"))
    ggchord_stop("Use anchor = 'auto' to label a site residue or a documented cut boundary.")
  center <- anchor == "center"
  if (center && nrow(input) != 1L)
    ggchord_stop("A circle centre label requires one selected reference or summary")
  if (center && !isTRUE(layout$circular)) ggchord_stop("A centre label requires coord_circular()")
  ids <- as.character(input$seq_id)
  if (any(!ids %in% layout$seqs)) ggchord_stop("Label data contains an unknown reference")
  lens <- unname(layout$sequence_reference$lens[ids])
  is_pt <- ggchord_cell_width(ids, layout) == 0
  matched <- seq_len(nrow(input))
  rows <- matched
  identity <- NULL
  entity_rows <- NULL
  source <- input
  if (!is.null(target) && kind == "sequence") {
    matched <- match(input$seq_id, target$seq_id)
    if (anyNA(matched)) ggchord_stop("Sequence label has no matching reference in target")
    source <- target[matched, , drop = FALSE]
  } else if (!is.null(target$.event_key)) {
    selected <- ggchord_event_labels(input, target, p)
    matched <- selected$matched
    rows <- selected$rows
    source <- target[matched, , drop = FALSE]
    source$.site_edge <- selected$edge
    identity <- list(id = target$.event_key, key = target$.event_key)
  } else if (!is.null(target)) {
    matched <- ggchord_label_match(input, target, kind, isTRUE(p$anchor_same_source),
      p$anchor_location, cache = p$role_map_cache)
    entity_rows <- attr(matched, "entity_rows")
    identity <- attr(matched, "annotation_identity")
    if (isTRUE(p$anchor_default_data)) rows <- rows[!duplicated(matched)]
    source <- target[matched, , drop = FALSE]
  }
  if (kind == "sequence") {
    pos <- switch(anchor, start = rep(0, nrow(input)), end = lens, lens / 2)
  } else if (kind == "site") {
    location <- p$anchor_location %||% ggchord_annotation_location(source, caller = "Site label")
    cut_anchor <- identical(location, "cut") || !is.null(source$.site_edge)
    if (cut_anchor) {
      if (location == "cut" && any(is_pt))
        ggchord_stop("Site label: interbase cleavage boundaries require domain_type = 'cell'")
      pos <- if (!is.null(source$.event_key)) source$.site_edge else ggchord_site_label_boundary(source, lens)
    } else {
      ggchord_require_columns(source, c("seq_id", "pos"), "Site label")
      pos <- source$pos
    }
  } else {
    ggchord_require_columns(source, c("seq_id", "start", "end"), "Feature label")
    strand <- source$.feature_biological_strand %||% source$strand %||% rep(".", nrow(source))
    if (anchor %in% c("head", "tail") && any(!strand %in% c("+", "-")))
      ggchord_stop("head and tail anchors require a known biological strand")
    if (!is.null(entity_rows)) {
      if (is.null(source$segments)) source$segments <- rep(list(NULL), nrow(source))
      for (i in rows[lengths(entity_rows)[rows] > 1L]) {
        parts <- lapply(entity_rows[[i]], function(row) {
          runs <- target$segments[[row]]
          if (NROW(runs)) runs else target[row, c("start", "end"), drop = FALSE]
        })
        source$segments[[i]] <- ggchord_rbind_fill(parts)
      }
    }
    feature_position <- ggchord_feature_label_position(source, lens, anchor, strand,
      continuous = is_pt)
    pos <- feature_position$pos
    if (!is.null(entity_rows)) for (i in rows[lengths(entity_rows)[rows] > 1L]) {
      members <- entity_rows[[i]]
      covers <- members[target$start[members] <= pos[i] & target$end[members] >= pos[i]]
      if (length(covers)) matched[i] <- covers[1L]
    }
  }
  minimum <- if (kind == "sequence" || (kind == "site" && isTRUE(cut_anchor))) rep(0, length(pos)) else ifelse(is_pt, 0, 1)
  if (!is.numeric(pos) || any(!is.finite(pos[rows]) | pos[rows] < minimum[rows] | pos[rows] > lens[rows]) ||
      (kind == "site" && !cut_anchor && any(!is_pt[rows] & pos[rows] != trunc(pos[rows]))))
    ggchord_stop("Label anchor positions are outside their reference")
  if (kind != "sequence" && is.null(input$label))
    ggchord_stop("Provide a label column or map aes(label = ...)")
  label <- input$label %||% input$source_seq_id
  if (is.null(label) && kind == "sequence" && isTRUE(layout$sankey_projected)) {
    # A mirrored key identifies the display side, not the reference name.
    # Resolve it via the registry: a real ID may itself start with 'left:'.
    instances <- layout$display_instances
    label <- instances$seq_id[match(ids, instances$key)]
  }
  label <- as.character(label %||% input$seq_id)
  # The rendered reference carries the composed focus + window origin.
  # A display key is not the source ID, even when it names another source.
  refs <- plot$ggchord$data$seq_data
  ref_rows <- match(ids, refs$seq_id)
  provenance <- ggchord_focus_source(refs)
  source_ids <- source$source_seq_id %||% provenance$seq_id[ref_rows]
  origins <- if (is.null(layout$display_instances$window_start)) provenance$origin[ref_rows] else
    refs$.source_origin[ref_rows]
  rows <- rows[!is.na(label[rows]) & nzchar(label[rows])]
  scenario <- ggchord_annotation_policy(plot)$scenario
  metrics <- ggchord_annotation_metric(layout) * 25.4
  styles <- ggchord_label_styles(layer, input, plot)
  body <- match(matched, target_geometry$source_row)
  normal_offset <- rep(0, nrow(input))
  position <- p$feature_position
  controls <- input
  if (isTRUE(p$anchor_default_data)) {
    declared <- if (ggchord_local_position(position)) names(position$controls) else character()
    # Owner controls describe the body, not this label request. A label may
    # supply its own position_offset(priority = ...) while following the same source table.
    controls[setdiff(intersect(names(controls), ggchord_position_controls), declared)] <- NULL
  }
  independent_offset <- is.null(target) && ggchord_local_position(position) &&
    identical(position$strategy, "feature_offset")
  ggchord_validate_position_controls(controls, c("position_priority",
    if (independent_offset) "position_offset"), paste0("Label layer '", layer$ggchord_layer_id, "'"))
  priority <- controls$position_priority %||% rep(0, nrow(input))
  if (!is.numeric(priority) || any(!is.finite(priority)))
    ggchord_stop("Label position_priority must contain finite numbers")
  if (is.null(target) && ggchord_local_position(position))
    normal_offset <- ggchord_position_values(position, "offset", input, layout)
  if (independent_offset && !is.null(controls$position_offset)) {
    override <- !is.na(controls$position_offset)
    normal_offset[override] <- controls$position_offset[override]
  }
  # A painted outline is centred on its polygon. Use its inward half in
  # physical inches when testing an on-feature fit, not for adjacent labels.
  owner_stroke <- numeric(nrow(input))
  if (!is.null(owner) && kind == "feature") {
    for (body_layer in plot$layers) {
      if (!identical(body_layer$ggchord_layer_id, owner) ||
          !identical(body_layer$ggchord_type, "gene_poly")) next
      style <- body_layer$aes_params
      # GeomPolygon applies alpha to the fill, not the outline.
      if (!is.null(style$linetype) && all(style$linetype %in% c(0, "blank"))) break
      mapping <- if (isTRUE(body_layer$inherit.aes)) plot$mapping
      owner_stroke <- ggchord_ink_half_mm(body_layer, matched, mapping) * ggplot2::.pt / 96
      break
    }
  }
  identifier <- layer$ggchord_layer_id
  input_ids <- input$entity_id %||% input$feature_id %||% input$site_id %||%
    input$primer_id %||% rep(NA_character_, nrow(input))
  if (is.null(identity) && kind != "sequence") {
    location <- if (kind == "feature") "interval" else
      ggchord_annotation_location(input, caller = "Label data")
    identity <- ggchord_annotation_identity(input, location, caller = "Label data")
  }
  draw_pos <- if (kind == "feature") feature_position$along else if (kind == "site" && !isTRUE(cut_anchor))
    ggchord_residue_center(pos, continuous = is_pt) else pos
  row_settings <- ggchord_label_row_settings(p$label_layout, kind, source, plot, layout)
  lapply(rows, function(i) {
    id <- ids[i]
    frame <- ggchord_panel_backbone_frame(layout, id, draw_pos[i])
    xy <- drop(frame$xy) / metrics
    normal <- drop(frame$normal) / metrics
    normal <- normal / sqrt(sum(normal^2))
    tangent <- if (!is.null(frame$tangent) && all(is.finite(frame$tangent))) {
      tv <- drop(frame$tangent) / metrics
      tl <- sqrt(sum(tv^2))
      if (is.finite(tl) && tl > 1e-12) tv / tl else c(normal[2L], -normal[1L])
    } else c(normal[2L], -normal[1L])
    outer_cut_attachment <- NULL
    if (kind == "site" && isTRUE(cut_anchor) && is.null(owner) && p$leader == "auto" &&
        !independent_offset && isTRUE(layout$circular)) {
      backbone <- layout$backbone_bounds
      index <- match(id, backbone$seq_id)
      ref <- layout$sequence_reference$refs[[id]]
      if (isTRUE(backbone$rendered[index]) && isTRUE(ref$circle) && ggchord_closed_reference(ref)) {
        native <- drop(frame$xy)
        outer_cut_attachment <- native * (backbone$outer[index] / sqrt(sum(native^2))) / metrics
      }
    }
    geometry_offset <- target_geometry$normal_offset[body[i]]
    # Only a bound site inherits a physical anchor from its owner. An
    # independent point uses its own Position just like an interbase label.
    if (kind == "site" && !is.null(target)) geometry_offset <- 0
    offset <- if (length(geometry_offset) && is.finite(geometry_offset)) {
      direction <- drop(frame$normal)
      sqrt(sum((direction / metrics)^2)) * geometry_offset
    } else normal_offset[i] / 25.4
    display <- xy + normal * offset
    if (kind == "site" && !isTRUE(cut_anchor) && !is.null(target_geometry$anchor_x)) {
      real <- c(target_geometry$anchor_x[body[i]], target_geometry$anchor_y[body[i]])
      if (length(real) == 2L && all(is.finite(real))) display <- real / metrics
    }
    if (center) {
      xy <- display <- c(0, 0)
      normal <- c(0, 1)
      tangent <- c(1, 0)
    }
    tip_anchor <- kind == "feature" && anchor %in% c("head", "tail")
    if (tip_anchor && !is.null(target_geometry$.feature_tip)) {
      tip <- target_geometry[target_geometry$source_row == matched[i] &
        target_geometry$.feature_tip %in% anchor, c("x", "y"), drop = FALSE]
      if (nrow(tip)) {
        points <- sweep(as.matrix(tip), 2L, metrics, "/")
        display <- points[which.min(rowSums(sweep(points, 2L, display)^2)), ]
      }
    }
    body_region <- target_geometry$.body_region[body[i]] %||%
      target_geometry$body_region[body[i]] %||% NA_character_
    resolved <- ggchord_resolve_label_policy(p$label_layout, scenario, kind, p$anchor_role,
      body_region, center)
    strategy <- resolved$layout
    for (field in names(row_settings)) strategy[[field]] <- row_settings[[field]][i]
    regions <- if (inherits(strategy, "LabelLayoutRepel"))
      c(strategy$region, strategy$fallback) else "fixed"
    if (!isTRUE(layout$circular) && any(regions %in% c("inside", "outside")))
      ggchord_stop("Label layer '", identifier, "' requires a radial reference for ",
        paste(intersect(regions, c("inside", "outside")), collapse = "/"))
    if (any(regions == "on_feature") && is.null(owner))
      ggchord_stop("Label layer '", identifier, "': on_feature requires a bound feature")
    original <- entity_rows[[i]] %||% matched[i]
    entity <- identity$id[matched[i]] %||% input_ids[i]
    stable <- identity$key[matched[i]] %||% as.character(input_ids[i])
    members <- input$source_members[i]
    if (is.null(members)) {
      members <- if (is.null(target)) list(input$.source_row[i] %||% i) else
        (target$source_members %||% as.list(target$.source_row %||% seq_len(nrow(target))))[original]
    }
    reference <- as.character(source_ids[i])
    is_cont <- ggchord_cell_width(id, layout) == 0
    source_pos <- pos[i] + origins[i] - if (is_cont) 0 else 1
    boundary <- (kind == "site" && isTRUE(cut_anchor)) ||
      (kind == "sequence" && anchor %in% c("start", "end"))
    # Sequence paths run from boundary 0 to L. A middle anchor is
    # reported in the one-based residue space used by position queries.
    if (!is_cont && kind == "sequence" && !boundary) source_pos <- source_pos + .5
    if (center) source_pos <- NA_real_
    request_id <- paste(identifier, id, stable, format(pos[i]), label[i], sep = "/")
    row <- data.frame(x = display[1L] * metrics[1L], y = display[2L] * metrics[2L],
      xend = NA_real_, yend = NA_real_, label = label[i], size = styles$size[i],
      angle = styles$angle[i], hjust = styles$hjust[i], vjust = styles$vjust[i],
      family = styles$family[i], fontface = styles$fontface[i],
      lineheight = styles$lineheight[i], source_row = i, seq_id = id, group = i,
      anchor_x = display[1L] * metrics[1L], anchor_y = display[2L] * metrics[2L],
      anchor_layer = owner %||% NA_character_, anchor_position = pos[i],
      .component = "text", .perimeter_callout = FALSE, .label_over_feature = FALSE,
      .arc_units = NA_real_, enzyme_label = input$enzyme_label[i] %||% NA_character_,
      coordinate_label = input$coordinate_label[i] %||% NA_character_,
      label_order = NA_character_, .leader_crosses_backbone = FALSE,
      .ggchord_composite_label = FALSE, annotation_side = NA_character_,
      .leader_crosses_text = FALSE, .label_renderer = "text", request_id = request_id)
    row$.leader_policy <- p$leader
    row$.label_glyphs <- list(NULL)
    row$.label_leaders <- list(NULL)
    record <- data.frame(owner_layer = identifier, entity_id = as.character(entity %||% NA_character_),
      placement_unit_id = as.character(target_geometry$.placement_unit_id[body[i]] %||%
        target_geometry$placement_unit_id[body[i]] %||% NA_character_),
      request_id = request_id, view_path = "", PANEL = 1L, reference_id = reference,
      display_instance = as.character(input$display_instance_id[i] %||% id),
      declared_position = if (is.null(p$declared_label_position)) NA_character_ else
        position$strategy %||% "identity",
      resolved_position = if (!is.null(owner)) "bound" else position$strategy %||% "identity",
      default_origin = resolved$origin, body_region = body_region,
      position_priority = priority[i],
      normal_offset_mm = if (is.null(target)) normal_offset[i] else
        sqrt(sum((display - xy)^2)) * 25.4 * sign(sum((display-xy) * normal)),
      anchor_owner = owner %||% NA_character_)
    record$source_members <- list(unique(unlist(members, use.names = FALSE)))
    record$source_anchor <- list(list(seq_id = reference, pos = source_pos,
      anchor = anchor, kind = kind,
      coordinate_type = if (is_cont) "continuous" else if (boundary) "interbase" else "residue"))
    record$display_anchor <- list(list(x = row$x, y = row$y, angle = NA_real_))
    record$resolved_label_layout <- list(strategy)
    record$candidate_regions <- list(regions)
    list(row = row, record = record, xy = xy, display = display, normal = normal,
      outer_cut_attachment = outer_cut_attachment,
      tangent = tangent, strategy = strategy, regions = regions, priority = priority[i],
      matched = original, center = center, kind = kind, has_fill = styles$has_fill[i],
      outside_size = p$outside_size, leader = p$leader, anchor = anchor,
      leader_linewidth = layer$geom_params$leader_style$linewidth %||% .3,
      owner_stroke = owner_stroke[i],
      tip_anchor = tip_anchor, role = p$anchor_role,
      fontface_explicit = !is.null(p$text_style$fontface) ||
        "fontface" %in% names(layer$ggchord_input_mapping) ||
        (isTRUE(layer$inherit.aes) && "fontface" %in% names(plot$mapping)),
      parse = isTRUE(layer$geom_params$parse),
      style_locked = any(is.finite(c(styles$angle[i], styles$hjust[i], styles$vjust[i]))),
      allow_overlap = identical(strategy$overlap, "allow") || identical(strategy$overflow, "overlap"))
  })
}

ggchord_label_hard_resources <- function(plot, layout, metrics) {
  registry <- layout$layer_geometry
  background <- vapply(plot$layers, function(layer)
    identical(layer$ggchord_params$feature_role, "region"), logical(1))
  background_ids <- vapply(plot$layers[background], function(layer)
    layer$ggchord_layer_id, character(1))
  protected_registry <- registry[setdiff(names(registry), background_ids)]
  # Reserve the full assigned lane around unresolved intervals. The marker
  # changes the ink and its attachment, not the space reserved for neighbours.
  polygons <- ggchord_annotation_polygons(protected_registry, metrics)
  for (site in layout$site_footprints) {
    site$x <- site$x / metrics[1L]
    site$y <- site$y / metrics[2L]
    polygons[[length(polygons) + 1L]] <- site
  }
  # Track envelopes cover complete bands, including empty numeric values.
  for (band in layout$track_band_polygons) {
    band$x <- band$x / metrics[1L]
    band$y <- band$y / metrics[2L]
    band$source_row <- NA_integer_
    band$.label_polygon_owner <- paste0("track:", band$track_id[1L])
    polygons[[length(polygons) + 1L]] <- band
  }
  geometry <- ggchord_annotation_backbones(plot, layout, metrics)
  backbones <- geometry$lines
  polygons <- c(polygons, geometry$bands)
  for (owner in names(registry)) {
    site <- registry[[owner]]$restriction_site
    if (!NROW(site)) next
    lines <- site[site$.component %in% c("line", "path", "segment", "stem"), , drop = FALSE]
    if (nrow(lines)) {
      pieces <- split(lines, lines$group)
      backbones <- c(backbones, lapply(pieces, function(d)
        data.frame(x0 = head(d$x, -1L) / metrics[1L], y0 = head(d$y, -1L) / metrics[2L],
          x1 = tail(d$x, -1L) / metrics[1L], y1 = tail(d$y, -1L) / metrics[2L])))
    }
    if (length(layout$site_footprints)) next
    points <- site[site$.component %in% c("point", "diamond", "block"), , drop = FALSE]
    if (!nrow(points)) next
    for (i in seq_len(nrow(points))) {
      pt <- points[i, ]
      radius <- (pt$.block_size %||% 1) / (2 * 25.4)
      polygons[[length(polygons) + 1L]] <- data.frame(
        x = pt$x / metrics[1L] + radius * c(-1, 1, 1, -1),
        y = pt$y / metrics[2L] + radius * c(-1, -1, 1, 1),
        source_row = pt$source_row, .label_polygon_owner = owner)
    }
  }
  # The axis engine can still shift or hide an intermediate automatic tick
  # after labels are chosen. Its fixed and terminal text is reserved here.
  boxes <- ggchord_annotation_text_obstacles(registry, layout,
    include_axis = TRUE, scale = metrics, endpoints_only = isTRUE(layout$axis_label_hide_overlaps))
  coord <- plot$coordinates
  limits <- if (identical(coord$fit, "geometry")) ggchord_geometry_limits(layout) else list()
  x <- coord$user_xlim %||% limits$xlim %||% c(-Inf, Inf)
  y <- coord$user_ylim %||% limits$ylim %||% c(-Inf, Inf)
  resources <- list(polygons = polygons, polygon_bounds = ggchord_polygon_bounds(polygons),
    polygon_owners = vapply(polygons, function(p) p$.label_polygon_owner[1L], character(1)),
    polygons_source_rows = vapply(polygons, function(p) as.integer(p$source_row[1L]), integer(1)),
    backbone_paths = geometry$paths,
    backbones = ggchord_rbind_fill(backbones) %||% data.frame(),
    static_boxes = boxes, xlim = x / metrics[1L], ylim = y / metrics[2L],
    canvas = ggchord_render_dimensions() / 25.4, metrics = metrics)
  b <- resources$polygon_bounds
  resources$polygon_index <- ggchord_bounds_index(b$xmin, b$xmax, b$ymin, b$ymax)
  limit_source <- function(explicit, geometry) {
    if (!is.null(explicit)) "explicit" else if (!is.null(geometry)) "geometry" else "panel"
  }
  resources$limit_sources <- c(
    x = limit_source(coord$user_xlim, limits$xlim),
    y = limit_source(coord$user_ylim, limits$ylim))
  ggchord_sankey_label_limits(plot, layout, resources)
}

ggchord_label_region_frame <- function(request, layout, metrics) {
  if (!isTRUE(layout$circular)) return(NULL)
  id <- request$row$seq_id
  at <- match(id, layout$backbone_bounds$seq_id)
  # Circular projection supplies concentric rails centred on the origin.
  # Region checks use native radii, even under unequal x/y device scales.
  radius <- sqrt(sum((request$xy * metrics)^2))
  inner <- layout$backbone_bounds$inner[at]
  outer <- layout$backbone_bounds$outer[at]
  list(inner = if (length(inner) && is.finite(inner)) inner else radius,
    outer = if (length(outer) && is.finite(outer)) outer else radius)
}

ggchord_label_radial_distance <- function(box, scale = c(1, 1), corners = NULL) {
  # Physical rectangles become quadrilaterals in native coordinates. Project
  # the origin onto each edge; the closest point can be between two vertices.
  if (is.null(corners)) {
    if (is.null(box$angle)) box$angle <- rep(0, nrow(box))
    corners <- ggchord_boxes_corners(box)
  }
  x <- corners[, 1L] * scale[1L]
  y <- corners[, 2L] * tail(scale, 1L)
  next_corner <- rep(4L * (seq_len(nrow(box)) - 1L), each = 4L) +
    rep(c(2L, 3L, 4L, 1L), nrow(box))
  dx <- x[next_corner] - x
  dy <- y[next_corner] - y
  distance2 <- function(x, y) rowSums(cbind(x, y)^2)
  projection <- -rowSums(cbind(x * dx, y * dy)) / pmax(distance2(dx, dy), 1e-30)
  along <- pmin(1, pmax(0, projection))
  closest <- distance2(x + dx * along, y + dy * along)

  # The original ray test counts crossings independently for every rectangle.
  across <- which((y > 0) != (y[next_corner] > 0))
  crossing <- rep(FALSE, length(x))
  end <- next_corner[across]
  crossing[across] <- (x[across] - x[end]) * (-y[end]) / (y[across] - y[end]) + x[end] > 0
  inside <- colSums(matrix(crossing, nrow = 4L)) %% 2L == 1L
  if (anyNA(inside)) stop("missing value where TRUE/FALSE needed", call. = FALSE)
  closest[rep(inside, each = 4L)] <- 0
  c(min(sqrt(closest)), max(sqrt(distance2(x, y))))
}

# The established perimeter solver now proposes candidates directly from
# logical requests. No temporary Geom, source-table split or legacy registry
# becomes an alternative source of final positions.
ggchord_label_outer_seeds <- function(requests, layout, resources) {
  eligible <- vapply(requests, function(r) identical(r$regions[1L], "outside") &&
    r$strategy$orientation %in% c("auto", "horizontal") && !r$style_locked, logical(1))
  if (!any(eligible) || !isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(list())
  rows <- requests[eligible]
  key <- enc2utf8(vapply(rows, function(r) r$row$request_id, character(1)))
  rows <- rows[order(key, method = "radix")]
  cache <- resources$gap_cache
  canvas <- ggchord_render_dimensions()
  if (!is.null(cache)) {
    # Several queues can be tried during one pass. Changing even one source
    # can displace its neighbours, so compare the entire ordered input.
    fields <- c("row", "collective", "strategy", "outside_size", "kind", "role",
      "leader", "has_fill", "fontface_explicit", "xy", "outer_cut_attachment")
    inputs <- list(lapply(rows, `[`, fields), layout$backbone_bounds,
      resources$metrics, resources$outside, canvas, resources$contour_capacity_search,
      resources$contour_capacity_enabled)
    key <- as.character(length(rows))
    saved <- cache$seeds[[key]]
    at <- match(TRUE, vapply(saved, function(entry) identical(entry$inputs, inputs),
      logical(1)), nomatch = 0L)
    if (at > 0L) {
      if (at > 1L) cache$seeds[[key]] <- saved[c(at, setdiff(seq_along(saved), at))]
      return(saved[[at]]$output)
    }
  }
  tasks <- ggchord_rbind_fill(lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    d <- r$row
    d$id <- d$request_id; d$row <- d$source <- i
    d$root_x <- d$x; d$root_y <- d$y
    if (!is.null(r$outer_cut_attachment)) {
      root <- r$outer_cut_attachment * resources$metrics
      d$root_x <- root[1L]; d$root_y <- root[2L]
    } else if (!is.null(r$collective)) {
      group <- r$collective
      root <- c(cos(group$angle), sin(group$angle)) *
        ggchord_collective_radius(group, "outside") * resources$metrics
      d$root_x <- root[1L]; d$root_y <- root[2L]
    }
    d$text <- d$label; d$text_x <- d$x; d$text_y <- d$y; d$text_angle <- 0
    d$hjust <- d$vjust <- .5
    d$size <- r$outside_size %||% d$size
    if (r$kind == "feature" && !r$fontface_explicit) d$fontface <- "bold"
    d$.ggchord_composite_label <- r$kind == "site" &&
      !anyNA(c(d$enzyme_label, d$coordinate_label)) && d$fontface == "plain"
    d$enzyme_fontface <- "bold"
    d$kind <- if (r$kind == "site") "restriction" else
      if (identical(r$role, "primer")) "primer" else "feature"
    d$label_order <- if (d$x < 0) "position_enzyme" else "enzyme_position"
    d$column_only <- identical(r$strategy$arrangement, "columns")
    d$contour <- identical(resources$outside, "contour") && identical(r$strategy$arrangement, "auto")
    d$auto_leader <- identical(r$leader, "auto")
    d$preserve_text <- TRUE
    d
  }))
  metric <- mean(resources$metrics)
  padding <- max(vapply(rows, function(r) r$strategy$padding, numeric(1))) / (2 * 25.4)
  boxes <- ggchord_text_boxes(tasks, units_per_inch = metric, box_padding = padding)
  tasks$w <- boxes$bw; tasks$h <- boxes$bh
  callout <- tasks$kind == "feature" & vapply(rows, `[[`, logical(1), "has_fill")
  tasks$w[callout] <- tasks$w[callout] + 2 * .47 / 25.4 * metric
  tasks$h[callout] <- tasks$h[callout] + 2 * .47 / 25.4 * metric
  tasks$pack_w <- tasks$w * ifelse(tasks$kind == "restriction", 1.16, 1.08) + .012
  tasks$side <- mapply(ggchord_perimeter_side, tasks$root_x, tasks$root_y, USE.NAMES = FALSE)
  radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  tasks$direction_x <- tasks$root_x / pmax(radius, 1e-8)
  tasks$direction_y <- tasks$root_y / pmax(radius, 1e-8)
  out <- list()
  capacity <- resources$contour_capacity_search
  decisions <- list()
  adjusted <- FALSE
  for (at in split(seq_along(rows), interaction(tasks$seq_id, tasks$contour, drop = TRUE))) {
    local <- tasks[at, , drop = FALSE]
    side_width <- vapply(c(FALSE, TRUE), function(right)
      max(c(0, local$w[(local$root_x >= 0) == right])), numeric(1))
    reserve <- 1.1 * sum(side_width) / metric * 25.4
    local$compact_fan <- all(is.finite(canvas)) && reserve + .6 * canvas[2L] <= canvas[1L]
    frame <- ggchord_label_region_frame(rows[[at[1L]]], layout, resources$metrics)
    reference <- as.character(local$seq_id[1L])
    if (local$contour[1L]) {
      enabled <- if (!is.null(capacity)) isTRUE(capacity[[reference]])
      proposed <- ggchord_contour_candidates(local, frame$outer, metric, canvas, enabled,
        isTRUE(resources$contour_capacity_enabled))
      decisions[[reference]] <- isTRUE(attr(proposed, "capacity_search"))
      adjusted <- adjusted || isTRUE(attr(proposed, "capacity_adjusted"))
    } else proposed <- ggchord_perimeter_candidates(local, frame$outer, metric, canvas)
    for (i in seq_len(nrow(proposed))) {
      d <- proposed[i, , drop = FALSE]
      out[[d$id]] <- data.frame(x = d$target_x / resources$metrics[1L],
        y = d$target_y / resources$metrics[2L], just = .5, vjust = .5,
        arrangement = if (d$contour) "contour" else if (d$column_only) "columns" else "local",
        route_x = d$route_x / resources$metrics[1L], route_y = d$route_y / resources$metrics[2L],
        edge_x = d$edge_x / resources$metrics[1L], edge_y = d$edge_y / resources$metrics[2L],
        along_axis = if (d$side %in% c("left", "right")) 2L else 1L)
    }
  }
  attr(out, "contour_capacity_search") <- decisions
  attr(out, "contour_capacity_adjusted") <- adjusted
  if (!is.null(cache)) cache$seeds[[key]] <- head(c(list(list(inputs = inputs, output = out)), saved), 2L)
  out
}

# Radial intervals of the actual drawn bands, keyed by reference instance.
# Keep separate bands distinct where there is real room between outlines.
ggchord_label_inner_tracks <- function(layout, resources) {
  if (!isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(list())
  bands <- ggchord_rbind_fill(lapply(resources$polygons, function(polygon) {
    id <- as.character(polygon$seq_id[1L])
    if (!length(id) || is.na(id)) return(NULL)
    normal <- polygon$normal_offset[1L]
    owner <- polygon$.label_polygon_owner[1L]
    if (!length(normal) && !startsWith(owner, "track:")) return(NULL)
    radial <- range(sqrt(polygon$x^2 + polygon$y^2))
    if (any(!is.finite(radial))) return(NULL)
    data.frame(id = id, band = paste(owner, normal %||% "", sep = "/"),
      inner = radial[1L], outer = radial[2L])
  }))
  if (!NROW(bands)) return(list())
  lapply(split(bands, bands$id), function(rows) {
    edges <- lapply(split(rows, rows$band), function(band)
      c(inner = min(band$inner), outer = max(band$outer)))
    edges <- do.call(rbind, edges)
    edges <- edges[order(edges[, "inner"]), , drop = FALSE]
    before <- cummax(edges[, "outer"])
    at <- which(edges[-1L, "inner"] > head(before, -1L))
    cbind(inner = c(0, before[at], tail(before, 1L)),
      outer = c(edges[1L, "inner"], edges[at + 1L, "inner"], Inf))
  })
}

# A bound plasmid name may occupy the free annulus immediately inside
# its own lane. Compute that annulus in native radius so a non-square
# device still checks all corners of every glyph in the correct frame.
ggchord_label_owner_corridors <- function(plot, layout) {
  pieces <- lapply(plot$layers, function(layer) {
    id <- layer$ggchord_layer_id
    if (is.null(id)) return(NULL)
    p <- layout$layer_geometry[[id]]$gene_poly
    if (!NROW(p) || !length(p$position_name)) return(NULL)
    p <- p[p$position_name %in% "plasmid_inside" &
      p$.component %in% c("polygon", "point"), , drop = FALSE]
    if (!nrow(p)) return(NULL)
    stroke <- ggchord_outline_half_mm(layer, plot$mapping) * ggplot2::.pt * 25.4 / 96 *
      max(ggchord_annotation_metric(layout))
    radius <- sqrt(p$x^2 + p$y^2)
    data.frame(id = p$seq_id, offset = p$normal_offset, unit = p$.placement_unit_id,
      inner = radius - stroke, outer = radius + stroke)
  })
  pieces <- ggchord_rbind_fill(pieces)
  if (!NROW(pieces)) return(list())
  intervals <- lapply(split(pieces, pieces$id), function(rows) {
    reference <- layout$sequence_reference$refs[[as.character(rows$id[1L])]]
    if (is.null(reference) || !isTRUE(reference$circle) ||
        !ggchord_closed_reference(reference)) return(list())
    bands <- split(rows, rows$offset)
    if (length(bands) < 2L) return(list())
    bands <- bands[order(vapply(bands, function(x) x$offset[1L], numeric(1)), decreasing = TRUE)]
    do.call(c, lapply(seq_len(length(bands) - 1L), function(i) {
      units <- unique(bands[[i]]$unit)
      bounds <- c(max(bands[[i + 1L]]$outer), min(bands[[i]]$inner))
      setNames(rep(list(bounds), length(units)), units)
    }))
  })
  do.call(c, unname(intervals))
}

ggchord_label_inner_depth <- function(request, radius) {
  # Give exterior fallback a chance before an automatic interior label
  # migrates far from its owner. Explicit inward-only requests keep the
  # larger available disk.
  strategy <- request$strategy
  if (request$kind == "feature" && strategy$side == "both" &&
      strategy$orientation == "auto" && "outside" %in% request$regions &&
      !isTRUE(request$allow_deep_inside)) min(22 / 25.4, .43 * radius) else Inf
}

ggchord_label_inner_corridors <- function(request, radius, limit, center, band,
    dimensions, side, offset, depth) {
  if (!NROW(band)) return(data.frame(side = numeric(), reach = numeric()))
  padding <- request$strategy$padding / 25.4
  # Use the measured word height and reserve a small visible clearance on
  # both surfaces. The final glyph footprint still decides feasibility.
  extent <- (dimensions[2L] + padding) / 2 + .25 / 25.4
  inner <- pmax(band[, "inner"] + extent, center + extent, radius - depth)
  outer <- pmin(band[, "outer"] - extent, limit - extent)
  pitch <- max(1 / 25.4, dimensions[2L] + padding + .4 / 25.4)
  values <- unlist(Map(function(lo, hi) {
    if (hi < lo) return(numeric())
    nearest_in <- min(hi, radius - offset)
    nearest_out <- max(lo, radius + offset)
    room <- function(start, end, direction) {
      if (direction * (end - start) < 0) return(numeric())
      count <- min(9L, floor(abs(end - start) / pitch))
      c(start + direction * pitch * seq.int(0L, count), (start + end) / 2)
    }
    c(if (-1 %in% side) room(nearest_in, lo, -1),
      if (1 %in% side) room(nearest_out, hi, 1))
  }, inner, outer), use.names = FALSE)
  data.frame(side = ifelse(values <= radius, -1, 1), reach = abs(values - radius))
}

ggchord_label_inner_neighbours <- function(requests, sequence) {
  at <- sequence[vapply(requests[sequence], function(r)
    r$kind == "feature" && r$leader == "auto" && "inside" %in% r$regions, logical(1))]
  if (length(at) < 2L) return(list())
  position <- do.call(rbind, lapply(requests[at], `[[`, "display"))
  angles <- atan2(position[, 2L], position[, 1L])
  bands <- paste(vapply(requests[at], function(r) r$row$seq_id, character(1)),
    round(sqrt(rowSums(position^2)), 6L), sep = "/")
  out <- lapply(seq_along(at), function(i) {
    later <- which(seq_along(at) > i & bands == bands[i])
    delta <- angles[later] - angles[i]
    delta <- atan2(sin(delta), cos(delta))
    lapply(c(-1, 1), function(side) {
      nearby <- which(side * delta > 1e-8 & side * delta <= .45)
      if (!length(nearby)) return(NULL)
      closest <- nearby[which.min(abs(delta[nearby]))]
      c(angle = abs(delta[closest]), reserve = requests[[at[later[closest]]]]$row$size / 25.4)
    })
  })
  setNames(out, vapply(requests[at], function(r) r$row$request_id, character(1)))
}

# Reuse the circular callout spacing that preceded the Position refactor.
# These are proposals in physical units. The shared solver still validates
# the final glyph footprint, owner, direction and declared region.
ggchord_label_inward_slots <- function(request, radius, boundary, center, bands,
    dimensions, neighbour, depth, text_size, owner_edge) {
  if (!NROW(bands) || !is.finite(radius) || radius <= 0) return(NULL)
  mm <- 1 / 25.4
  strategy <- request$strategy
  offset <- strategy$offset * mm
  size <- text_size * mm
  clearance <- .55 * size + .45 * mm
  pitch <- size + (.45 + strategy$padding) * mm
  upper <- pmin(bands[, "outer"] - clearance, boundary - clearance, radius - offset)
  lower <- pmax(bands[, "inner"] + clearance, center + clearance)
  eligible <- which(is.finite(bands[, "outer"]) & upper >= lower &
    bands[, "outer"] < radius)
  preferred <- unlist(lapply(eligible, function(i) {
    start <- upper[i] - min((upper[i] - lower[i]) / 2, .35 * size)
    start - seq.int(0L, min(9L, floor((start - lower[i]) / pitch))) * pitch
  }), use.names = FALSE)
  # First offer the normal near-owner row at this source angle. A body
  # on a deeper lane in a distant sector must not push this label inward.
  # Any local obstruction still rejects the complete glyph footprint.
  if (is.finite(owner_edge))
    preferred <- c(min(boundary, owner_edge) - clearance - .35 * size, preferred)
  preferred <- radius - preferred
  preferred <- sort(unique(preferred[preferred > offset & preferred <= depth &
    radius - preferred >= center + clearance]))
  reach <- offset + seq(0, min(18 * mm, max(0, radius - offset - center),
    max(0, depth - offset)), by = max(size / 2, .5 * mm))
  if (length(preferred)) reach <- reach[reach >= preferred[1L]]
  steps <- if (strategy$side == "both" && "outside" %in% request$regions)
    c(0, -.3, .3, -.6, .6, -1.25, 1.25) else
    c(0, -.3, .3, -.6, .6, -1.25, 1.25, -2.1, 2.1, -3, 3)
  slots <- expand.grid(reach = sort(unique(c(preferred, reach))), along = steps * size)
  slots$side <- rep(-1, nrow(slots))
  if (!nrow(slots)) return(NULL)
  cost <- slots$reach + .3 * abs(slots$along)
  if (length(neighbour) && length(preferred)) {
    at <- radius - preferred[1L]
    available <- function(i) {
      entry <- neighbour[[i]]
      if (is.null(entry)) Inf else at * entry[["angle"]] - entry[["reserve"]]
    }
    low <- dimensions[1L] / 2 - available(1L)
    high <- available(2L) - dimensions[1L] / 2
    shift <- if (low <= high) max(low, min(0, high)) else (low + high) / 2
    shift <- max(-.44 * dimensions[1L], min(.44 * dimensions[1L], shift))
    if (is.finite(shift) && abs(shift) > .2 * mm) {
      local <- abs(slots$reach - preferred[1L]) < 1e-8
      cost[local] <- slots$reach[local] + .3 * abs(slots$along[local] - shift)
      slots <- rbind(slots, data.frame(reach = preferred[1L], along = shift, side = -1))
      cost <- c(cost, preferred[1L])
    }
  }
  slots[order(cost, abs(slots$along)), , drop = FALSE]
}

ggchord_label_slots <- function(request, region, arrangement, frame, metrics, dimensions,
    center_radius, inner_tracks = NULL, inner_neighbours = NULL,
    text_size = request$row$size, owner_edge = NA_real_) {
  strategy <- request$strategy
  anchor <- request$display
  normal <- request$normal
  tangent <- request$tangent
  side <- switch(strategy$side, negative = -1, positive = 1, both = c(1, -1))
  offset <- strategy$offset / 25.4
  if (region == "fixed") {
    xy <- anchor + normal * side * offset + tangent * strategy$along / 25.4
    return(data.frame(x = xy[1L], y = xy[2L], just = .5))
  }
  size <- dimensions[2L]
  step <- max(.65 / 25.4, size / 2)
  if (region == "on_feature") {
    along <- c(0, -.25, .25, -.6, .6) * max(dimensions[1L], step)
    xy <- if (is.null(frame)) {
      matrix(anchor, nrow = length(along), ncol = 2, byrow = TRUE) + outer(along, tangent)
    } else {
      radial <- sqrt(sum((anchor * metrics)^2))
      angle <- atan2(anchor[2L] * metrics[2L], anchor[1L] * metrics[1L]) +
        along * sqrt(sum((tangent * metrics)^2)) / max(radial, 1e-8)
      cbind(radial * cos(angle) / metrics[1L], radial * sin(angle) / metrics[2L])
    }
    return(data.frame(x = xy[, 1L], y = xy[, 2L], just = .5))
  }
  if (arrangement == "columns") {
    sign <- if (normal[1L] < 0) -1 else 1
    pitch <- max(.08, dimensions[2L] + strategy$padding / 25.4)
    y <- anchor[2L] + c(0, rep(seq_len(35L), each = 2L) * c(-1, 1)) * pitch
    rows <- expand.grid(y = y, extra = c(0, .10, .25, .5, .8))
    x <- sign * (frame$outer / metrics[1L] + max(.08, offset) + rows$extra)
    return(data.frame(x = x, y = rows$y, just = if (sign < 0) 1 else 0))
  }
  if (region == "adjacent") {
    reach <- min(.7, max(6 / 25.4, 4 * size))
    radial <- expand.grid(side = side, reach = offset + seq(0, reach, by = step))
    along <- c(0, -.65, .65, -1.4, 1.4) * min(max(size, dimensions[1L] / 4), .13)
  } else {
    edge <- frame[[if (region == "inside") "inner" else "outer"]]
    radial_scale <- sqrt(sum((normal * metrics)^2))
    boundary <- edge / radial_scale
    radius <- sqrt(sum(anchor^2))
    direction <- if (region == "inside") -1 else 1
    base <- max(offset, direction * (boundary - radius) + max(offset, size / 2))
    depth <- if (region == "inside") ggchord_label_inner_depth(request, radius) else Inf
    reach <- if (region == "inside") max(0, min(radius - base - center_radius / 25.4,
        depth - base)) else
      min(.8, max(.28, radius / 2))
    inward <- if (base <= depth) seq(base, base + reach, by = step) else numeric()
    radial <- data.frame(side = rep(direction, length(inward)), reach = inward)
    # Region constrains the entire footprint, not the direction from an
    # already displaced owner. An inner-lane label can use the corridor on
    # either side of its feature while still remaining completely inside.
    reverse_room <- if (region == "inside") boundary - radius - size / 2 else
      radius - boundary - size / 2
    if (reverse_room >= offset) radial <- rbind(radial,
      data.frame(side = -direction, reach = seq(offset, reverse_room, by = step)))
    radial <- radial[radial$side %in% side, , drop = FALSE]
    if (region == "inside") radial <- rbind(
      ggchord_label_inner_corridors(request, radius, boundary, center_radius / 25.4,
        inner_tracks, dimensions, side, offset, depth), radial)
    radial <- unique(radial)
    along <- c(0, -.45, .45, -.9, .9, -1.6, 1.6, -2.5, 2.5) * min(max(size, dimensions[1L] / 3), .2)
  }
  slots <- merge(radial, data.frame(along = along), by = NULL, sort = FALSE)
  preferred <- if (region == "inside" && strategy$side == "both") -1 else side[1L]
  cost <- slots$reach + abs(slots$along) * 1.25 + ifelse(slots$side == preferred, 0, .001)
  # The region is a global footprint constraint. Within it, automatic
  # circular feature names prefer the centre-facing side of their owner;
  # a shorter outward hop must not consume that preference.
  inward <- region == "inside" && strategy$side == "both" && request$kind == "feature"
  slots <- slots[order(if (inward) slots$side > 0 else rep(FALSE, nrow(slots)), cost), , drop = FALSE]
  if (inward && request$leader == "auto" && !is.na(request$record$anchor_owner)) {
    preferred_slots <- ggchord_label_inward_slots(request, radius, boundary,
      center_radius / 25.4, inner_tracks, dimensions, inner_neighbours, depth, text_size, owner_edge)
    slots <- unique(rbind(preferred_slots, slots))
  }
  if (region == "inside" && length(request$inner_corridor)) {
    scale <- sqrt(sum((normal * metrics)^2))
    candidate_radius <- radius + slots$side * slots$reach
    slots <- slots[candidate_radius > request$inner_corridor[1L] / scale &
      candidate_radius < request$inner_corridor[2L] / scale, , drop = FALSE]
  }
  if (!nrow(slots)) return(data.frame(x = numeric(), y = numeric(), just = numeric()))
  xy <- matrix(anchor, nrow = nrow(slots), ncol = 2, byrow = TRUE) +
    outer(slots$side * slots$reach, normal)
  if (is.null(frame)) {
    xy <- xy + outer(slots$along, tangent)
  } else {
    radius <- sqrt(rowSums(xy^2))
    angle <- atan2(xy[, 2L], xy[, 1L]) + slots$along / pmax(radius, 1e-8)
    xy <- cbind(radius * cos(angle), radius * sin(angle))
    crossed <- drop(xy %*% normal) < 0
    xy[crossed, ] <- NA_real_
  }
  data.frame(x = xy[, 1L], y = xy[, 2L], just = .5)
}

ggchord_label_fit_variants <- function(text, initial_size, strategy, parse) {
  if (!is.finite(initial_size) || initial_size <= 0) ggchord_stop("Label size must be positive")
  wrapping <- strategy$fit %in% c("wrap", "wrap_shrink")
  shrinking <- strategy$fit %in% c("shrink", "wrap_shrink")
  if (parse && wrapping) ggchord_stop("Wrapping is unavailable for parsed label expressions")
  if (shrinking && strategy$min_size > initial_size)
    ggchord_stop("Minimum label size exceeds the initial size")
  widths <- strategy$wrap %||% 24
  if (wrapping && !inherits(strategy, "LabelLayoutFixed"))
    widths <- unique(pmax(1L, c(widths, floor(widths * c(.75, .5, .35)))))
  wrapped <- if (wrapping) lapply(widths, function(width) strwrap(text, width = width)) else list()
  wrapped <- Filter(function(lines) length(lines) &&
    length(lines) <= (strategy$max_lines %||% Inf), wrapped)
  wrapped <- unique(vapply(wrapped, paste, collapse = "\n", character(1)))
  if (inherits(strategy, "LabelLayoutFixed") && wrapping) {
    if (!length(wrapped)) return(data.frame())
    return(data.frame(label = wrapped[1L], size = initial_size, fit = "wrap"))
  }
  out <- data.frame(label = text, size = initial_size, fit = "none")
  alternatives <- setdiff(wrapped, text)
  if (length(alternatives))
    out <- rbind(out, data.frame(label = alternatives, size = initial_size, fit = "wrap"))
  if (shrinking && strategy$min_size < initial_size) {
    sizes <- seq(initial_size, strategy$min_size, length.out = 6L)[-1L]
    candidates <- expand.grid(label = unique(c(text, wrapped)), size = sizes,
      stringsAsFactors = FALSE)
    candidates$fit <- ifelse(candidates$label == text, "shrink", "wrap_shrink")
    out <- rbind(out, candidates)
  }
  out
}

ggchord_label_candidate_angle <- function(request, orientation, renderer, x, y) {
  if (!is.na(request$row$angle)) return(unname(request$row$angle))
  angle <- switch(orientation, horizontal = 0, vertical = 90,
    normal = atan2(request$normal[2L], request$normal[1L]) * 180 / pi,
    atan2(request$tangent[2L], request$tangent[1L]) * 180 / pi)
  if (renderer == "arc") angle <- atan2(y, x) * 180 / pi + 90
  unname(ggchord_normalize_text_orientation(angle)$angle)
}

ggchord_label_candidate <- function(request, slot, orientation, renderer, fontface, metrics,
    variant, dimensions, padding, arc_cache, rectangle = NULL, arc_geometry = NULL) {
  x <- slot$x
  y <- slot$y
  # Trial rows retain all user columns, but scalar assignments to an ordinary
  # one-row data frame need no row recycling or repeated method dispatch.
  plain <- identical(class(request$row), "data.frame")
  row <- if (plain) unclass(request$row) else request$row
  metrics <- unname(metrics)
  row$x <- unname(x * metrics[1L]); row$y <- unname(y * metrics[2L])
  row$hjust <- unname(if (!is.na(row$hjust)) row$hjust else slot$just)
  row$vjust <- unname(if (!is.na(row$vjust)) row$vjust else slot$vjust %||% .5)
  row$size <- unname(variant$size)
  row$label <- unname(variant$label)
  row$fontface <- unname(fontface)
  row$angle <- ggchord_label_candidate_angle(request, orientation, renderer, x, y)
  row$.label_renderer <- renderer
  glyphs <- NULL
  if (renderer == "arc") {
    # The arc evaluator needs text metrics and alignment only. Replicating
    # the feature metadata for every glyph of every trial is costly.
    measured <- arc_cache$lines[[row$label]]
    simple <- plain && !is.null(measured) && !grepl("\n", row$label, fixed = TRUE)
    if (simple) {
      # The cache already owns this line's measured glyph advances. Avoid
      # routing a single trial row through the general text-layout loop.
      geometry <- arc_geometry %||% ggchord_arc_line_geometry(measured, unname(x), unname(y),
        row$angle, measured$along, 1, padding)
      placement <- geometry$placement
      radius <- sqrt(placement$x^2 + placement$y^2)
      if (length(measured$total) && length(radius) &&
          measured$total >= 2 * pi * min(radius))
        return(list(reason = "arc_self_overlap"))
      arc <- list(boxes = geometry$boxes, visible = measured$visible)
    } else {
      sample <- row[intersect(c("size", "family", "fontface", "lineheight", "hjust", "vjust",
        "group", ".axis_plotmath"), names(row))]
      sample$text_x <- unname(x)
      sample$text_y <- unname(y)
      sample$text_angle <- row$angle
      sample$text <- row$label
      if (plain)
        sample <- structure(sample, row.names = .row_names_info(request$row, 0L), class = "data.frame")
      arc <- ggchord_arc_text_layout(sample, units_per_inch = 1,
        box_padding = padding, line_metrics = arc_cache, compact_glyphs = TRUE)
    }
    # A footprint covering the same turn twice is not a legal arc label.
    # The measured single-line path above has already checked its only line.
    if (!simple) {
      lines <- strsplit(variant$label, "\n", fixed = TRUE)[[1L]]
      line <- arc$glyphs$.arc_line %||% rep(1L, nrow(arc$glyphs))
      radius <- sqrt(arc$glyphs$text_x^2 + arc$glyphs$text_y^2)
      winding <- vapply(seq_along(lines), function(i) {
        m <- arc_cache$lines[[lines[i]]]
        length(m$total) && any(line == i) && m$total >= 2 * pi * min(radius[line == i])
      }, logical(1))
      if (any(winding)) return(list(reason = "arc_self_overlap"))
    }
    if (!is.null(arc_geometry$self_hit)) {
      if (arc_geometry$self_hit) return(list(reason = "arc_self_overlap"))
    } else {
      self_boxes <- arc$boxes
      self_boxes$ow <- pmax(0, self_boxes$ow - 2 * padding)
      self_boxes$oh <- pmax(0, self_boxes$oh - 2 * padding)
      visible <- which(arc$visible)
      # Adjacent letters may kern. For a short label the possible non-adjacent
      # pairs are invariant across trial positions and their rotated boxes can
      # be tested in one batch. Scan longer labels without quadratic storage.
      if (length(visible) <= 64L) {
        pairs <- arc_cache$pairs[[variant$label]]
        if (is.null(pairs)) {
          i <- rep(visible, each = length(visible))
          j <- rep(visible, length(visible))
          keep <- j > i + 1L
          pairs <- list(i = i[keep], j = j[keep])
          arc_cache$pairs[[variant$label]] <- pairs
        }
        if (any(ggchord_box_pairs_overlap(self_boxes, self_boxes, pairs$i, pairs$j)))
          return(list(reason = "arc_self_overlap"))
      } else {
        for (i in head(visible, -1L)) {
          peers <- visible[visible > i + 1L]
          if (any(ggchord_box_pairs_overlap(self_boxes, self_boxes, i, peers)))
            return(list(reason = "arc_self_overlap"))
        }
      }
    }
    box <- arc$boxes
    if (simple) {
      rows <- attr(request$row, "row.names")[1L]
      if (length(measured$chars) > 1L) {
        row_key <- paste(rows, length(measured$chars), sep = "/")
        glyph_rows <- arc_cache$glyph_rows[[row_key]]
        if (is.null(glyph_rows)) {
          glyph_rows <- make.unique(rep(as.character(rows), length(measured$chars)))
          arc_cache$glyph_rows[[row_key]] <- glyph_rows
        }
        rows <- glyph_rows
      }
      glyphs <- structure(list(text_x = placement$x, text_y = placement$y,
        text_angle = placement$angle, text = measured$chars), row.names = rows, class = "data.frame")
    } else glyphs <- arc$glyphs[c("text_x", "text_y", "text_angle", "text")]
    glyphs$text_x <- glyphs$text_x * metrics[1L]
    glyphs$text_y <- glyphs$text_y * metrics[2L]
  } else {
    box <- rectangle %||% ggchord_project_text_boxes(x, y, dimensions[1L], dimensions[2L],
      row$angle * pi / 180, row$hjust, row$vjust, 1, padding)
  }
  row$.label_glyphs <- list(glyphs)
  box$.route_padding <- max(0, padding - if (renderer == "box") .47 / 25.4 else 0)
  row$.label_boxes <- list(box)
  row$bbox_xmin <- min(box$xmin) * metrics[1L]
  row$bbox_xmax <- max(box$xmax) * metrics[1L]
  row$bbox_ymin <- min(box$ymin) * metrics[2L]
  row$bbox_ymax <- max(box$ymax) * metrics[2L]
  if (plain) class(row) <- "data.frame"
  list(row = row, box = box)
}

ggchord_label_route_boxes <- function(boxes) {
  if (!NROW(boxes)) return(boxes)
  padding <- boxes$.route_padding %||% 0
  boxes$ow <- pmax(0, boxes$ow - 2 * padding)
  boxes$oh <- pmax(0, boxes$oh - 2 * padding)
  boxes
}

ggchord_label_hard_failure <- function(request, box, region, frame, resources,
    exempt = integer()) {
  if (!nrow(box)) return("geometry_obstacle")
  extent <- ggchord_box_corner_extents(box)
  if (any(!is.finite(unlist(extent, use.names = FALSE)))) return("geometry_obstacle")
  xr <- c(min(extent$xmin), max(extent$xmax))
  yr <- c(min(extent$ymin), max(extent$ymax))
  corners <- NULL
  if (any(box$xmin < resources$xlim[1L] | box$xmax > resources$xlim[2L] |
      box$ymin < resources$ylim[1L] | box$ymax > resources$ylim[2L]) ||
      isTRUE(diff(xr) > resources$canvas[1L]) || isTRUE(diff(yr) > resources$canvas[2L])) {
    bounds <- c(
      if (any(box$xmin < resources$xlim[1L] | box$xmax > resources$xlim[2L]))
        paste0(resources$limit_sources["x"], "_xlim"),
      if (any(box$ymin < resources$ylim[1L] | box$ymax > resources$ylim[2L]))
        paste0(resources$limit_sources["y"], "_ylim"),
      if (isTRUE(diff(xr) > resources$canvas[1L])) "canvas_width",
      if (isTRUE(diff(yr) > resources$canvas[2L])) "canvas_height")
    return(structure("canvas_boundary", boundary_constraints = bounds))
  }
  # A whole word's axis-aligned envelope often clears every radial limit.
  # Only a limit reached by that envelope needs exact edge projections.
  near <- c(max(0, xr[1L], -xr[2L]), max(0, yr[1L], -yr[2L]))
  if (region %in% c("inside", "outside")) {
    corridor <- request$inner_corridor
    minimum <- if (region == "outside") frame$outer else if (length(corridor)) corridor[1L] else 0
    maximum <- if (region == "outside") Inf else if (length(corridor))
      min(frame$inner, corridor[2L]) else frame$inner
    far <- c(max(abs(xr)), max(abs(yr)))
    if (sqrt(sum((near * resources$metrics)^2)) <= minimum + 1e-10 ||
        sqrt(sum((far * resources$metrics)^2)) >= maximum - 1e-10) {
      corners <- ggchord_boxes_corners(box)
      radial <- ggchord_label_radial_distance(box, resources$metrics, corners)
      if (region == "inside" && length(corridor) &&
          (radial[1L] < corridor[1L] || radial[2L] > corridor[2L]))
        return("owner_corridor")
      if ((region == "inside" && radial[2L] > frame$inner) ||
          (region == "outside" && radial[1L] < frame$outer))
        return("region_boundary")
    }
  }
  if (!request$center && resources$center_circle > 0 &&
      sqrt(sum(near^2)) <= resources$center_circle / 25.4 + 1e-10 &&
      ggchord_label_radial_distance(box, corners = corners)[1L] < resources$center_circle / 25.4)
    return("center_reserve")
  if (ggchord_boxes_overlap_any(box, resources$static_boxes)) return("fixed_resource")
  polygons <- resources$polygons
  bounds <- resources$polygon_bounds
  if (!is.null(resources$polygon_index)) {
    near <- ggchord_bounds_neighbours(resources$polygon_index,
      c(min(box$xmin), max(box$xmax)), c(min(box$ymin), max(box$ymax)), tolerance = 1e-7)
    near <- setdiff(near, exempt)
    polygons <- polygons[near]
    bounds <- bounds[near, , drop = FALSE]
    exempt <- integer()
  }
  if (length(exempt)) {
    keep <- setdiff(seq_along(polygons), exempt)
    polygons <- polygons[keep]
    bounds <- bounds[keep, , drop = FALSE]
  }
  if (ggchord_boxes_hit_features(box, polygons, bounds = bounds, tol = 1e-7))
    return("geometry_obstacle")
  lines <- resources$backbones
  if (!is.null(resources$backbone_index)) {
    near <- ggchord_bounds_neighbours(resources$backbone_index, xr, yr)
    if (!length(near)) return(NULL)
    if (length(near) < nrow(lines) / 2) lines <- lines[near, , drop = FALSE]
  }
  if (ggchord_inner_leader_hits(lines, box))
    return("geometry_obstacle")
  NULL
}

ggchord_label_leader_lateral <- function(route, normal) {
  sum(abs((route$x1 - route$x0) * normal[2L] - (route$y1 - route$y0) * normal[1L]))
}

ggchord_label_pick <- function(request, layout, resources, occupied, radial_only = FALSE,
    inward_elbow = FALSE, witness = NULL) {
  strategy <- request$strategy
  frame <- ggchord_label_region_frame(request, layout, resources$metrics)
  own <- which(resources$polygon_owners %in% request$record$anchor_owner &
    resources$polygons_source_rows %in% request$matched)
  own_polygons <- lapply(resources$polygons[own], function(d) {
    d$source_row <- 1L
    d
  })
  owner_edge <- NA_real_
  if (!is.null(frame) && "inside" %in% request$regions && length(own_polygons) &&
      request$kind == "feature" && request$leader == "auto" &&
      request$strategy$side == "both" && !request$tip_anchor) {
    attachment <- ggchord_feature_label_attachment(data.frame(anchor_x = request$display[1L],
      anchor_y = request$display[2L], source_row = 1L), own_polygons, FALSE, 1)
    owner_edge <- sqrt(attachment$anchor_x^2 + attachment$anchor_y^2)
  }
  rejected <- character()
  boundary_constraints <- character()
  tested <- boundary_hits <- 0L
  permitted_conflict <- NULL
  routed_best <- NULL
  occupied_ink <- NULL
  occupied_geometry <- NULL
  leader_bounds <- ggchord_leader_segment_bounds(resources$leaders)
  leader_segments <- as.matrix(resources$leaders %||% matrix(numeric(), ncol = 4L))
  arc_obstacles <- NULL
  preference_cost <- function(candidate) {
    if (isTRUE(layout$circular) && request$kind == "feature") {
      route <- candidate$route
      cost <- 6 * candidate$route_conflicts + 25.4 * (
        .14 * sum(sqrt((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2)) +
          .8 * ggchord_label_leader_lateral(route, request$normal))
      cost + 8 * match(candidate$region, request$regions)
    } else candidate$route_cost + .5 * match(candidate$region, request$regions)
  }
  for (region in request$regions) {
    if (region == "on_feature" && !length(own_polygons)) {
      rejected[region] <- "no_owner_footprint"
      next
    }
    arrangement <- strategy$arrangement %||% "local"
    if (arrangement == "auto") arrangement <- "local"
    orientation <- strategy$orientation
    if (orientation == "auto") orientation <- if (region == "outside") "horizontal" else "tangent"
    renderer <- if (region == "outside" && request$has_fill) "box" else "text"
    if (renderer == "text" && region %in% c("on_feature", "inside") &&
        request$kind == "feature" && orientation %in% c("feature", "tangent") &&
        !request$style_locked && !request$parse &&
        abs(diff(resources$metrics)) / max(resources$metrics) < .01) renderer <- "arc"
    if (renderer == "text" && region == "outside" && orientation == "horizontal" &&
        !request$parse && !request$style_locked &&
        all(!is.na(c(request$row$enzyme_label, request$row$coordinate_label))) &&
        all(nzchar(c(request$row$enzyme_label, request$row$coordinate_label))) &&
        identical(request$row$fontface, "plain"))
      renderer <- "site"
    size <- if (region == "outside") request$outside_size %||% request$row$size else request$row$size
    fontface <- request$row$fontface
    if (region == "outside" && request$kind == "feature" && !request$fontface_explicit)
      fontface <- "bold"
    variants <- ggchord_label_fit_variants(request$row$label, size, strategy, request$parse)
    if (!nrow(variants)) {
      rejected[region] <- "wrap_limit"
      next
    }
    padding <- (strategy$padding %||% 0) / 2 / 25.4
    if (renderer == "box") padding <- padding + .47 / 25.4
    if (region == "on_feature") padding <- 0
    reason <- "search_budget"
    region_route <- FALSE
    for (v in seq_len(nrow(variants))) {
      variant <- variants[v, , drop = FALSE]
      sample <- transform(request$row, text = variant$label, text_x = 0, text_y = 0,
        text_angle = 0, size = variant$size, fontface = fontface,
        .axis_plotmath = request$parse, hjust = .5, vjust = .5)
      sample$.ggchord_composite_label <- NULL
      if (renderer == "site" && identical(variant$label, request$row$label)) {
        sample$.ggchord_composite_label <- TRUE
        sample$enzyme_fontface <- "bold"
      } else if (renderer == "site") renderer <- "text"
      measured <- ggchord_text_boxes(sample, units_per_inch = 1)
      dimensions <- c(measured$w, measured$h)
      needs_leader <- request$leader != "none" &&
        !(request$leader == "auto" && region == "fixed")
      inside_stroke <- region == "on_feature" && isTRUE(request$owner_stroke > 0)
      overhang <- if (renderer == "text" && !request$parse && !request$center &&
          (inside_stroke || needs_leader)) ggchord_label_text_overhang(sample, measured$h)
      slots <- ggchord_label_slots(request, region, arrangement, frame, resources$metrics,
        dimensions, resources$center_radius, resources$inner_tracks[[request$row$seq_id]],
        resources$inner_neighbours[[request$row$request_id]], variant$size, owner_edge)
      if (!nrow(slots)) { reason <- "region_boundary"; next }
      slots$vjust <- .5
      slots$arrangement <- arrangement
      slots$route_x <- slots$route_y <- NA_real_
      slots$edge_x <- slots$edge_y <- NA_real_
      slots$along_axis <- NA_integer_
      seed <- resources$outer_seeds[[request$row$request_id]]
      if (region == "outside" && !is.null(seed)) {
        spread <- expand.grid(radial = c(0, .08, .18, .35, .6), along = c(0, -1, 1, -2, 2))
        spread <- spread[order(spread$radial + abs(spread$along) * dimensions[2L]), ]
        proposals <- seed[rep(1L, nrow(spread)), , drop = FALSE]
        axis <- seed$along_axis
        proposals[[c("x", "y")[axis]]] <- proposals[[c("x", "y")[axis]]] +
          spread$along * (dimensions[2L] + strategy$padding / 25.4)
        proposals[[c("edge_x", "edge_y")[axis]]] <- proposals[[c("edge_x", "edge_y")[axis]]] +
          spread$along * (dimensions[2L] + strategy$padding / 25.4)
        radial <- c("x", "y")[3L-axis]
        proposals[[radial]] <- proposals[[radial]] + sign(seed[[radial]]) * spread$radial
        proposals[[paste0("edge_", radial)]] <- proposals[[paste0("edge_", radial)]] +
          sign(seed[[radial]]) * spread$radial
        slots <- rbind(proposals, slots)
      }
      if (region == "outside" && identical(strategy$arrangement, "auto")) {
        columns <- ggchord_label_slots(request, region, "columns", frame,
          resources$metrics, dimensions, resources$center_radius)
        columns$vjust <- .5; columns$arrangement <- "columns"
        columns$route_x <- columns$route_y <- NA_real_
        columns$edge_x <- columns$edge_y <- NA_real_
        columns$along_axis <- NA_integer_
        slots <- rbind(slots, columns)
      }
      arc_cache <- if (renderer == "arc") new.env(parent = emptyenv())
      best <- NULL
      feasible <- 0L
      prefer_radial <- region == "inside" && renderer == "arc" && request$leader == "auto"
      route_budget <- if (ggchord_opt("opt_fast_label_solver", FALSE)) {
        if (match(region, request$regions) < length(request$regions)) 5L else 12L
      } else {
        if (match(region, request$regions) < length(request$regions)) 8L else 24L
      }
      valid <- !is.na(slots$x) & !is.na(slots$y) & !is.na(slots$just) &
        !is.na(slots$vjust) & !is.na(slots$arrangement)
      # Straight text has a constant angle within a variant. Prepare its
      # lightweight rectangles together. Rejected slots never need a copy
      # of the label's complete source/style row.
      rectangles <- if (renderer != "arc") {
        angle <- ggchord_label_candidate_angle(request, orientation, renderer, 0, 0)
        horizontal <- if (is.na(request$row$hjust)) slots$just else request$row$hjust
        vertical <- if (is.na(request$row$vjust)) slots$vjust else request$row$vjust
        boxes <- ggchord_project_text_boxes(slots$x, slots$y, dimensions[1L], dimensions[2L],
          angle * pi / 180, horizontal, vertical, 1, padding)
        boxes$.route_padding <- max(0, padding - if (renderer == "box") .47 / 25.4 else 0)
        boxes
      }
      # Most outward trial positions in a tightly fitted circle fail the
      # canvas bounds before any polygon or route test. Evaluate these
      # straight rectangles together, retaining the exact per-slot failure
      # reason and boundary diagnostics in the original search order.
      canvas_failures <- NULL
      if (!is.null(rectangles) && region != "on_feature" && !anyNA(c(resources$xlim, resources$ylim))) {
        extent <- ggchord_box_corner_extents(rectangles)
        flags <- cbind(rectangles$xmin < resources$xlim[1L] | rectangles$xmax > resources$xlim[2L],
          rectangles$ymin < resources$ylim[1L] | rectangles$ymax > resources$ylim[2L],
          extent$xmax - extent$xmin > resources$canvas[1L],
          extent$ymax - extent$ymin > resources$canvas[2L])
        flags[is.na(flags)] <- FALSE
        finite <- is.finite(extent$xmin) & is.finite(extent$xmax) &
          is.finite(extent$ymin) & is.finite(extent$ymax)
        outside <- finite & rowSums(flags) > 0L
        if (any(outside)) canvas_failures <- list(outside = outside, flags = flags,
          names = c(paste0(resources$limit_sources["x"], "_xlim"),
            paste0(resources$limit_sources["y"], "_ylim"), "canvas_width", "canvas_height"))
      }
      blocked <- logical(nrow(slots))
      # The elbow repair accepts only a clear winner in this one region.
      # Preserve original slot indices and the normal inward/outward stopping
      # order. Wrapped or self-winding labels keep the individual checks.
      if (inward_elbow && identical(request$regions, "inside") && renderer == "arc" &&
          !request$allow_overlap && all(valid) && nrow(slots) >= 12L) {
        available <- ggchord_arc_trial_slots(slots$x, slots$y, request, variant,
          frame, resources$metrics, padding, arc_cache, occupied)
        line <- arc_cache$lines[[variant$label]]
        if (length(line$total) && line$total < 2 * pi * frame$inner / min(resources$metrics)) {
          blocked[] <- TRUE
          blocked[available] <- FALSE
        }
      }
      indices <- which(valid)
      skipped_canvas <- list()
      displacement_by_slot <- NULL
      if (!is.null(rectangles)) {
        displacement <- (slots$x - request$display[1L]) * request$normal[1L] +
          (slots$y - request$display[2L]) * request$normal[2L]
        if (all(is.finite(displacement[indices]))) {
          displacement_by_slot <- displacement
          allowed <- rep(TRUE, length(indices))
          if (region != "on_feature") {
            if (strategy$side == "positive") allowed <- displacement[indices] >= -1e-8
            if (strategy$side == "negative") allowed <- displacement[indices] <= 1e-8
          }
          if (region != "on_feature" && region != "fixed")
            allowed <- allowed & abs(displacement[indices]) + 1e-8 >= strategy$offset / 25.4
          indices <- indices[allowed]
          if (!is.null(canvas_failures)) {
            outside <- canvas_failures$outside[indices]
            # Keep the rejected runs before each viable slot. A search that
            # returns early must count only the candidates it would have
            # visited, including their original diagnostic ordering.
            if (any(outside)) {
              skipped_canvas <- split(indices[outside], cumsum(!outside)[outside] + 1L)
              indices <- indices[!outside]
            }
          }
        }
      }
      arc_batch <- NULL
      arc_start <- arc_end <- 0L
      for (step in seq_len(length(indices) + 1L)) {
        skipped <- skipped_canvas[[as.character(step)]]
        if (length(skipped)) {
          tested <- tested + length(skipped)
          boundary_hits <- boundary_hits + length(skipped)
          flags <- canvas_failures$flags[skipped, , drop = FALSE]
          constraints <- rep(canvas_failures$names, length(skipped))[as.vector(t(flags))]
          boundary_constraints <- union(boundary_constraints, unique(constraints))
          reason <- "canvas_boundary"
        }
        if (step > length(indices)) break
        j <- indices[step]
        slot <- list(x = slots$x[j], y = slots$y[j], just = slots$just[j], vjust = slots$vjust[j])
        displacement <- if (is.null(displacement_by_slot))
          sum((c(slot$x, slot$y) - request$display) * request$normal) else displacement_by_slot[j]
        # Outward placements remain available when no inward footprint is
        # feasible. Do not trade a feasible inward name for zero crossings.
        if (prefer_radial && strategy$side == "both" && !is.null(best) &&
            displacement > 0) break
        if (region != "on_feature" && !identical(strategy$side, "both")) {
          if ((strategy$side == "positive" && displacement < -1e-8) ||
              (strategy$side == "negative" && displacement > 1e-8)) next
        }
        if (region != "on_feature" && region != "fixed" &&
            abs(displacement) + 1e-8 < strategy$offset / 25.4) next
        if (blocked[j]) next
        tested <- tested + 1L
        if (!is.null(canvas_failures) && canvas_failures$outside[j]) {
          boundary_hits <- boundary_hits + 1L
          boundary_constraints <- union(boundary_constraints,
            canvas_failures$names[canvas_failures$flags[j, ]])
          reason <- "canvas_boundary"
          next
        }
        certified <- FALSE
        if (is.null(rectangles)) {
          # The greedy picker often succeeds on its first few trials.
          # After those, project bounded groups of upcoming arc slots.
          if (region == "inside" && !is.null(frame) && step >= 5L && step > arc_end &&
              length(indices) - step >= 11L && !is.null(arc_cache$lines[[variant$label]])) {
            arc_start <- step
            arc_end <- min(length(indices), step + 23L)
            trial <- indices[seq.int(arc_start, arc_end)]
            # Include every fixed and occupied obstacle in the same
            # conservative clearance certificate used by the joint solver.
            if (is.null(arc_obstacles)) {
              fields <- c("xmin", "xmax", "ymin", "ymax")
              arc_obstacles <- as.double(as.matrix(ggchord_rbind_fill(list(
                resources$polygon_bounds[fields], resources$static_boxes[fields],
                occupied[fields], list2DF(ggchord_leader_segment_bounds(resources$backbones))))))
            }
            arc_batch <- ggchord_arc_slot_batch(slots$x[trial], slots$y[trial],
              request, variant, frame, resources$metrics, padding, arc_cache,
              resources, arc_obstacles)
          }
          geometry <- if (step <= arc_end) {
            k <- step - arc_start + 1L
            certified <- isTRUE(arc_batch$certified[k])
            ggchord_arc_slot_geometry(arc_batch, k)
          }
          candidate <- ggchord_label_candidate(request, slot, orientation, renderer, fontface,
            resources$metrics, variant, dimensions, padding, arc_cache, arc_geometry = geometry)
          if (identical(candidate$reason, "arc_self_overlap")) {
            reason <- candidate$reason
            if (region == "inside" && any(vapply(arc_cache$lines,
                function(m) m$total >= 2 * pi * frame$inner / min(resources$metrics), logical(1)))) break
            next
          }
          box <- candidate$box
        } else {
          box <- rectangles[j, , drop = FALSE]
          rownames(box) <- NULL
          candidate <- NULL
        }
        footprint <- if (inside_stroke)
          ggchord_label_ink_box(box, overhang, request$owner_stroke) else box
        contained <- region %in% c("fixed", "on_feature") && length(own_polygons) &&
          ggchord_feature_contains_label(footprint, own_polygons, 1L)
        if (region == "on_feature" && !contained) {
          reason <- "owner_footprint"
          next
        }
        hard <- if (!certified) ggchord_label_hard_failure(request, box, region, frame, resources,
          exempt = if (contained) own else integer())
        fixed_resource_conflict <- NULL
        if (!is.null(hard)) {
          if (identical(region, "fixed") && isTRUE(request$allow_overlap) &&
              as.character(hard) %in% c("fixed_resource", "geometry_obstacle")) {
            fixed_resource_conflict <- as.character(hard)
          } else {
            constraints <- attr(hard, "boundary_constraints", exact = TRUE)
            if (length(constraints)) {
              boundary_hits <- boundary_hits + 1L
              boundary_constraints <- union(boundary_constraints, constraints)
            }
            reason <- as.character(hard)
            next
          }
        }
        conflicts <- if (!certified && nrow(occupied)) {
          bounds <- c(min(box$xmin), max(box$xmax), min(box$ymin), max(box$ymax))
          possible <- occupied$xmin < bounds[2L] & occupied$xmax > bounds[1L] &
            occupied$ymin < bounds[4L] & occupied$ymax > bounds[3L]
          neighbours <- which(possible)
          if (length(neighbours)) {
            n <- nrow(box)
            if (n * as.double(length(neighbours)) <= 2048) {
              i <- rep(seq_len(n), each = length(neighbours))
              j_other <- rep(neighbours, n)
              hit <- neighbours %in% j_other[ggchord_box_pairs_overlap(box, occupied, i, j_other)]
            } else {
              hit <- rep(FALSE, length(neighbours))
              for (i in seq_len(n)) {
                hit <- hit | ggchord_box_pairs_overlap(box, occupied, i, neighbours)
                if (all(hit)) break
              }
            }
            occupied[neighbours[hit], , drop = FALSE]
          }
        }
        clear <- !NROW(conflicts) && is.null(fixed_resource_conflict)
        permitted <- is.null(permitted_conflict) && request$allow_overlap &&
          (!NROW(conflicts) || all(conflicts$allow_overlap %in% TRUE))
        if (!clear && !permitted) {
          reason <- fixed_resource_conflict %||% "text_collision"
          next
        }
        if (is.null(candidate))
          candidate <- ggchord_label_candidate(request, slot, orientation, renderer, fontface,
            resources$metrics, variant, dimensions, padding, arc_cache, rectangle = box)
        box <- candidate$box
        candidate$region <- region
        candidate$overhang <- overhang
        candidate$inner_elbow <- inward_elbow && prefer_radial
        candidate$arrangement <- slots$arrangement[j]
        candidate$departure <- c(slots$route_x[j], slots$route_y[j])
        candidate$text_edge <- c(slots$edge_x[j], slots$edge_y[j])
        candidate$along_axis <- slots$along_axis[j]
        candidate$fit <- variant$fit
        candidate$contained <- contained
        candidate$rejected <- rejected
        candidate$conflicts <- unique(conflicts$request_id)
        candidate$resource_conflict <- fixed_resource_conflict
        if (clear) {
          if (candidate$contained || request$center || request$leader == "none" ||
              (region == "fixed" && request$leader == "auto")) {
            if (!is.null(witness)) witness$first <- j == 1L && v == 1L && region == request$regions[1L]
            return(candidate)
          }
          route <- ggchord_label_leader_geometry(request, candidate, layout, resources, physical = TRUE)
          if (NROW(resources$brackets) && ggchord_inner_leaders_cross(route, resources$brackets)) {
            reason <- "repeat_bracket"
            next
          }
          crossing_route <- data.frame(x1 = route$x0, y1 = route$y0,
            x2 = route$x1, y2 = route$y1)
          crossings <- ggchord_external_route_crossing_count(crossing_route, leader_segments)
          # Label-to-label clearance is a hard envelope. A leader's soft
          # crossing cost concerns actual text or its painted frame, not
          # the extra empty margin reserved between neighbouring words.
          if (is.null(occupied_ink)) {
            occupied_ink <- ggchord_label_route_boxes(occupied)
            occupied_geometry <- ggchord_leader_box_geometry(occupied_ink)
          }
          through_text <- ggchord_inner_leader_hits(route, occupied_ink, box_geometry = occupied_geometry)
          through_route <- ggchord_inner_leader_hits(resources$leaders,
            ggchord_label_route_boxes(box), route_bounds = leader_bounds)
          candidate$route <- route
          candidate$route_conflicts <- crossings + through_text + through_route
          lateral <- if (prefer_radial) ggchord_label_leader_lateral(route, request$normal) else 0
          if (candidate$inner_elbow && !ggchord_inward_stem(route, request$normal)) next
          if (radial_only && lateral > .01 / 25.4) next
          candidate$route_cost <- if (prefer_radial)
            6 * (crossings + through_text + through_route) + 25.4 * (
              .14 * sum(sqrt((route$x1-route$x0)^2 + (route$y1-route$y0)^2)) + .8 * lateral) else
            10 * (crossings + through_text + through_route) +
              sum(sqrt((route$x1-route$x0)^2 + (route$y1-route$y0)^2)) + 3 * lateral
          if (identical(candidate$arrangement, "contour") && request$leader == "auto" &&
              identical(region, tail(request$regions, 1L))) {
            # This word clears its measured envelope. The contour pass
            # routes both legs together with all the other exterior words.
            return(candidate)
          }
          if (is.null(best) || candidate$route_cost < best$route_cost) best <- candidate
          feasible <- feasible + 1L
          if (!(crossings || through_text || through_route) &&
              (lateral < .01 / 25.4 || candidate$inner_elbow)) {
            if (!is.null(routed_best) && preference_cost(routed_best) < preference_cost(candidate))
              return(routed_best)
            if (!is.null(witness)) witness$first <- j == 1L && v == 1L && region == request$regions[1L]
            return(candidate)
          }
          if (feasible >= route_budget) break
          next
        }
        reason <- fixed_resource_conflict %||% "text_collision"
        if (permitted) permitted_conflict <- candidate
      }
      if (!is.null(best)) {
        if (best$route_conflicts == 0L) return(best)
        region_route <- TRUE
        best$route_preference_cost <- preference_cost(best)
        if (is.null(routed_best) || best$route_preference_cost < routed_best$route_preference_cost)
          routed_best <- best
      }
    }
    rejected[region] <- if (region_route) "leader_conflict" else reason
  }
  # Crossing a word is a soft routing cost. Compare later permitted
  # regions before accepting that compromise, but keep the best legal
  # earlier placement when the declared fallback cannot improve it.
  if (!is.null(routed_best)) return(routed_best)
  if (!is.null(permitted_conflict)) return(permitted_conflict)
  reason <- tail(rejected, 1L)
  if (boundary_hits > tested / 2 && all(rejected == "canvas_boundary"))
    reason <- "canvas_boundary"
  else if (!identical(request$regions, "fixed") && !reason %in% c("no_owner_footprint", "wrap_limit"))
    reason <- "search_budget"
  list(rejected = rejected, reason = unname(reason), boundary_constraints = boundary_constraints,
    boundary_hits = boundary_hits, tested = tested)
}

# grid centres ordinary text on its nominal height, which may exclude
# descenders. Measure only the extra ink once per style/variant, not per slot.
ggchord_label_text_overhang <- function(row, height) {
  device <- dev.cur()
  if (device == 1L || (names(device) %in% c("pdf", "postscript") &&
      any(utf8ToInt(row$text) > 127L))) {
    close <- ggchord_measurement_device(text = row$text)
    on.exit(close())
  }
  ink <- ggchord_measure_inches(row$text, row$size, row$family, row$fontface,
    row$lineheight, "leader_ink", function(i) {
      g <- textGrob(row$text, gp = gpar(fontsize = row$size * (72.27 / 25.4),
        fontfamily = row$family, fontface = row$fontface, lineheight = row$lineheight))
      c(convertHeight(grid::grobAscent(g), "inches", valueOnly = TRUE),
        convertHeight(grid::grobDescent(g), "inches", valueOnly = TRUE))
    })
  pmax(0, ink[, 1L] - c(height, 0))
}

# Leave the solver's occupancy untouched. Clip a leader to the first face
# of the oriented ink, allowing for its stroke; count layout padding once.
ggchord_label_terminal_box <- function(request, candidate) {
  width <- request$leader_linewidth %||% .3
  gap <- (.08 + max(0, width, na.rm = TRUE) / 2) / 25.4
  ggchord_label_ink_box(candidate$box, candidate$overhang, gap)
}

ggchord_label_ink_box <- function(box, overhang, gap) {
  overhang <- overhang %||% c(0, 0)
  extra <- gap - (box$.route_padding %||% 0)
  above <- pmax(0, extra + overhang[1L])
  below <- pmax(0, extra + overhang[2L])
  if (!any(above > 0 | below > 0)) return(box)
  shift <- (above - below) / 2
  cs <- cos(box$angle); sn <- sin(box$angle)
  box$cx <- box$cx - shift * sn
  box$cy <- box$cy + shift * cs
  box$ow <- box$ow + 2 * pmax(0, extra)
  box$oh <- box$oh + above + below
  # Keep the elbow's first leg outside the enlarged, rotated envelope too.
  dx <- (abs(cs) * box$ow + abs(sn) * box$oh) / 2
  dy <- (abs(sn) * box$ow + abs(cs) * box$oh) / 2
  box$xmin <- box$cx - dx; box$xmax <- box$cx + dx
  box$ymin <- box$cy - dy; box$ymax <- box$cy + dy
  box
}

ggchord_label_leader_route <- function(request, candidate, resources,
    attachment = request$display) {
  text <- c(candidate$row$x, candidate$row$y) / resources$metrics
  if (request$leader == "auto" && candidate$region == "inside" && request$kind == "feature") {
    direction <- request$normal * if (sum((text - attachment) * request$normal) < 0) -1 else 1
    boxes <- candidate$box
    glyphs <- candidate$row$.label_glyphs[[1L]]
    painted <- if (NROW(glyphs)) nzchar(trimws(glyphs$text)) else rep(TRUE, nrow(boxes))
    padding <- boxes$.route_padding %||% 0
    stem <- if (isTRUE(candidate$inner_elbow))
      min(sum((text - attachment) * direction) / 2, request$row$size / 25.4) else 0
    end <- .Call(c_inner_glyph_route, as.double(attachment), as.double(direction),
      as.double(stem), as.double(boxes$cx), as.double(boxes$cy),
      cos(boxes$angle), sin(boxes$angle), pmax(0, boxes$ow - 2 * padding) / 2,
      pmax(0, boxes$oh - 2 * padding) / 2, painted)
    if (length(end) == 2L)
      return(ggchord_coordinate_frame(list(x0 = attachment[1L], y0 = attachment[2L],
        x1 = end[1L], y1 = end[2L])))
    if (length(end) == 4L)
      return(data.frame(x0 = c(attachment[1L], end[1L]),
        y0 = c(attachment[2L], end[2L]), x1 = c(end[1L], end[3L]),
        y1 = c(end[2L], end[4L])))
  }
  departure <- candidate$departure
  if (request$leader == "auto" && candidate$region == "outside" &&
      length(departure) == 2L && all(is.finite(departure))) {
    edge <- candidate$text_edge
    if (length(edge) == 2L && all(is.finite(edge))) return(list2DF(list(
      x0 = unname(c(attachment[1L], departure[1L])), y0 = unname(c(attachment[2L], departure[2L])),
      x1 = unname(c(departure[1L], edge[1L])), y1 = unname(c(departure[2L], edge[2L])))))
    first <- ggchord_coordinate_frame(list(x0 = attachment[1L], y0 = attachment[2L],
      x1 = departure[1L], y1 = departure[2L]))
    root <- list(anchor_x = unname(departure[1L]), anchor_y = unname(departure[2L]),
      text_x = unname(text[1L]), text_y = unname(text[2L]))
    return(rbind(first, ggchord_domain_leader_route(root,
      ggchord_label_terminal_box(request, candidate), 1, FALSE)))
  }
  root <- list(anchor_x = unname(attachment[1L]), anchor_y = unname(attachment[2L]),
    text_x = unname(text[1L]), text_y = unname(text[2L]))
  ggchord_domain_leader_route(root, ggchord_label_terminal_box(request, candidate), 1,
    request$leader == "elbow" || (request$leader == "auto" && candidate$arrangement == "columns"))
}

ggchord_label_leader_attachment <- function(request, candidate, layout, resources, text) {
  display <- request$display
  attachment <- display
  if (!is.null(request$outer_cut_attachment) && candidate$region == "outside") {
    attachment <- request$outer_cut_attachment
  } else if (!is.null(request$collective)) {
    group <- request$collective
    attachment <- c(cos(group$angle), sin(group$angle)) *
      ggchord_collective_radius(group, candidate$region)
  } else if (request$kind == "feature" && isTRUE(layout$circular) && !request$tip_anchor) {
    # Every slot on this side starts on the same painted feature edge.
    # The memo belongs to this request and this physical body plan only.
    outward <- sum((text - display) * request$normal) > 0
    side <- if (outward) "outer" else "inner"
    cache <- request$attachments
    attachment <- cache[[side]]
    if (is.null(attachment)) {
      own <- which(resources$polygon_owners %in% request$record$anchor_owner &
        resources$polygons_source_rows %in% request$matched)
      polygons <- lapply(resources$polygons[own], function(d) {
        d$source_row <- 1L
        d
      })
      rooted <- ggchord_feature_label_attachment(data.frame(anchor_x = display[1L],
        anchor_y = display[2L], source_row = 1L), polygons, outward, 1)
      attachment <- c(rooted$anchor_x, rooted$anchor_y)
      if (!is.null(cache)) cache[[side]] <- attachment
    }
  }
  attachment
}

# Apply exactly the same visible-leg test and device coordinate rounding
# to a single evaluated route or one from a batch of inner trials.
ggchord_label_route_coordinates <- function(line, metrics, physical = FALSE) {
  if (!NROW(line)) return(data.frame())
  visible <- (line$x1 - line$x0)^2 + (line$y1 - line$y0)^2 > 1e-12
  if (!isTRUE(all(visible))) line <- line[visible, , drop = FALSE]
  if (!nrow(line)) return(data.frame())
  x <- line$x0 * metrics[1L]; y <- line$y0 * metrics[2L]
  xend <- line$x1 * metrics[1L]; yend <- line$y1 * metrics[2L]
  if (physical) {
    valid <- is.finite(x) & is.finite(y) & is.finite(xend) & is.finite(yend)
    return(ggchord_coordinate_frame(list(x0 = unname(x[valid]) / metrics[1L],
      y0 = unname(y[valid]) / metrics[2L], x1 = unname(xend[valid]) / metrics[1L],
      y1 = unname(yend[valid]) / metrics[2L])))
  }
  ggchord_coordinate_frame(list(x = x, y = y, xend = xend, yend = yend))
}

# Candidate scores and the final drawing use exactly the same line coordinates.
# Materialise the wide drawable label rows only after a position is selected.
ggchord_label_leader_geometry <- function(request, candidate, layout, resources, physical = FALSE) {
  row <- candidate$row
  metrics <- resources$metrics
  display <- request$display
  attachment <- display
  text <- c(row$x, row$y) / metrics
  if (request$leader == "none" || request$center || candidate$contained ||
      (request$leader == "auto" && candidate$region == "fixed") ||
      sum((text - display)^2) < 1e-12)
    return(if (physical) data.frame() else list(line = NULL, attachment = rep(NA_real_, 2L)))
  attachment <- ggchord_label_leader_attachment(request, candidate, layout, resources, text)
  line <- ggchord_label_leader_route(request, candidate, resources, attachment)
  line <- ggchord_label_route_coordinates(line, metrics, physical)
  if (physical) return(line)
  list(line = if (NROW(line)) line else NULL, attachment = attachment * metrics)
}

ggchord_label_resolved_geometry <- function(request, candidate, layout, resources) {
  row <- candidate$row
  row$.label_over_feature <- candidate$contained
  row$.perimeter_callout <- candidate$region == "outside"
  if (identical(candidate$arrangement, "contour") && request$leader == "auto") row$.contour_elbow <- TRUE
  row$annotation_side <- switch(candidate$region, inside = "inner", outside = "outer", NA_character_)
  row$label_text_original <- request$row$label
  row$label_size_requested <- if (candidate$region == "outside")
    request$outside_size %||% request$row$size else request$row$size
  row$label_size_final <- row$size
  row$label_fit_reason <- candidate$fit
  row$label_status <- if (length(candidate$conflicts)) "overlap_allowed" else "visible"
  row$.label_leaders <- list(NULL)
  if (row$.label_renderer == "site") {
    row$.ggchord_composite_label <- TRUE
    row$label_order <- if (row$x < 0) "position_enzyme" else "enzyme_position"
  }
  path <- ggchord_label_leader_geometry(request, candidate, layout, resources)
  if (!NROW(path$line)) return(list(draw = row, attachment = path$attachment))
  leader <- row[rep(1L, nrow(path$line)), , drop = FALSE]
  leader[names(path$line)] <- path$line
  leader$.component <- "leader"
  list(draw = rbind(row, leader), attachment = path$attachment)
}

ggchord_label_gap_request <- function(request, crossed = FALSE) {
  if (!length(request$inner_corridor) || !"inside" %in% request$regions ||
      "outside" %in% request$regions) return(NULL)
  sample <- transform(request$row, text = label, text_x = 0, text_y = 0,
    text_angle = 0, hjust = .5, vjust = .5, .axis_plotmath = request$parse)
  sample$.ggchord_composite_label <- NULL
  height <- ggchord_text_boxes(sample, units_per_inch = 1)$h * 25.4
  data.frame(placement_unit_id = request$record$placement_unit_id,
    height_mm = height + request$strategy$padding, crossed = crossed)
}

# Only the first slot of the first variant/region is independent of earlier
# rejected alternatives. Reuse it if its generation inputs still match and
# today's occupied boxes, routes and physical obstacles still leave it clear.
ggchord_label_pick_inputs <- function(request, layout, resources) {
  request$attachments <- NULL
  first <- request$regions[1L]
  own <- which(resources$polygon_owners %in% request$record$anchor_owner &
    resources$polygons_source_rows %in% request$matched)
  list(request = request, polygons = resources$polygons[own],
    frame = ggchord_label_region_frame(request, layout, resources$metrics),
    metrics = resources$metrics, center = resources$center_radius,
    seed = if (first == "outside") resources$outer_seeds[[request$row$request_id]],
    tracks = if (first == "inside") resources$inner_tracks[[request$row$seq_id]],
    neighbours = if (first == "inside") resources$inner_neighbours[[request$row$request_id]])
}

ggchord_label_reuse_pick <- function(request, layout, resources, occupied, entry) {
  if (is.null(entry)) return(NULL)
  inputs <- ggchord_label_pick_inputs(request, layout, resources)
  if (!identical(inputs, entry$inputs)) return(NULL)
  candidate <- entry$winner
  box <- candidate$box
  exempt <- if (candidate$contained) which(resources$polygon_owners %in% request$record$anchor_owner &
    resources$polygons_source_rows %in% request$matched) else integer()
  if (!is.null(ggchord_label_hard_failure(request, box, candidate$region, inputs$frame,
        resources, exempt)) || ggchord_boxes_overlap_any(box, occupied)) return(NULL)
  route <- candidate$route
  if (NROW(route)) {
    segments <- route
    names(segments) <- c("x1", "y1", "x2", "y2")
    if ((NROW(resources$brackets) && ggchord_inner_leaders_cross(route, resources$brackets)) ||
        ggchord_external_route_crossing_count(segments, as.matrix(resources$leaders)) > 0L ||
        ggchord_inner_leader_hits(route, ggchord_label_route_boxes(occupied)) ||
        ggchord_inner_leader_hits(resources$leaders, ggchord_label_route_boxes(box))) return(NULL)
  }
  candidate
}

ggchord_solve_domain_labels <- function(plot, layout, groups, inputs, gap_cache = NULL) {
  requests <- lapply(names(groups), function(id) {
    layer <- plot$layers[[groups[[id]][1L]]]
    p <- layer$ggchord_params
    owner <- p$anchor_layer
    component <- p$anchor_component
    target <- if (!is.null(owner)) inputs[[owner]][[component]]
    geometry <- if (!is.null(owner)) layout$layer_geometry[[owner]][[component]]
    input <- inputs[[id]]$domain_label
    proposed <- ggchord_label_requests(layer, input, plot, layout, target, geometry)
    ggchord_collect_feature_labels(proposed, input, target, geometry, layout, layer, plot)
  })
  requests <- unlist(requests, recursive = FALSE)
  if (!length(requests)) return(layout)
  metrics <- ggchord_annotation_metric(layout) * 25.4
  resources <- ggchord_label_hard_resources(plot, layout, metrics)
  resources$gap_cache <- gap_cache
  resources$outside <- ggchord_annotation_policy(plot)$outside
  resources$contour_capacity_enabled <- isTRUE(plot$ggchord$contour_capacity_enabled)
  corridors <- if (isTRUE(layout$circular)) ggchord_label_owner_corridors(plot, layout)
  if (any(vapply(requests, function(r) !is.null(r$collective), logical(1)))) {
    reserved <- ggchord_reserve_collectives(requests, resources, corridors)
    requests <- reserved$requests
    resources <- reserved$resources
  }
  if (length(requests) >= 8L) {
    lines <- resources$backbones
    resources$backbone_index <- ggchord_bounds_index(pmin.int(lines$x0, lines$x1),
      pmax.int(lines$x0, lines$x1), pmin.int(lines$y0, lines$y1), pmax.int(lines$y0, lines$y1))
  }
  if (isTRUE(layout$circular)) {
    for (i in seq_along(requests)) {
      r <- requests[[i]]
      unit <- r$record$placement_unit_id
      if (is.na(unit) || is.null(corridors[[unit]]) || r$kind != "feature") next
      r$inner_corridor <- corridors[[unit]]
      # An explicitly exterior name keeps its chosen region. An inward
      # callout on a non-innermost lane can only use its adjacent annulus.
      if (r$regions[1L] %in% c("on_feature", "inside")) {
        r$regions <- intersect(r$regions, c("on_feature", "inside"))
        r$record$candidate_regions <- list(r$regions)
      }
      requests[[i]] <- r
    }
  }
  ids <- make.unique(vapply(requests, function(r) r$record$request_id, character(1)), sep = "/")
  for (i in seq_along(requests)) {
    requests[[i]]$row$request_id <- ids[i]
    requests[[i]]$record$request_id <- ids[i]
    if (isTRUE(layout$circular) && requests[[i]]$kind == "feature")
      requests[[i]]$attachments <- new.env(parent = emptyenv())
  }
  center <- vapply(requests, `[[`, logical(1), "center")
  priority <- vapply(requests, `[[`, numeric(1), "priority")
  freedom <- vapply(requests, function(r)
    if (identical(r$regions, "fixed")) 0L else length(r$regions), integer(1))
  reference <- vapply(requests, function(r) r$row$seq_id, character(1))
  source_position <- vapply(requests, function(r) r$row$anchor_position, numeric(1))
  order <- order(!center, -priority, freedom, enc2utf8(reference), source_position,
    enc2utf8(ids), method = "radix")
  reserves <- ggchord_label_center_resources(plot, layout)
  resources$center_circle <- reserves$circle_mm
  resources$center_radius <- reserves$radius_mm
  resources$center_boxes <- reserves$boxes
  if (isTRUE(layout$circular) && any(vapply(requests, function(r)
      "inside" %in% r$regions, logical(1)))) {
    resources$inner_tracks <- ggchord_label_inner_tracks(layout, resources)
    resources$inner_neighbours <- ggchord_label_inner_neighbours(requests, order)
  }
  resources$outer_seeds <- ggchord_label_outer_seeds(requests, layout, resources)
  resources$contour_capacity_search <- attr(resources$outer_seeds, "contour_capacity_search") %||% list()
  layout$contour_capacity_needed <- any(vapply(resources$contour_capacity_search, isTRUE, logical(1)))
  layout$contour_capacity_adjusted <- isTRUE(attr(resources$outer_seeds, "contour_capacity_adjusted"))
  resources$leaders <- data.frame(x0 = numeric(), y0 = numeric(), x1 = numeric(), y1 = numeric())
  solve <- function(sequence, previous = NULL) {
    fixed <- resources
    occupied <- ggchord_text_boxes(data.frame())
    chosen <- vector("list", length(requests))
    # A priority retry changes only the suffix of the greedy order. The
    # original prefix has the same resources, leaders and occupied labels;
    # restore those choices without repeating their candidate searches.
    # A gap trial has its own fixed resources. Within that trial the
    # unchanged prefix is still the same greedy calculation.
    prefix <- 0L
    if (!is.null(previous)) {
      changed <- which(sequence != order)
      prefix <- if (length(changed)) changed[1L] - 1L else length(sequence)
    }
    for (step in seq_along(sequence)) {
      i <- sequence[step]
      request <- requests[[i]]
      if (step <= prefix) {
        candidate <- previous[[i]]
      } else {
        candidate <- NULL
        if (!is.null(gap_cache)) candidate <- ggchord_label_reuse_pick(
          request, layout, fixed, occupied, gap_cache$picks[[ids[i]]])
        if (is.null(candidate)) {
          witness <- if (!is.null(gap_cache)) new.env(parent = emptyenv())
          candidate <- ggchord_label_pick(request, layout, fixed, occupied, witness = witness)
          if (isTRUE(witness$first)) gap_cache$picks[[ids[i]]] <- list(
            inputs = ggchord_label_pick_inputs(request, layout, fixed), winner = candidate)
        }
        if (is.null(candidate$row) && "inside" %in% request$regions &&
            is.finite(ggchord_label_inner_depth(request, sqrt(sum(request$display^2))))) {
          request$allow_deep_inside <- TRUE
          candidate <- ggchord_label_pick(request, layout, fixed, occupied)
        }
      }
      chosen[[i]] <- candidate
      if (NROW(candidate$route)) fixed$leaders <- rbind(fixed$leaders, candidate$route)
      if (center[i]) {
        if (is.null(candidate$row)) {
          hint <- ggchord_label_boundary_hint(candidate$boundary_constraints)
          ggchord_abort(paste0("Required centre label '", ids[i], "' has no legal placement: ",
            candidate$reason, ".", if (length(hint)) paste0(" ", hint)),
            suggestion = hint, call = NULL)
        }
        box <- candidate$box
        padding <- ggchord_annotation_policy(plot)$center_padding / 25.4
        box$ow <- box$ow + padding * 2
        box$oh <- box$oh + padding * 2
        box$xmin <- box$xmin - padding; box$xmax <- box$xmax + padding
        box$ymin <- box$ymin - padding; box$ymax <- box$ymax + padding
        fixed$static_boxes <- ggchord_rbind_fill(list(fixed$static_boxes, box))
      } else if (NROW(candidate$box)) {
        box <- candidate$box
        box$request_id <- ids[i]
        box$allow_overlap <- requests[[i]]$allow_overlap
        occupied <- ggchord_rbind_fill(list(occupied, box))
      }
    }
    chosen
  }
  choices <- solve(order)
  outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
  seeded_outside <- which(vapply(requests, function(r) r$regions[1L] == "outside", logical(1)))
  if (length(outside) && any(vapply(requests[outside], function(r)
      r$regions[1L] != "outside", logical(1)))) {
    proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
    resources$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
    seeded_outside <- outside
    choices <- solve(order)
  }
  greedy <- choices
  coarse_inner <- isTRUE(plot$ggchord$pass0_inner_coarse) || isTRUE(plot$ggchord$probe_scales_only)
  if (!coarse_inner) choices <- ggchord_label_refine_inner(choices, requests, layout, resources)
  refine_again <- FALSE
  unplaced <- which(vapply(choices, function(x) is.null(x$row), logical(1)))
  # Retry blocked requests within their priority group. Perimeter reflow
  # and routing costs above already handle fully placed annotations.
  # Higher priority and required content retain precedence in every arrangement.
  utility <- function(choices) {
    legal <- !vapply(choices, function(x) is.null(x$row), logical(1))
    rank <- vapply(which(legal), function(i)
      match(choices[[i]]$region, requests[[i]]$regions), integer(1))
    route <- vapply(choices, function(x) x$route_cost %||% 0, numeric(1))
    c(sum(legal), -sum(rank), -sum(lengths(lapply(choices, `[[`, "conflicts"))), -sum(route))
  }
  score <- utility(choices)
  for (i in head(order[order %in% unplaced & !center[order] & freedom[order] > 0], 2L)) {
    first <- !center & priority == priority[i] & freedom > 0
    peers <- which(first[order])
    if (length(peers) < 2L || order[peers[1L]] == i) next
    sequence <- order
    sequence[peers] <- c(i, setdiff(order[peers], i))
    trial <- solve(sequence, greedy)
    value <- utility(trial)
    change <- which(value != score)[1L]
    if (!is.na(change) && value[change] > score[change]) {
      choices <- trial
      score <- value
      refine_again <- TRUE
    }
  }
  if (refine_again && !coarse_inner) choices <- ggchord_label_refine_inner(choices, requests, layout, resources)
  if (isTRUE(layout$circular) && !coarse_inner)
    choices <- ggchord_label_recover_radial(choices, requests, layout, resources, order)
  if (!coarse_inner) choices <- ggchord_label_recover_owner_side(choices, requests, layout, resources, order)
  after_outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
  if (!identical(seeded_outside, after_outside))
    choices <- ggchord_label_reflow_outer(choices, requests, layout, resources, order)
  if (isTRUE(layout$circular) && !coarse_inner) {
    choices <- ggchord_label_clear_corridor_routes(choices, requests, layout, resources)
    choices <- ggchord_label_spread_inner_words(choices, requests, layout, resources)
    choices <- ggchord_label_clear_inner_routes(choices, requests, layout, resources, order)
    if (identical(ggchord_annotation_policy(plot)$scenario, "plasmid"))
      choices <- ggchord_label_space_inner_bodies(choices, requests, layout, resources)
    choices <- ggchord_label_compact_outer(choices, requests, layout, resources)
  } else if (isTRUE(layout$circular)) {
    choices <- ggchord_label_compact_outer(choices, requests, layout, resources)
  }
  if (isTRUE(layout$circular) && !coarse_inner)
    choices <- ggchord_label_recover_blocked_exterior(choices, requests, layout, resources)
  # Reflow can remove an authorised overlap. Report the final pair, not
  # either request's superseded position or its earlier conflict list.
  conflicts <- ggchord_label_choice_conflicts(choices, requests)
  for (i in seq_along(choices)) choices[[i]]$conflicts <- conflicts[[i]]

  rendered <- vector("list", length(requests))
  positions <- vector("list", length(requests))
  gap_feedback <- list()
  for (i in seq_along(requests)) {
    request <- requests[[i]]
    selected <- choices[[i]]
    record <- request$record
    fit <- NA_character_
    attachment <- rep(NA_real_, 2L)
    text <- c(x = NA_real_, y = NA_real_, angle = NA_real_)
    if (is.null(selected$row)) {
      strategy <- request$strategy
      if (!identical(unname(selected$rejected["inside"]), "wrap_limit"))
        gap_feedback[[length(gap_feedback) + 1L]] <- ggchord_label_gap_request(request)
      status <- if (identical(strategy$overflow, "hide")) "hidden_overflow" else
        if (identical(strategy$overlap, "hide") &&
            any(selected$rejected %in% c("text_collision", "fixed_resource", "geometry_obstacle"))) "hidden_overlap" else "unplaced"
      region <- renderer <- NA_character_
      reason <- selected$reason
      # A hidden source still contributes its original visual mappings once.
      row <- request$row
      row$.component <- "hidden_label"
      row$label_status <- status
      row$hjust <- row$vjust <- .5
      row$angle <- 0
      rendered[[i]] <- row
    } else {
      geometry <- ggchord_label_resolved_geometry(request, selected, layout, resources)
      rendered[[i]] <- geometry$draw
      if (!is.null(request$collective))
        rendered[[i]] <- ggchord_rbind_fill(list(geometry$draw,
          ggchord_collective_bracket(request, selected$row, resources$metrics, selected$region)))
      attachment <- geometry$attachment
      text <- c(x = selected$row$x, y = selected$row$y, angle = selected$row$angle)
      region <- selected$region
      renderer <- selected$row$.label_renderer
      fit <- selected$fit
      has_conflict <- length(selected$conflicts) > 0L || !is.null(selected$resource_conflict)
      status <- if (has_conflict) "overlap_allowed" else "placed"
      reason <- selected$resource_conflict %||% NA_character_
    }
    record$selected_region <- region
    record$selected_arrangement <- if (is.na(region)) NA_character_ else selected$arrangement
    record$renderer <- renderer
    record$fit_applied <- fit
    record$status <- status
    record$reason_code <- reason
    record$fallback_reason <- if (!is.na(region) && region != request$regions[1L])
      paste(names(selected$rejected), selected$rejected, sep = ":", collapse = ", ") else NA_character_
    record$conflict_owners <- list(unique(vapply(requests[match(selected$conflicts, ids)],
      function(r) r$record$owner_layer, character(1))))
    record$candidate_rejections <- list(selected$rejected)
    if (length(selected$boundary_constraints)) {
      record$boundary_constraints <- list(selected$boundary_constraints)
      record$boundary_rejections <- selected$boundary_hits
      record$evaluated_candidates <- selected$tested
    }
    record$leader_attachment <- list(list(x = attachment[1L], y = attachment[2L], angle = NA_real_))
    record$text_position <- list(as.list(text))
    record$measurement_status <- ggchord_render_context()$status %||% "estimated"
    record$termination_reason <- if (status == "unplaced") reason else "selected"
    if (!is.null(request$collective)) {
      collective <- request$collective
      record$collective_id <- request$record$request_id
      record$collective_size <- length(collective$members)
      record$collective_label <- request$row$label
      record <- ggchord_rbind_fill(lapply(collective$members, function(request_member) {
        member <- request_member$record
        entry <- record
        source <- c("request_id", "entity_id", "placement_unit_id", "source_members", "source_anchor", "display_anchor")
        entry[source] <- member[source]
        entry
      }))
    }
    positions[[i]] <- record
  }
  owners <- vapply(requests, function(r) r$record$owner_layer, character(1))
  for (id in names(groups)) {
    draw <- ggchord_rbind_fill(rendered[owners == id]) %||% ggchord_label_empty()
    layout$layer_geometry[[id]]$domain_label <- ggchord_attach_input_columns(draw, inputs[[id]]$domain_label)
  }
  layout$annotation_positions <- ggchord_rbind_fill(positions)
  if (isTRUE(layout$circular) && !coarse_inner)
    layout$layer_geometry <- ggchord_detour_crossing_leaders(layout$layer_geometry, layout)
  layout$layer_geometry <- ggchord_mark_leader_crossings(layout$layer_geometry, layout,
    resources$backbone_paths)
  layout$annotation_positions$leader_route_status <- NA_character_
  drawn_ids <- layout$annotation_positions$request_id
  collective <- layout$annotation_positions$collective_id
  if (length(collective)) drawn_ids[!is.na(collective)] <- collective[!is.na(collective)]
  for (id in names(groups)) {
    data <- layout$layer_geometry[[id]]$domain_label
    text_hits <- unique(data$request_id[data$.component %in% "leader" & data$.leader_crosses_text %in% TRUE])
    if (length(text_hits) && "leader_route_status" %in% names(data))
      data$leader_route_status[data$.contour_elbow %in% TRUE & data$request_id %in% text_hits] <- "text_unresolved"
    text <- data[data$.component == "text", , drop = FALSE]
    at <- match(drawn_ids, text$request_id)
    keep <- which(!is.na(at))
    if ("leader_route_status" %in% names(text))
      layout$annotation_positions$leader_route_status[keep] <- text$leader_route_status[at[keep]]
    contour <- keep[text$.contour_elbow[at[keep]] %in% TRUE]
    if (length(contour))
      layout$annotation_positions$text_position[contour] <- lapply(at[contour], function(i)
        list(x = text$x[i], y = text$y[i], angle = text$angle[i]))
    lines <- which(data$.component %in% c("leader", "repeat_bracket"))
    if (!length(lines)) next
    for (i in match(text_hits, ids)) if (!is.na(i) && identical(choices[[i]]$region, "inside"))
      gap_feedback[[length(gap_feedback) + 1L]] <- ggchord_label_gap_request(requests[[i]], TRUE)
    leader_fields <- c(".component", "x", "y", "xend", "yend", ".leader_crosses_backbone", ".leader_crosses_text")
    leaders <- split(data[lines, leader_fields, drop = FALSE], data$request_id[lines])
    data$.label_leaders <- unname(leaders[data$request_id])
    layout$layer_geometry[[id]]$domain_label <- data
  }
  layout$plasmid_gap_feedback <- ggchord_rbind_fill(gap_feedback) %||%
    data.frame(placement_unit_id = character(), height_mm = numeric(), crossed = logical())
  layout
}

ggchord_label_boundary_hint <- function(constraints) {
  if (!length(constraints)) return(NULL)
  geometry <- sub("^geometry_", "", grep("^geometry_", constraints, value = TRUE))
  explicit <- sub("^explicit_", "", grep("^explicit_", constraints, value = TRUE))
  hint <- c(
    if (length(geometry)) paste0("Use fit = \"labels\" in the coordinate to include labels beyond ",
      "the geometry-derived ", paste(geometry, collapse = " and "), "."),
    if (length(explicit)) paste0("Review the explicit ", paste(explicit, collapse = " and "), "."),
    if (any(grepl("^(canvas|panel)_", constraints))) "Increase the available canvas.")
  paste(hint, collapse = " ")
}

ggchord_annotation_finish <- function(layout, policy) {
  positions <- layout$annotation_positions
  if (!NROW(positions)) return(invisible(NULL))
  failed <- which(positions$status == "unplaced")
  if (!length(failed)) return(invisible(NULL))
  reason <- table(positions$reason_code[failed])
  total <- paste(names(reason), as.integer(reason), sep = "=", collapse = ", ")
  constraints <- unique(unlist(positions$boundary_constraints[failed], use.names = FALSE))
  suggestion <- ggchord_label_boundary_hint(constraints) %||%
    "Increase the canvas, allow another fallback region, or select fewer labels."
  message <- paste0(length(failed), " annotation request(s) unplaced (", total, "). Examples: ",
    paste(strtrim(head(positions$request_id[failed], 3L), 96L), collapse = ", "),
    ". ", suggestion)
  if (policy$on_failure == "error") ggchord_abort(message,
    class = "ggchord_annotation_error", positions = positions, suggestion = suggestion, call = NULL)
  warning(message, call. = FALSE)
  invisible(NULL)
}
