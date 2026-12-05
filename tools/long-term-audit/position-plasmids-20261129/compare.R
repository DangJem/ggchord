out <- Sys.getenv("GGCHORD_PLASMID_AUDIT", "tools/long-term-audit/position-plasmids-20261129")
pkgload::load_all(Sys.getenv("GGCHORD_BASELINE_SOURCE", "."), quiet = TRUE,
  export_all = FALSE, helpers = FALSE)
library(dplyr)
manifest <- jsonlite::read_json(file.path(out, "manifest.json"))
columns <- function(d, col, default = NA) {
  if (is.null(d[[col]])) rep_len(default, nrow(d)) else d[[col]]
}
font <- function(x) {
  known <- match(as.character(x), c("1", "2", "3", "4"))
  x <- as.character(x)
  x[!is.na(known)] <- c("plain", "bold", "italic", "bold.italic")[known[!is.na(known)]]
  x
}
select_labels <- function(layout) {
  bind_rows(lapply(names(layout$layer_geometry), function(owner) {
    data <- layout$layer_geometry[[owner]]$domain_label
    if (!NROW(data)) return(NULL)
    data$owner <- rep(owner, nrow(data))
    data$fontface <- font(data$fontface)
    data
  }))
}
physical_boxes <- function(row, layout, archived) {
  prepared <- row$.label_boxes[[1L]]
  device_metric <- layout$render_context$units_per_mm * 25.4
  if (NROW(prepared)) {
    box <- prepared
    # Measure the native anchors used by the final grob on the final device.
    # Prepared centres reflect the input metric from the last refinement.
    glyphs <- row$.label_glyphs[[1L]]
    anchors <- if (NROW(glyphs) == NROW(box))
      cbind(glyphs$text_x, glyphs$text_y) else cbind(row$x, row$y)
    box$cx <- box$cx - box$x + anchors[, 1L] / device_metric[1L]
    box$cy <- box$cy - box$y + anchors[, 2L] / device_metric[2L]
    # Only the background and border contribute to the drawn box. Candidate
    # clearance accounts for additional space that isn't painted.
    edge <- if (isTRUE(row$.label_renderer[[1L]] %in% "box")) .47 / 25.4 else 0
    box$ow <- box$w + 2 * edge
    box$oh <- box$h + 2 * edge
    bw <- abs(cos(box$angle)) * box$ow + abs(sin(box$angle)) * box$oh
    bh <- abs(sin(box$angle)) * box$ow + abs(cos(box$angle)) * box$oh
    box$xmin <- box$cx - bw/2; box$xmax <- box$cx + bw/2
    box$ymin <- box$cy - bh/2; box$ymax <- box$cy + bh/2
    return(box)
  }
  sample <- transform(row, text = label, text_x = x / device_metric[1L],
    text_y = y / device_metric[2L], text_angle = angle)
  if (row$renderer %in% "arc") {
    if (archived && isTRUE(is.finite(row$.arc_units[1L]))) {
      return(ggchord:::ggchord_arc_text_layout(sample, units_per_inch = 1, boxes_only = TRUE)$boxes)
    }
    glyphs <- row$.label_glyphs[[1L]]
    if (!NROW(glyphs)) return(NULL)
    sample <- sample[rep(1L, nrow(glyphs)), , drop = FALSE]
    sample$text_x <- glyphs$text_x / device_metric[1L]
    sample$text_y <- glyphs$text_y / device_metric[2L]
    sample$text_angle <- glyphs$text_angle
    sample$text <- glyphs$text
    sample$hjust <- .5
    sample$vjust <- .5
  }
  if (row$.perimeter_callout %in% TRUE && row$role %in% "feature")
    return(ggchord:::ggchord_text_boxes(sample, units_per_inch = 1, box_padding = .47 / 25.4))
  ggchord:::ggchord_text_boxes(sample, units_per_inch = 1)
}
norm_angle <- function(delta) atan2(sin(delta), cos(delta)) * 180 / pi

ink_boxes <- function(box) {
  if (!NROW(box)) return(NULL)
  keep <- is.finite(box$xmin) & is.finite(box$xmax) & is.finite(box$ymin) &
    is.finite(box$ymax) & is.finite(box$angle) & box$w > 0 & box$h > 0
  box[which(keep), , drop = FALSE]
}

attachment_edge <- function(x, y, box, metric) {
  if (NROW(box) != 1L || !is.finite(x) || !is.finite(y)) return(NA_character_)
  dx <- x / (metric[1L] * 25.4) - box$cx
  dy <- y / (metric[2L] * 25.4) - box$cy
  horizontal <- (cos(box$angle) * dx + sin(box$angle) * dy) / box$ow
  vertical <- (-sin(box$angle) * dx + cos(box$angle) * dy) / box$oh
  if (max(abs(horizontal), abs(vertical)) < .25) return("center")
  if (abs(horizontal) >= abs(vertical)) {
    if (horizontal < 0) "left" else "right"
  } else {
    if (vertical < 0) "bottom" else "top"
  }
}

collect <- function(variant, case) {
  layout_file <- file.path(out, variant, paste0(case$slug, ".rds"))
  if (!file.exists(layout_file)) {
    run <- file.path(out, variant, "summary.json")
    rendered <- if (file.exists(run)) tryCatch(jsonlite::read_json(run), error = function(e) NULL)
    row <- rendered[[case$ref]]
    if (is.null(row)) row <- rendered[[case$slug]]
    status <- if (!is.null(row$error)) "error" else "missing"
    message <- if (!is.null(row$error)) as.character(row$error) else NA_character_
    return(list(summary = data.frame(variant, slug = case$slug, reference = case$ref,
      result = status, error = message)))
  }
  l <- readRDS(layout_file)
  metric <- l$render_context$units_per_mm
  all <- select_labels(l)
  if (!NROW(all)) return(list(summary = data.frame(variant, slug = case$slug,
    reference = case$ref, result = "no_label_geometry", error = NA_character_)))
  request <- columns(all, "request_id", paste(all$owner, all$source_row, sep = "/"))
  all$request <- request
  item <- all[all$.component %in% c("text", "hidden_label"), , drop = FALSE]
  item$cut_boundary <- coalesce(columns(item, "cut_boundary", NA_real_),
    columns(item, "boundary", NA_real_))
  pos <- l$annotation_positions
  at <- match(item$request, pos$request_id)
  item$role <- case_when(item$anchor_layer %in% "primers" ~ "primer",
    item$anchor_layer %in% "annotations" ~ "feature",
    !is.na(columns(item, "cut_boundary")) | item$anchor_layer %in% "cuts" ~ "cut",
    TRUE ~ "center")
  item$region <- if (!is.null(pos)) pos$selected_region[at] else case_when(
    item$role == "center" ~ "fixed", item$.label_over_feature %in% TRUE ~ "on_feature",
    item$.perimeter_callout %in% TRUE | item$annotation_side %in% "outer" ~ "outside",
    TRUE ~ "inside")
  item$renderer <- columns(item, ".label_renderer", case_when(
    item$.ggchord_composite_label %in% TRUE ~ "site",
    is.finite(item$.arc_units) ~ "arc",
    item$.perimeter_callout %in% TRUE & item$role == "feature" ~ "box",
    TRUE ~ "text"))
  item$source_anchor <- if (!is.null(pos)) vapply(pos$source_anchor[at], function(x)
    if (is.null(x$pos)) NA_real_ else as.numeric(x$pos)[1L], numeric(1)) else item$anchor_position
  item$entity <- coalesce(as.character(columns(item, "feature_id")),
    as.character(columns(item, "anchor_entity_id")),
    if (!is.null(pos)) as.character(pos$entity_id[at]) else rep(NA_character_, nrow(item)))
  item$label_key <- case_when(item$role == "cut" ~ paste("cut", columns(item, "cut_boundary")),
    item$role == "center" ~ "center", TRUE ~ paste(item$role, coalesce(item$entity, item$label)))
  item$original_text <- columns(item, "label_text_original", item$label)
  item$original_text <- coalesce(item$original_text, item$label)
  item$key <- paste(item$label_key, item$original_text, sep = " | ")
  item$visible <- item$.component == "text" & !is.na(item$label) & nzchar(item$label)
  item$status <- if (is.null(pos)) item$label_status else pos$status[at]
  item$rendered_radial_mm <- sqrt((item$x / metric[1L])^2 + (item$y / metric[2L])^2)
  item$anchor_radial_mm <- sqrt((item$anchor_x / metric[1L])^2 + (item$anchor_y / metric[2L])^2)
  item$angular_deviation_deg <- norm_angle(atan2(item$y / metric[2L], item$x / metric[1L]) -
    atan2(item$anchor_y / metric[2L], item$anchor_x / metric[1L]))
  item$perimeter_layout <- columns(item, "label_layout")
  if (!is.null(pos)) item$perimeter_layout <- coalesce(as.character(item$perimeter_layout),
    as.character(pos$selected_arrangement[at]))
  item$outer_track <- columns(item, "outer_track")
  item$outer_slot <- columns(item, "outer_slot")
  item$attachment_edge_saved <- columns(item, "label_connection_side")
  item$leader_route_status <- if (!is.null(pos)) pos$leader_route_status[at] else rep(NA_character_, nrow(item))
  item$cut_boundary <- columns(item, "cut_boundary")
  circumference <- l$sequence_reference$lens[1L]
  item$cut_source_exact <- item$role == "cut" & !is.na(item$source_anchor) &
    !is.na(item$cut_boundary) & item$source_anchor %% circumference == item$cut_boundary %% circumference

  actual_line <- all[all$.component %in% "leader" &
    is.finite(all$x) & is.finite(all$y) & is.finite(all$xend) & is.finite(all$yend), , drop = FALSE]
  actual_line$length_mm <- sqrt(((actual_line$xend - actual_line$x) / metric[1])^2 +
    ((actual_line$yend - actual_line$y) / metric[2])^2)
  actual_line <- actual_line[actual_line$length_mm > 1e-8, , drop = FALSE]
  paths <- actual_line |>
    group_by(request) |>
    summarise(leader_mm = sum(length_mm), leader_segments = n(),
      leader_text_flag = any(.leader_crosses_text %in% TRUE),
      leader_backbone_flag = any(.leader_crosses_backbone %in% TRUE),
      label_end_x = last(xend), label_end_y = last(yend),
      radial_exit_deg = {
        base <- c(first(x) / metric[1L], first(y) / metric[2L])
        dir <- c(first(xend - x) / metric[1L], first(yend - y) / metric[2L])
        angle <- abs(sum(base * dir) / sqrt(sum(base^2) * sum(dir^2)))
        acos(pmin(1, angle)) * 180 / pi
      }, .groups = "drop")

  # Compare the footprints on the same device without rebuilding the plot.
  ragg::agg_png(tempfile(fileext = ".png"), width = case$width, height = case$height,
    units = "in", res = case$dpi, background = case$background)
  on.exit(grDevices::dev.off())
  box <- lapply(seq_len(nrow(item)), function(i) if (item$visible[i])
    ink_boxes(physical_boxes(item[i, , drop = FALSE], l, archived = variant == "old")))
  box_ids <- which(vapply(box, NROW, integer(1L)) > 0L)
  unknown_ink <- setdiff(which(item$visible), box_ids)
  overlap <- lapply(box_ids, function(i) {
    edges <- lapply(box_ids[box_ids > i], function(j) {
      if (ggchord:::ggchord_boxes_overlap_any(box[[i]], box[[j]])) c(i, j)
    })
    do.call(rbind, edges)
  })
  overlap <- do.call(rbind, overlap)
  crosses_text <- vapply(seq_len(nrow(item)), function(i) {
    row <- actual_line[actual_line$request == item$request[i], , drop = FALSE]
    if (!NROW(row)) return(FALSE)
    ink <- bind_rows(box[setdiff(box_ids, i)])
    scale <- 25.4 * metric
    segment <- data.frame(x0 = row$x / scale[1L], y0 = row$y / scale[2L],
      x1 = row$xend / scale[1L], y1 = row$yend / scale[2L])
    hit <- NROW(ink) > 0L && ggchord:::ggchord_inner_leader_hits(segment, ink)
    if (!hit && length(setdiff(unknown_ink, i))) return(NA)
    hit
  }, logical(1))

  item <- left_join(item, paths, by = "request")
  item$leader_hits_other_drawn_text <- crosses_text
  item$glyph_boxes <- vapply(box, NROW, integer(1))
  item$glyph_boxes[unknown_ink] <- NA_integer_
  item$ink_status <- ifelse(!item$visible, "not_drawn",
    ifelse(is.na(item$glyph_boxes), "unknown", "measured"))
  item$attachment_edge_measured <- vapply(seq_len(nrow(item)), function(i) {
    if (!(item$region[i] %in% "outside")) return(NA_character_)
    attachment_edge(item$label_end_x[i], item$label_end_y[i], box[[i]], metric)
  }, character(1L))
  item$variant <- variant
  item$slug <- case$slug
  item$reference <- case$ref
  item$first_leg_radial_dev_deg <- item$radial_exit_deg
  leader_cross <- ggchord:::ggchord_crossing_leader_pairs(
    data.frame(x1 = actual_line$x, y1 = actual_line$y, x2 = actual_line$xend, y2 = actual_line$yend),
    match(actual_line$request, item$request))
  axis <- l$axis_geometry
  axis_text <- axis[axis$.component %in% c("text", "arc_text") & !is.na(axis$label), , drop = FALSE]
  axis_labels <- unique(coalesce(columns(axis_text, ".axis_label"), axis_text$label))
  axis_endpoints <- unique(coalesce(columns(axis_text, ".axis_label"), axis_text$label)[axis_text$is_endpoint %in% TRUE])
  axis_ink <- ink_boxes(ggchord:::ggchord_text_boxes(transform(axis_text,
    text = label, text_x = x / (metric[1L] * 25.4), text_y = y / (metric[2L] * 25.4),
    text_angle = angle), units_per_inch = 1))
  endpoint_text <- axis_text[axis_text$is_endpoint %in% TRUE, , drop = FALSE]
  endpoint_ink <- ink_boxes(ggchord:::ggchord_text_boxes(transform(endpoint_text,
    text = label, text_x = x / (metric[1L] * 25.4), text_y = y / (metric[2L] * 25.4),
    text_angle = angle), units_per_inch = 1))
  item$hits_axis_text <- item$hits_axis_endpoint <- rep(FALSE, nrow(item))
  item$hits_axis_text[unknown_ink] <- item$hits_axis_endpoint[unknown_ink] <- NA
  if (NROW(axis_ink)) item$hits_axis_text[box_ids] <- vapply(box[box_ids],
    ggchord:::ggchord_boxes_overlap_any, logical(1L), other = axis_ink)
  if (NROW(endpoint_ink)) item$hits_axis_endpoint[box_ids] <- vapply(box[box_ids],
    ggchord:::ggchord_boxes_overlap_any, logical(1L), other = endpoint_ink)
  body_lanes <- unique(l$layer_geometry$annotations$gene_poly$lane)
  body_lanes <- body_lanes[is.finite(body_lanes)]
  if (!length(body_lanes) && NROW(l$body_positions))
    body_lanes <- unique(na.omit(l$body_positions$position_lane[l$body_positions$owner_layer == "annotations"]))
  region <- function(where) sum(item$role %in% "feature" & item$region %in% where & item$visible)
  cut <- item$role == "cut" & item$visible
  outer <- item$region %in% "outside" & item$visible
  med <- function(values) if (any(is.finite(values))) median(values, na.rm = TRUE) else NA_real_
  top <- function(values) if (any(is.finite(values))) max(values, na.rm = TRUE) else NA_real_
  summary <- data.frame(variant, slug = case$slug, reference = case$ref,
    result = if (all(item$visible)) "drawn" else "incomplete", error = NA_character_,
    ring_radius_mm = l$backbone_bounds$center[1L] / metric[1L], lanes = length(body_lanes),
    requests = nrow(item), drawn = sum(item$visible), redraw_converged = l$render_context$converged,
    feature_on = region("on_feature"), feature_inside = region("inside"), feature_outside = region("outside"),
    cut_drawn = sum(cut), cut_anchored = sum(item$cut_source_exact[cut]),
    cut_median_mm = med(item$leader_mm[cut]), cut_longest_mm = top(item$leader_mm[cut]),
    outside_median_mm = med(item$leader_mm[outer]), outside_longest_mm = top(item$leader_mm[outer]),
    inside_median_radial_exit_deg = med(item$radial_exit_deg[item$region %in% "inside"]),
    strict_leader_pairs = nrow(leader_cross), unknown_ink_records = length(unknown_ink),
    drawn_text_box_pairs = if (length(unknown_ink)) NA_integer_ else NROW(overlap),
    leader_hits_drawn_text = sum(crosses_text),
    annotation_hits_axis = sum(item$hits_axis_text),
    annotation_hits_axis_endpoints = sum(item$hits_axis_endpoint),
    axis_labels = paste(axis_labels, collapse = " | "), axis_endpoints = paste(axis_endpoints, collapse = " | "),
    perimeter_arrangements = paste(sort(unique(item$perimeter_layout[outer])), collapse = " | "),
    outside_attachment_edges = paste(names(table(item$attachment_edge_measured[outer])),
      table(item$attachment_edge_measured[outer]), sep = "=", collapse = " | "))
  fields <- c("variant", "slug", "reference", "key", "role", "region", "renderer", "entity", "source_row",
    "source_anchor", "cut_boundary", "cut_source_exact", "original_text", "label", "size", "fontface",
    "label_order", "glyph_boxes", "ink_status", "rendered_radial_mm", "anchor_radial_mm", "angular_deviation_deg",
    "leader_mm", "leader_segments", "first_leg_radial_dev_deg", "leader_hits_other_drawn_text",
    "leader_text_flag", "leader_backbone_flag", "leader_route_status", "perimeter_layout", "outer_track",
    "outer_slot", "attachment_edge_saved", "attachment_edge_measured",
    "hits_axis_text", "hits_axis_endpoint", "status", "visible")
  list(summary = summary, labels = item[, intersect(fields, names(item)), drop = FALSE])
}
requested <- commandArgs(trailingOnly = TRUE)
variants <- if (length(requested)) unique(c("old", requested)) else c("old", "before", "matched", "after")
tables <- lapply(variants, function(variant) lapply(manifest, function(case) collect(variant, case)))
summaries <- bind_rows(lapply(tables, function(items) bind_rows(lapply(items, `[[`, "summary"))))
labels <- bind_rows(lapply(tables, function(items) bind_rows(lapply(items, `[[`, "labels"))))
write.csv(summaries, file.path(out, "comparison-summary.csv"), row.names = FALSE, na = "")
write.csv(labels, file.path(out, "comparison-labels.csv"), row.names = FALSE, na = "")
old <- filter(labels, variant == "old") |> select(-variant, -reference)
fields <- intersect(c("role", "region", "renderer", "source_anchor", "size", "fontface", "label_order",
  "source_row", "visible", "rendered_radial_mm", "anchor_radial_mm", "angular_deviation_deg", "leader_mm",
  "first_leg_radial_dev_deg", "leader_hits_other_drawn_text", "perimeter_layout", "ink_status",
  "outer_slot", "attachment_edge_saved", "attachment_edge_measured",
  "hits_axis_text", "hits_axis_endpoint"), names(labels))
for (variant in setdiff(variants, "old")) {
  compared <- filter(labels, .data$variant == .env$variant) |>
    select(slug, key, all_of(fields))
  joined <- full_join(select(old, slug, key, all_of(fields)), compared, by = c("slug", "key"),
    suffix = c("_old", "_current"), relationship = "one-to-one")
  write.csv(joined, file.path(out, paste0("comparison-old-", variant, ".csv")), row.names = FALSE, na = "")
}
