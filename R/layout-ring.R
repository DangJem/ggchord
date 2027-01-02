#' Configure a Circular ring
#'
#' @param id Ring ID or NULL for shared defaults.
#' @param radius Radius in reference layout units.
#' @param gap Clearance in mm to the next inner ring.
#' @param start_angle Initial ray in degrees using the Circular convention.
#' @param angular_gap Angular gap in degrees.
#' @param length_mode Display length allocation mode: `"proportional"` (shared
#'   rate across the ring), `"equal"` (equal span per sequence), or `"group"`
#'   (shared proportional rate within each `group_by` group and independent
#'   normalization across groups).
#' @param align Start ray or a source anchor.
#' @param anchor Table identifying one seq_id or instance_id and pos, with optional angle.
#' @return A ring layout declaration.
#' @examples
#' refs <- data.frame(seq_id = c("A", "B"), length = c(20, 30))
#' ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() + layout_ring("B", start_angle = 45) +
#'   coord_circular(rings = "sequences")
#' @export
layout_ring <- function(id = NULL, radius = NULL, gap = NULL, start_angle = NULL,
    angular_gap = NULL, length_mode = NULL, align = NULL, anchor = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(id)) ggchord_check_layer_id(id)
  scalar <- function(x, name, min = -Inf, strict = FALSE) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < min || (strict && x == min))) ggchord_stop("Invalid ring ", name)
    x
  }
  if (!is.null(gap)) {
    gap <- ggchord_physical_mm(gap, "ring gap", TRUE)
    if (length(gap) != 1L) ggchord_stop("Ring gap must be scalar")
  }
  if (!is.null(length_mode)) length_mode <- ggchord_match_choice(length_mode,
    c("proportional", "equal", "group"), "ring length_mode")
  if (!is.null(anchor)) {
    if (!is.data.frame(anchor) || nrow(anchor) != 1L || !"pos" %in% names(anchor) ||
        !any(c("seq_id", "instance_id") %in% names(anchor)))
      ggchord_stop("Specify one ring source anchor")
    scalar(anchor$pos, "anchor pos", 0, FALSE)
    scalar(anchor$angle, "anchor angle")
    align <- align %||% "anchor"
  }
  if (!is.null(align)) align <- ggchord_match_choice(align, c("start", "anchor"), "ring align")
  if ((identical(align, "anchor") && is.null(anchor)) ||
      (!is.null(anchor) && (!identical(align, "anchor") || !is.null(start_angle))))
    ggchord_stop("An anchor-aligned ring requires one anchor and excludes start_angle")
  structure(list(id = id, radius = scalar(radius, "radius", 0, TRUE), gap = gap,
    start_angle = scalar(start_angle, "start_angle"), angular_gap = scalar(angular_gap, "angular_gap", 0),
    length_mode = length_mode, align = align, anchor = anchor), class = "ggchord_ring_layout")
}

#' @export
ggplot_add.ggchord_ring_layout <- function(object, plot, ...) {
  if (!inherits(plot, "ggchord") || inherits(plot, "ggchord_fusion"))
    ggchord_stop("Add layout_ring() to a Circular plot")
  key <- object$id %||% ""
  entries <- plot$ggchord$ring_layouts %||% list()
  index <- which(vapply(entries, function(x) identical(x$id %||% "", key), logical(1)))
  if (!length(index)) entries[[length(entries) + 1L]] <- object else {
    old <- entries[[index]]
    for (field in setdiff(names(object), "id")) if (!is.null(object[[field]])) {
      if (!is.null(old[[field]]) && !identical(old[[field]], object[[field]]))
        ggchord_stop("Conflicting ring setting ", field, " for ", key)
      old[field] <- object[field]
    }
    entries[[index]] <- old
  }
  plot$ggchord$ring_layouts <- entries
  plot
}

ggchord_ring_settings <- function(plot, layout, ids, keys, windows) {
  mode <- plot$coordinates$rings %||% "single"
  rings <- switch(mode, groups = layout$groups$seq_group_id, sequences = keys, single = NULL)
  if (mode == "groups" && is.null(rings)) ggchord_stop("Group rings require group_by")
  if (mode == "single" && length(unique(ids)) != 1L && inherits(plot$facet, "FacetNull"))
    ggchord_stop("coord_circular(single) requires one reference per panel")
  if (mode == "single") {
    if (length(plot$ggchord$ring_layouts)) ggchord_stop("layout_ring() requires explicit multiple-ring mode")
    return(layout)
  }
  if (!is.null(windows$ring_id) && !identical(as.character(windows$ring_id), as.character(rings)))
    ggchord_stop("Window ring_id conflicts with Circular ring selection")
  ring_ids <- unique(rings)
  shared <- list()
  local <- list()
  for (entry in plot$ggchord$ring_layouts) {
    options <- Filter(Negate(is.null), entry[setdiff(names(entry), "id")])
    if (is.null(entry$id)) shared <- options else {
      if (!entry$id %in% ring_ids) ggchord_stop("Unknown ring ", entry$id)
      local[[entry$id]] <- options
    }
  }
  layout$ring_ids <- setNames(rings, keys)
  layout$ring_settings <- setNames(lapply(ring_ids, function(id) {
    opt <- shared
    opt[names(local[[id]])] <- local[[id]]
    opt
  }), ring_ids)
  for (ring in ring_ids) {
    keys <- names(layout$ring_ids)[layout$ring_ids == ring]
    setting <- layout$ring_settings[[ring]]
    if (!is.null(setting$angular_gap)) layout$gap[keys] <- setting$angular_gap / 360
  }
  layout
}

# Reserve the visible backbone, feature and track envelopes before choosing
# unlocked radii. This calculation is repeated at the active physical metric.
ggchord_ring_radii <- function(plot, arrangement, seqs, radius) {
  rings <- arrangement$ring_ids[seqs]
  order <- unique(rings)
  settings <- arrangement$ring_settings
  if (!length(order)) return(radius)
  metric <- ggchord_units_per_mm()
  estimate <- setNames(lapply(order, function(id) c(inside = 1, outside = 1)), order)
  # Include explicit backbone thickness/linewidth and interval feature clearance
  for (layer in plot$layers) {
    type <- layer$ggchord_type %||% ""
    p <- layer$ggchord_params
    if (identical(type, "seq") && !identical(p$seq_style, "none")) {
      stroke <- max(c(0, as.numeric(layer$aes_params$linewidth %||% 0.9)), na.rm = TRUE)
      thick <- if (p$seq_style %in% c("double", "band"))
        max(c(0, unlist(p$seq_thickness_mm, use.names = FALSE)), na.rm = TRUE) else 0
      half_mm <- (thick + stroke) / 2
      for (ring in order) {
        estimate[[ring]]["inside"] <- max(estimate[[ring]]["inside"], 1 + half_mm)
        estimate[[ring]]["outside"] <- max(estimate[[ring]]["outside"], 1 + half_mm)
      }
    } else if (identical(type, "gene_poly")) {
      thick <- max(c(0, unlist(p$feature_mm %||% 2, use.names = FALSE)), na.rm = TRUE)
      feat_mm <- thick + 1
      for (ring in order) {
        estimate[[ring]]["inside"] <- max(estimate[[ring]]["inside"], 1 + feat_mm)
        estimate[[ring]]["outside"] <- max(estimate[[ring]]["outside"], 1 + feat_mm)
      }
    }
  }
  for (id in names(plot$ggchord$track_bands)) {
    entry <- plot$ggchord$track_entries[[id]]
    band <- plot$ggchord$track_bands[[id]]
    for (ring in order) {
      if (length(entry$selected_rings) && !ring %in% entry$selected_rings) next
      local <- band
      patch <- entry$ring_layouts[[ring]]
      local[names(patch)] <- patch
      side <- if (local$side %in% c("inside", "negative")) "inside" else "outside"
      dims <- ggchord_track_band_dimensions(local, seqs, plot)
      sel <- rings == ring
      native_mm <- if (metric > 0) (dims$width$native[sel] + dims$gap$native[sel]) / metric else 0
      extent <- max(dims$width$mm[sel] + dims$gap$mm[sel] + native_mm)
      estimate[[ring]][side] <- estimate[[ring]][side] + extent
    }
  }
  values <- setNames(numeric(length(order)), order)
  values[1L] <- settings[[order[1L]]]$radius %||% radius[seqs[1L]]
  for (i in seq_along(order)) {
    id <- order[i]
    if (i == length(order)) {
      if (!is.null(settings[[id]]$gap)) ggchord_stop("Innermost ring has no following gap")
      next
    }
    inner <- order[i+1L]
    gap <- settings[[id]]$gap %||% if (is.null(arrangement$group_gap)) 2 else
      if (is.null(names(arrangement$group_gap))) arrangement$group_gap else
        if (id %in% names(arrangement$group_gap)) arrangement$group_gap[[id]] else 2
    req_mm <- estimate[[id]][["inside"]] + gap + estimate[[inner]][["outside"]]
    maximum <- values[i] - req_mm * metric
    values[i+1L] <- settings[[inner]]$radius %||% maximum
    if (values[i+1L] > maximum + 1e-8 || values[i+1L] <= 0)
      ggchord_stop("Ring '", id, "' (r=", round(values[i], 3), ") and '", inner,
        "' (r=", round(values[i+1L], 3), ") cannot fit required radial clearance of ",
        round(req_mm, 2), " mm (inside=", round(estimate[[id]][["inside"]], 2),
        ", gap=", round(gap, 2), ", outside=", round(estimate[[inner]][["outside"]], 2),
        ") at this output size")
  }
  for (id in order) if (values[[id]] <= estimate[[id]][["inside"]] * metric)
    ggchord_stop("Ring '", id, "' (r=", round(values[[id]], 3),
      ") has insufficient inner radius for ", round(estimate[[id]][["inside"]], 2), " mm")
  setNames(unname(values[rings]), seqs)
}
