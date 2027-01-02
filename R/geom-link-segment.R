#' Draw oriented interval-to-interval segments
#'
#' Connect paired ascending closed intervals (`seq_id`, `start`, `end`,
#' `seq_id2`, `start2`, `end2`) using explicit direction evidence (`strand` and
#' `strand2`, or `direction`).
#'
#' - On **1D reference-path coordinates** ([coord_collinear()],
#'   [coord_circular()], [coord_chord()], [coord_spokes()], [coord_sankey()]),
#'   draws two directed boundary paths per link: parallel non-crossing boundaries
#'   for forward relationships, and an X-shaped crossing for inversions on
#'   co-oriented backbones.
#' - On **[coord_matrix()]**, draws a 1D oriented alignment diagonal (or a
#'   piecewise polyline merging X/Y `interval_scale` knots in a shared parameter
#'   space) representing linear endpoint correspondence (not a base-by-base
#'   CIGAR path).
#'
#' @param mapping Aesthetic mapping from `aes()` specifying `seq_id`, `start`,
#'   `end`, `seq_id2`, `start2`, `end2`, and explicit direction (`strand` +
#'   `strand2` or `direction`), plus optional line aesthetics (`colour`,
#'   `linewidth`, `linetype`, `alpha`).
#' @param data An interval-link table (such as [as_ggchord_link()] with
#'   `kind = "interval"`) or a function supplying one.
#' @param stat Use `"identity"` to preserve each observed link.
#' @param position `"identity"` or [position_offset_ends()] on reference-path
#'   coordinates.
#' @param ... Named line aesthetics and skeleton route controls (`curvature`,
#'   `bulge`, `side`, `arc_scale`).
#' @param location_type,location_type2 Cell anchor conventions for interval
#'   boundaries (defaults to `c("start", "end")`).
#' @param route Skeleton coordinate routing: `"curve"` (default), `"straight"`,
#'   or `"radial"` (for multi-ring circular layouts).
#' @param crossing Policy for crossing intermediate rings on radial routes.
#' @param gap Nonnegative clearance in mm from backbones on skeleton coordinates.
#' @param avoid Boundary-level obstacle clearance on skeleton coordinates:
#'   `"none"` (default) or `"uniform"`.
#' @param na.rm Suppress warnings for missing observations.
#' @param show.legend Logical or named logical for legend key contribution.
#' @param inherit.aes Whether to inherit plot mappings.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID.
#' @return A ggplot2 layer for addition to a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' # Matrix diagonal segments (forward & inversion)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_segment(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, colour = identity_pct),
#'     data = links
#'   ) +
#'   layout_matrix(x_order = "A", y_order = "B") +
#'   coord_matrix(ratio = 1)
#'
#' # Collinear dual-boundary segments (parallel forward + X-shaped inversion)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_link_segment(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, colour = strand2),
#'     data = links
#'   ) +
#'   coord_collinear()
geom_link_segment <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL,
    route = "curve", crossing = "auto", gap = 0.4, avoid = "none",
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  caller <- "geom_link_segment()"
  route_explicit <- !missing(route)
  crossing_explicit <- !missing(crossing)
  gap_explicit <- !missing(gap)
  avoid_explicit <- !missing(avoid)
  declared_pos <- !missing(position)
  if (!ggchord_identity_stat(stat)) ggchord_stop(caller, ": use an identity Stat")
  route <- ggchord_match_arg(route, c("curve", "straight", "radial"))
  crossing <- ggchord_match_choice(crossing, c("auto", "allow", "avoid", "error"), "crossing")
  if (route != "radial" && crossing != "auto") ggchord_stop(caller, ": crossing requires route = 'radial'")
  avoid <- ggchord_match_arg(avoid, c("none", "uniform"))
  explicit_params <- c(
    if (route_explicit) "route",
    if (crossing_explicit) "crossing",
    if (gap_explicit) "gap",
    if (avoid_explicit) "avoid",
    if (declared_pos) "position"
  )
  position <- ggchord_as_feature_position(position, caller, allowed = "link_endpoints")
  gap_mm <- ggchord_physical_mm(gap, "geom_link_segment(): gap", TRUE)
  raw_dots <- list(...)
  route_keys <- intersect(names(raw_dots), c("curvature", "bulge", "side", "arc_scale"))
  explicit_params <- union(explicit_params, route_keys)
  dots <- ggchord_colour_dots(raw_dots, caller)
  controls <- ggchord_link_route(route, dots, caller)
  dots <- controls$dots
  controls$dots <- NULL
  controls$crossing <- crossing
  loc1 <- ggchord_location_type(location_type, interval = TRUE)
  loc2 <- ggchord_location_type(location_type2 %||% location_type, interval = TRUE)
  controls$location_type <- loc1
  controls$location_type2 <- loc2
  ggchord_check_geom_params(dots, GeomChordLinkLine, caller)

  layer <- ggplot2::layer(
    data = data.frame(x = numeric(), y = numeric(), group = integer()),
    mapping = aes(x = x, y = y, group = group),
    geom = GeomChordLinkLine, stat = "identity", position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes, check.aes = FALSE,
    params = c(list(na.rm = na.rm), dots)
  )
  layer$ggchord_type <- "link_segment"
  layer$ggchord_params <- list(
    id = id,
    type = "link_segment",
    route = controls,
    link_type = if (controls$route == "straight") "straight" else "curve",
    link_gap = if (gap_explicit) NULL else 0,
    front_gap_mm = gap_mm,
    gap_explicit = gap_explicit,
    link_avoid = avoid,
    feature_position = position,
    position_explicit = declared_pos,
    location_type = loc1,
    location_type2 = loc2,
    physical_layout = TRUE,
    explicit_params = explicit_params
  )
  ggchord_capture_layer_input(layer, data, mapping,
    c("seq_id", "start", "end", "seq_id2", "start2", "end2",
      "strand", "strand2", "direction", "row_id", "row_id2", ggchord_fusion_link_roles))
}

# Peer skeleton-coordinate geometry builder for geom_link_segment().
# Directly builds two directed boundary curves per link without constructing
# ribbon polygons or end caps; shares interval projection, direction parsing,
# obstacle clearance, and curve routing helpers with Ribbon & Link Line.
ggchord_link_segment_geometry <- function(data, params, layout, plot) {
  caller <- "geom_link_segment()"
  if (is.null(data) || !nrow(data)) {
    return(data.frame(x = numeric(), y = numeric(), group = integer(),
      source_row = integer(), .component = character(), stringsAsFactors = FALSE))
  }
  ggchord_require_columns(data, c("seq_id", "start", "end", "seq_id2", "start2", "end2"), caller)
  ggchord_validate_position_controls(data, character(), caller)
  aggregated <- ggchord_link_is_summary(data)
  if (any(aggregated)) ggchord_stop(caller, ": aggregated intervals cannot be drawn with geom_link_segment()",
    ggchord_input_rows(aggregated))
  direction <- ggchord_reference_direction(data, caller)
  if (anyNA(direction)) ggchord_stop(caller, ": missing link direction (supply strand/strand2 or direction)",
    ggchord_input_rows(is.na(direction)))

  ref <- layout$sequence_reference
  seqs <- layout$seqs
  collinear <- isTRUE(layout$collinear)
  domain_types <- layout$domain_type %||% ref$domain_type
  ggchord_check_interval_domain(data, domain_types, caller)

  keep <- which(as.character(data$seq_id) %in% seqs & as.character(data$seq_id2) %in% seqs)
  if (!length(keep)) {
    return(data.frame(x = numeric(), y = numeric(), group = integer(),
      source_row = integer(), .component = character(), stringsAsFactors = FALSE))
  }

  loc1 <- params$location_type %||% c("start", "end")
  loc2 <- params$location_type2 %||% c("start", "end")
  route <- params$route
  offsets <- ggchord_connection_offsets(params, seqs, layout$display_instances,
    layout$complete_display_instances, layout$complete_reference_ids)
  normal_mm <- ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates))
  gap_mm_default <- if (isTRUE(params$gap_explicit)) params$front_gap_mm else 0
  base_clearance <- ggchord_backbone_clearance(plot, seqs)

  q_ids <- as.character(data$seq_id[keep])
  s_ids <- as.character(data$seq_id2[keep])
  q_proj <- ggchord_project_interval(data$start[keep], data$end[keep], q_ids, ref, loc1)
  s_proj <- ggchord_project_interval(data$start2[keep], data$end2[keep], s_ids, ref, loc2)
  dirs <- direction[keep]

  pieces <- vector("list", length(keep) * 2L)
  out_idx <- 0L
  grp_id <- 0L

  if (collinear) {
    if (identical(route$route, "radial")) ggchord_stop(caller, ": radial routes require Circular rings")
    if (isTRUE(route$explicit_side) && any(ref$y[q_ids] != ref$y[s_ids])) {
      ggchord_stop(caller, ": side and arc_scale require same-row arcs")
    }
    vertical <- identical(ref$normal_axis, "x")
    along_mm <- ggchord_units_per_mm(if (vertical) "y" else "x")
    bend_strength <- ggchord_connection_bend(route)
    seq_spans <- unname(ref$display_lens %||% ref$lens) *
      vapply(names(ref$lens), ggchord_collinear_scale, numeric(1), ref = ref)
    max_span <- max(seq_spans, 1e-6)

    make_pt <- function(u_pos, id, dest_id, end_role) {
      dir_y <- sign(ref$y[dest_id] - ref$y[id])
      if (dir_y == 0) dir_y <- if (identical(route$side, "negative")) -1 else 1
      g_mm <- if (length(gap_mm_default) == 1L) gap_mm_default else unname(gap_mm_default[id]) %||% 0
      g <- ggchord_ribbon_base_gap(base_clearance, id, dir_y, normal_mm, g_mm)
      if (!identical(params$link_avoid %||% "none", "none")) {
        g <- ggchord_collinear_gap_profile(u_pos, id, dir_y, layout$obstacles,
          params$link_avoid, g)
      }
      x <- ggchord_collinear_x(u_pos, id, ref)
      y <- unname(ref$y[id]) + dir_y * g
      if (isTRUE(layout$defer_connection_bend)) c(x, y) else
        ggchord_bend_front(id, x, y, ref, offsets[[end_role]][[id]], normal_mm, along_mm)[1L, ]
    }

    for (j in seq_along(keep)) {
      src_i <- keep[j]
      qi <- q_ids[j]; si <- s_ids[j]
      s_dir <- dirs[j]
      # Forward: (start -> start2) & (end -> end2); Reverse: (start -> end2) & (end -> start2)
      pairs <- if (s_dir > 0) {
        list(c(q_proj$start[j], s_proj$start[j]), c(q_proj$end[j], s_proj$end[j]))
      } else {
        list(c(q_proj$start[j], s_proj$end[j]), c(q_proj$end[j], s_proj$start[j]))
      }
      same_row <- ref$y[qi] == ref$y[si]
      for (pr in pairs) {
        q_pt <- make_pt(pr[1L], qi, si, "query")
        s_pt <- make_pt(pr[2L], si, qi, "subject")
        if (identical(params$link_type, "straight") && !same_row) {
          xy <- rbind(q_pt, s_pt)
        } else {
          outside <- ggchord_outside_controls(route, layout$sequence_layout, c(qi, si), q_pt, s_pt)
          controls <- if (same_row) {
            arc_sign <- if (identical(route$side, "negative")) -1 else 1
            span <- abs(q_pt[1L] - s_pt[1L])
            arc_scale <- route$arc_scale %||% "linear"
            rise <- switch(arc_scale,
              sqrt = sqrt(span / max_span) * max_span * bend_strength,
              fixed = max_span * bend_strength,
              span * bend_strength)
            list(q_pt + c(0, arc_sign * rise), s_pt + c(0, arc_sign * rise))
          } else outside %||% list(
            c(q_pt[1L], q_pt[2L] + (s_pt[2L] - q_pt[2L]) * bend_strength),
            c(s_pt[1L], s_pt[2L] + (q_pt[2L] - s_pt[2L]) * bend_strength)
          )
          xy <- bezier_pts(q_pt, s_pt, controls[[1L]], controls[[2L]], n = 50L)
        }
        grp_id <- grp_id + 1L
        out_idx <- out_idx + 1L
        pieces[[out_idx]] <- data.frame(
          x = xy[, 1L], y = xy[, 2L], group = grp_id, source_row = src_i,
          .component = "segment", stringsAsFactors = FALSE
        )
      }
    }
  } else {
    if (isTRUE(route$explicit_side)) {
      ggchord_stop(caller, ": side and arc_scale apply to same-row arcs in coord_collinear()")
    }
    curvature <- route$curvature %||% 0.5
    radial <- identical(route$route, "radial")
    if (radial && (!isTRUE(layout$circular) || is.null(layout$seq_ring))) {
      ggchord_stop(caller, ": radial routes require a multiple-ring Circular layout")
    }

    make_circ_pt <- function(u_pos, id, end_role) {
      g_mm <- if (length(gap_mm_default) == 1L) gap_mm_default else unname(gap_mm_default[id]) %||% 0
      g <- g_mm * normal_mm
      if (!identical(params$link_avoid %||% "none", "none")) {
        g <- ggchord_gap_profile(u_pos, id = id, obstacles = layout$obstacles,
          avoid = params$link_avoid, close_gap = g)
      }
      ggchord_track_point(u_pos, id, g, offsets[[end_role]][[id]], layout)[1L, ]
    }

    for (j in seq_along(keep)) {
      src_i <- keep[j]
      qi <- q_ids[j]; si <- s_ids[j]
      s_dir <- dirs[j]
      pairs <- if (s_dir > 0) {
        list(c(q_proj$start[j], s_proj$start[j]), c(q_proj$end[j], s_proj$end[j]))
      } else {
        list(c(q_proj$start[j], s_proj$end[j]), c(q_proj$end[j], s_proj$start[j]))
      }
      for (pr in pairs) {
        q_pt <- make_circ_pt(pr[1L], qi, "query")
        s_pt <- make_circ_pt(pr[2L], si, "subject")
        if (radial && layout$seq_ring[[qi]] != layout$seq_ring[[si]]) {
          xy <- ggchord_radial_link_curve(q_pt, s_pt, qi, si, layout, route)
        } else if (identical(params$link_type, "straight")) {
          xy <- rbind(q_pt, s_pt)
        } else {
          cp <- (q_pt + s_pt) * (1 - curvature) / 2
          xy <- bezier_pts(q_pt, s_pt, cp, cp, n = 50L)
        }
        grp_id <- grp_id + 1L
        out_idx <- out_idx + 1L
        pieces[[out_idx]] <- data.frame(
          x = xy[, 1L], y = xy[, 2L], group = grp_id, source_row = src_i,
          .component = "segment", stringsAsFactors = FALSE
        )
      }
    }
  }
  pieces <- pieces[seq_len(out_idx)]
  if (length(pieces)) do.call(rbind, pieces) else
    data.frame(x = numeric(), y = numeric(), group = integer(),
      source_row = integer(), .component = character(), stringsAsFactors = FALSE)
}
