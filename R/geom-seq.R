# geom-seq.R - sequence arc layer
# Fetches pre-computed sequence arc data from the package environment and renders it with geom_path
# Backbone appearance is owned by each sequence layer.

GeomChordSeq <- ggproto(
  "GeomChordSeq", ggplot2::Geom,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(
    colour = "#3D4348", fill = "grey60", alpha = 1, linewidth = 0.9,
    linetype = 1, .component = "path", .marker_width = NA_real_,
    .marker_fill = NA_character_, .marker_colour = NA_character_
  ),
  extra_params = c("na.rm", "seq_key_style"),
  draw_key = function(data, params, size) {
    if (identical(params$seq_key_style, "band")) return(ggplot2::draw_key_polygon(data, params, size))
    key <- ggplot2::draw_key_path(data, params, size)
    if (!identical(params$seq_key_style, "double")) return(key)
    second <- key
    key$y0 <- key$y1 <- unit(.35, "npc")
    second$y0 <- second$y1 <- unit(.65, "npc")
    grobTree(key, second)
  },
  draw_panel = function(data, panel_params, coord, na.rm = FALSE,
                        arrow = NULL) {
    grobs <- list()
    paths <- data[data$.component == "path", , drop = FALSE]
    bands <- data[data$.component == "band", , drop = FALSE]
    breaks <- data[data$.component == "break", , drop = FALSE]
    if (nrow(bands)) {
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPolygon$draw_panel(
        bands, panel_params, coord
      )
    }
    if (nrow(paths)) {
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
        paths, panel_params, coord, lineend = "round", arrow = NULL,
        na.rm = na.rm
      )
    }
    markers <- data[data$.component == "marker", , drop = FALSE]
    if (nrow(markers)) {
      marker_arrow <- arrow %||% grid::arrow(length = unit(2, "mm"), type = "closed")
      marker_arrow$ends <- 2L
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
        markers, panel_params, coord, lineend = "butt", arrow = marker_arrow, na.rm = na.rm)
    }
    marker_pts <- data[data$.component %in% c("marker_point", "marker_diamond"), , drop = FALSE]
    if (nrow(marker_pts)) {
      marker_pts$shape <- ifelse(marker_pts$.component == "marker_diamond", 23, 21)
      if (!is.null(marker_pts$.marker_width))
        marker_pts$size <- ifelse(is.na(marker_pts$.marker_width), 2.5, marker_pts$.marker_width)
      if (!is.null(marker_pts$.marker_fill))
        marker_pts$fill <- ifelse(is.na(marker_pts$.marker_fill), marker_pts$colour, marker_pts$.marker_fill)
      if (!is.null(marker_pts$.marker_colour))
        marker_pts$colour <- ifelse(is.na(marker_pts$.marker_colour), marker_pts$colour, marker_pts$.marker_colour)
      marker_pts$stroke <- marker_pts$linewidth %||% 0.4
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPoint$draw_panel(
        marker_pts, panel_params, coord, na.rm = na.rm)
    }
    marker_polys <- data[data$.component == "marker_poly", , drop = FALSE]
    if (nrow(marker_polys)) {
      if (!is.null(marker_polys$.marker_fill)) {
        fallback_fill <- ifelse(is.na(marker_polys$fill), marker_polys$colour, marker_polys$fill)
        marker_polys$fill <- ifelse(is.na(marker_polys$.marker_fill), fallback_fill, marker_polys$.marker_fill)
      }
      if (!is.null(marker_polys$.marker_colour))
        marker_polys$colour <- ifelse(is.na(marker_polys$.marker_colour), marker_polys$colour, marker_polys$.marker_colour)
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPolygon$draw_panel(
        marker_polys, panel_params, coord)
    }
    if (nrow(breaks)) {
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
        breaks, panel_params, coord, lineend = "butt", arrow = NULL,
        na.rm = na.rm)
    }
    do.call(grobTree, grobs)
  }
)

ggchord_seq_style_geometry <- function(seq_arcs, params, layout) {
  style <- params$seq_style
  if (identical(style, "none") || !length(seq_arcs)) return(data.frame(x = numeric(), y = numeric(),
    seq_id = character(), group = character(), .component = character(),
    .marker_width = numeric(), .marker_fill = character(), .marker_colour = character()))
  ids <- names(seq_arcs)
  physical <- params$seq_thickness_mm
  thickness <- process_sequence_param(physical, params$geometry_reference_ids %||% ids,
    "thickness", 1)[ids]
  offset <- setNames(ggchord_position_values(params$feature_position, "offset",
    data.frame(seq_id = ids), layout), ids)
  pieces <- lapply(names(seq_arcs), function(id) {
    arc <- seq_arcs[[id]]
    n <- nrow(arc)
    prev <- pmax(1L, seq_len(n) - 1L)
    next_ <- pmin(n, seq_len(n) + 1L)
    dx <- arc$x[next_] - arc$x[prev]
    dy <- arc$y[next_] - arc$y[prev]
    norm <- sqrt(dx^2 + dy^2)
    norm[norm <= 1e-12] <- 1
    nx <- -dy / norm; ny <- dx / norm
    if (isTRUE(params$circular)) {
      radius <- sqrt(arc$x^2 + arc$y^2)
      nx <- arc$x / radius
      ny <- arc$y / radius
    } else if (all(abs(dy) < 1e-12)) {
      nx[] <- 0; ny[] <- 1
    } else {
      flip <- nx * arc$x + ny * arc$y < 0
      nx[flip] <- -nx[flip]; ny[flip] <- -ny[flip]
    }
    physical_scale <- ggchord_units_per_mm(params$normal_axis)
    width <- thickness[[id]] * physical_scale
    shift <- offset[[id]] * physical_scale
    shifted <- function(amount, group, component) {
      out <- arc
      out$x <- out$x + nx * (amount + shift)
      out$y <- out$y + ny * (amount + shift)
      out$group <- paste(id, group, sep = "\r")
      out$.component <- component
      out
    }
    body <- switch(
      style,
      single = shifted(0, 1L, "path"),
      double = rbind(
        shifted(width / 2, 1L, "path"),
        shifted(-width / 2, 2L, "path")
      ),
      band = {
        outer <- shifted(width / 2, 1L, "band")
        inner <- shifted(-width / 2, 1L, "band")
        out <- rbind(outer, inner[nrow(inner):1L, , drop = FALSE])
        out$group <- paste(id, "band", sep = "\r")
        out
      }
    )
    pair <- params$pair_paths[[id]]
    if (is.null(pair))
      return(ggchord_sequence_markers(body, shifted(0, 0, "path"), id, params, layout))
    members <- params$pair_member %||% "both"
    if (members == "both") members <- names(pair$offset)
    do.call(rbind, lapply(members, function(member) {
      local <- params
      if (pair$orientation[[member]] < 0) local$seq_profile$direction <-
        if (identical(local$seq_profile$direction, "reverse")) "forward" else "reverse"
      d <- ggchord_sequence_markers(body, shifted(0, 0, "path"), id, local, layout)
      at <- match(d$x, arc$x)
      if (anyNA(at) || anyDuplicated(arc$x))
        at <- vapply(seq_len(nrow(d)), function(i)
          which.min((d$x[i] - arc$x)^2 + (d$y[i] - arc$y)^2), integer(1))
      d$x <- d$x + nx[at] * pair$offset[[member]] * physical_scale
      d$y <- d$y + ny[at] * pair$offset[[member]] * physical_scale
      d$group <- paste(d$group, member, sep = "\r")
      d$pair_member <- member
      d
    }))
  })
  out <- ggchord_rbind_fill(pieces)
  if (!is.null(out) && nrow(out)) {
    if (!".marker_width" %in% names(out)) out$.marker_width <- NA_real_
    if (!".marker_fill" %in% names(out)) out$.marker_fill <- NA_character_
    if (!".marker_colour" %in% names(out)) out$.marker_colour <- NA_character_
  }
  out
}

# Both the axis and automatic track placement use the visible extent of the
# sequence layers. Radius is a centre path; a double path uses two strokes.
ggchord_circular_backbone_bounds <- function(plot, radii, units_per_mm) {
  ids <- names(radii)
  bounds <- data.frame(seq_id = ids, center = unname(radii),
    inner = unname(radii), outer = unname(radii),
    inner_path = unname(radii), outer_path = unname(radii), rendered = FALSE)
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "seq") || identical(layer$ggchord_params$seq_style, "none")) next
    params <- layer$ggchord_params
    source <- ggchord_resolve_layer_input(layer, plot$ggchord$data$seq_data)
    rows <- which(ids %in% as.character(source$seq_id))
    if (!length(rows)) next
    thickness <- if (params$seq_style %in% c("double", "band"))
      process_sequence_param(params$seq_thickness_mm, ids, "thickness", 1) else
      rep(0, length(ids))
    offset <- ggchord_position_values(params$feature_position, "offset",
      data.frame(seq_id = ids), plot$ggchord)
    centers <- radii + offset * units_per_mm
    half_gap <- thickness * units_per_mm / 2
    stroke <- as.numeric(layer$aes_params$linewidth %||% GeomChordSeq$default_aes$linewidth)
    half_stroke <- max(c(0, stroke[is.finite(stroke)])) * units_per_mm / 2
    inner <- centers[rows] - half_gap[rows]
    outer <- centers[rows] + half_gap[rows]
    already <- bounds$rendered[rows]
    bounds$inner_path[rows] <- ifelse(already, pmin(bounds$inner_path[rows], inner), inner)
    bounds$outer_path[rows] <- ifelse(already, pmax(bounds$outer_path[rows], outer), outer)
    bounds$inner[rows] <- ifelse(already, pmin(bounds$inner[rows], inner - half_stroke), inner - half_stroke)
    bounds$outer[rows] <- ifelse(already, pmax(bounds$outer[rows], outer + half_stroke), outer + half_stroke)
    bounds$rendered[rows] <- TRUE
  }
  bounds
}

#' Draw sequence backbones
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional reference table or function selecting from the registered reference.
#' @param arrow Optional grid arrow on a line or simple arrow backbone.
#' @param topology Optional sequence topology (`"linear"` or `"circular"`), scalar or named by `seq_id`.
#' @param domain_type Optional sequence coordinate domain (`"cell"` for 1-based discrete units or `"point"` for 0-based continuous positions), scalar or named by `seq_id`. Defaults to `"cell"`.
#' @param pair_member Select first, second or both members of a paired reference.
#' @param shape Backbone style. Use `"none"` to register a reference without drawing it.
#'   On a grid, `"auto"` selects `"none"`. `"auto"` draws a double path with
#'   [coord_circular()] and a single path elsewhere. Set `"line"`, `"double"`
#'   or `"band"` to choose the geometry explicitly.
#' @param thickness Physical thickness in mm or absolute grid units. Named values select references.
#' @param stat The identity statistic (`"identity"` or `ggplot2::StatIdentity`).
#'   The backbone uses the full length of each selected reference.
#' @param position The identity Position or [position_offset()] to
#'   move the visible backbone along the local normal.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details The source is the complete reference table with `seq_id` and `length`. A backbone can select an authoritative subset. An explicit complete table in geom_seq() can register a reference when the plot has no global data.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' ggchord() +
#'   geom_seq(aes(seq_id = seq_id, length = length), data = seqs, colour = "#187B77") +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_collinear()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq(linewidth = 2, colour = "white") +
#'   geom_seq(linewidth = 0.5, colour = "black") +
#'   coord_collinear()
geom_seq <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity",
    ..., pair_member = NULL, shape = "auto", thickness = 1, arrow = NULL,
    topology = NULL, domain_type = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(topology)) {
    if (!is.character(topology) || !length(topology) || anyNA(topology) ||
        any(!topology %in% c("linear", "circular")))
      ggchord_stop("geom_seq(): topology must be 'linear' or 'circular'")
    if (length(topology) > 1L && (is.null(names(topology)) || anyNA(names(topology)) ||
        any(!nzchar(names(topology))) || anyDuplicated(names(topology))))
      ggchord_stop("geom_seq(): per-sequence topology must be named by seq_id")
  }
  if (!is.null(domain_type)) {
    if (!is.character(domain_type) || !length(domain_type) || anyNA(domain_type) ||
        any(!domain_type %in% ggchord_valid_domain_types))
      ggchord_stop("geom_seq(): domain_type must be 'cell' or 'point'")
    if (length(domain_type) > 1L && (is.null(names(domain_type)) || anyNA(names(domain_type)) ||
        any(!nzchar(names(domain_type))) || anyDuplicated(names(domain_type))))
      ggchord_stop("geom_seq(): per-sequence domain_type must be named by seq_id")
  }
  profile <- ggchord_parse_feature_shape(shape)
  name <- ggchord_match_choice(profile$name, c("auto", "line", "double", "band", "none",
    "block", "arrow_block", "arrow_flush", "triangle", "arrow", "chevron", "capped_line"), "shape")
  if (!is.null(pair_member))
    pair_member <- ggchord_match_choice(pair_member, c("first", "second", "both"), "pair_member")
  if (identical(profile$orientation, "across") || isTRUE(profile$direction %in% c("toward", "away")))
    ggchord_stop("Sequence arrows extend along the reference")
  if (!is.null(arrow) && (!inherits(arrow, "arrow") || !name %in% c("line", "arrow") ||
      !is.null(profile$head_length) || !is.null(profile$head_width)))
    ggchord_stop("Use grid::arrow() only on a line or simple arrow")
  if (name == "arrow" && missing(arrow))
    arrow <- grid::arrow(length = grid::unit(profile$head_length %||% 2, "mm"), type = "closed")
  geometry <- if (name == "arrow") "line" else if (name %in%
    c("block", "arrow_block", "arrow_flush", "triangle", "chevron", "capped_line")) "band" else name
  if (!ggchord_identity_stat(stat)) ggchord_stop("geom_seq(): stat must be identity")
  position <- ggchord_as_feature_position(position, "geom_seq()",
    allowed = "feature_offset")
  thickness_supplied <- !missing(thickness)
  if (geometry == "line" && thickness_supplied)
    ggchord_stop("geom_seq(): line uses linewidth, thickness applies to double or band")
  thickness <- ggchord_physical_mm(thickness, "geom_seq(thickness)", nonnegative = TRUE)
  if (any(unlist(thickness, use.names = FALSE) <= 0))
    ggchord_stop("geom_seq(): thickness must be positive")
  dots <- ggchord_colour_dots(list(...), "geom_seq()")
  if (!is.null(arrow)) dots$arrow <- arrow
  if (geometry != "band" && "fill" %in% c(names(mapping), names(dots)))
    ggchord_stop("geom_seq(): fill applies only to band")
  mapping <- ggchord_local_mapping(mapping, ggchord_slots$geom_seq, "geom_seq()")
  ggchord_check_geom_params(dots, GeomChordSeq, "geom_seq()")
  layer <- ggplot2::layer(
    data = data.frame(x = numeric(), y = numeric(), group = character()),
    mapping = aes(x = x, y = y, group = group, .component = I(.component),
      .marker_width = I(.marker_width), .marker_fill = I(.marker_fill),
      .marker_colour = I(.marker_colour)),
    stat = "identity", geom = GeomChordSeq, position = position,
    show.legend = show.legend, inherit.aes = inherit.aes, check.param = FALSE,
    params = c(list(na.rm = na.rm, seq_key_style = geometry), dots)
  )
  layer$ggchord_type <- "seq"
  layer$ggchord_params <- list(id = id, type = "seq", physical_layout = geometry != "line" ||
    ggchord_local_position(position),
    seq_style = if (geometry == "line") "single" else geometry,
    seq_profile = profile, seq_arrow = arrow, pair_member = pair_member,
    seq_thickness_supplied = thickness_supplied,
    seq_backbone_gap = 0, seq_backbone_width = 0,
    seq_topology = topology, seq_domain_type = domain_type,
    feature_position = position, seq_thickness_mm = thickness)
  ggchord_capture_layer_input(layer, data, mapping, ggchord_reference_roles)
}

#' Draw a directional sequence backbone
#'
#' @inheritParams geom_seq
#' @param marker_at Relative positions on the full reference, between zero and one.
#' @param marker_count Number of evenly spaced markers, exclusive with marker_at.
#' @param arrow A grid arrow specification for the sequence endpoint. Its
#'   direction follows the displayed reference orientation. Use `NULL` to
#'   omit the arrow.
#' @return A ggplot2 sequence layer, equivalent to [geom_seq()] with
#'   `shape = "line"` and the supplied arrow.
#' @details Map `colour` to colour the backbone and its arrow. For a filled
#'   sequence band, use [geom_seq()] with `shape = "band"` and map `fill`.
#' @export
#' @examples
#' seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800),
#'   topology = "linear")
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow(aes(colour = seq_id)) +
#'   layout_sequences(orientation = c(A = 1, B = -1)) +
#'   coord_collinear()
geom_seq_arrow <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., pair_member = NULL, arrow = grid::arrow(length = grid::unit(2,
    "mm"), type = "closed"), marker_at = NULL, marker_count = NULL,
    topology = NULL, domain_type = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (is.null(arrow) && (!is.null(marker_at) || isTRUE(marker_count > 0)))
    ggchord_stop("Explicit markers require an arrow")
  geom_seq(mapping, data, stat, position, ..., pair_member = pair_member,
    shape = shape_spec("arrow", marker_at = marker_at, marker_count = marker_count),
    arrow = arrow, topology = topology, domain_type = domain_type,
    na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
}

# Select positions on the complete source before clipping a display window.
ggchord_sequence_markers <- function(body, arc, id, params, layout) {
  spec <- params$seq_profile
  arrow <- params$seq_arrow
  at <- spec$marker_at
  count <- spec$marker_count
  head_marker <- if (is.null(arrow) && is.null(spec$marker_shape) &&
      !is.null(spec$head_shape) && spec$head_shape %in% c("triangle", "circle", "diamond"))
    spec$head_shape else NULL
  effective_marker <- spec$marker_shape %||% head_marker
  if (is.null(arrow) && is.null(effective_marker)) {
    if (length(at) || isTRUE(count > 0)) ggchord_stop("A marker template is required")
    return(body)
  }
  if (!is.null(head_marker) && !length(at) && is.null(count)) {
    return(body)
  }
  n <- nrow(arc)
  closed <- n > 2L && abs(arc$x[1] - arc$x[n]) + abs(arc$y[1] - arc$y[n]) < 1e-10
  ends <- arrow$ends %||% 2L
  if (ends != 2L && (closed || length(at) || !is.null(count)))
    ggchord_stop("First or both ends require an open path without repeated markers")
  independent <- !is.null(effective_marker)
  if (is.null(at)) {
    count <- count %||% 1L
    at <- if (!count) numeric() else if (closed) (seq_len(count) - 1) / count else
      seq_len(count) / (count + as.integer(independent))
  }
  if (closed) at[at == 1] <- 0
  if (anyDuplicated(at)) ggchord_stop("Duplicate path marker position")
  reverse <- identical(spec$direction, "reverse")
  sign <- rep(if (reverse) -1 else 1, length(at))
  if (!closed && !independent && reverse && is.null(spec$marker_at)) at <- 1 - at
  if (ends == 1L) { at <- 0; sign <- -1 }
  if (ends == 3L) { at <- c(0, 1); sign <- c(-1, 1) }
  if (independent && !closed && !is.null(arrow)) {
    if (1 %in% at) ggchord_stop("Marker overlaps the terminal arrow")
    at <- c(at, 1)
    sign <- c(sign, 1)
    kinds <- c(rep(effective_marker, length(at) - 1L), "arrow")
  } else {
    kinds <- rep(if (independent) effective_marker else "arrow", length(at))
  }
  refs <- layout$data$seq_data
  index <- match(id, refs$seq_id)
  if (!is.na(index)) {
    source <- ggchord_focus_source(refs)
    origin_id <- ggchord_domain_origin(id, refs)
    at <- (at * source$length[index] - source$origin[index] + origin_id) / refs$length[index]
  }
  visible <- which(at >= 0 & at <= 1)
  if (!length(visible)) {
    body$.marker_width <- NA_real_
    body$.marker_fill <- NA_character_
    body$.marker_colour <- NA_character_
    return(body)
  }
  interpolate <- function(t) {
    k <- 1 + pmin(1, pmax(0, t)) * (n - 1)
    j <- pmin(n - 1L, floor(k))
    c(arc$x[j], arc$y[j]) * (1 - k + j) + c(arc$x[j+1L], arc$y[j+1L]) * (k - j)
  }
  m_width <- spec$marker_width %||% spec$head_width %||% 2.5
  m_length <- spec$marker_length %||% spec$head_length %||% m_width
  m_fill <- if (!is.null(spec$marker_fill)) spec$marker_fill else if (!is.null(spec$head_fill)) spec$head_fill else NA_character_
  m_col <- if (!is.null(spec$marker_colour)) spec$marker_colour else if (!is.null(spec$head_colour)) spec$head_colour else NA_character_
  mode <- spec$marker_mode %||% "auto"
  if (mode == "auto") mode <- "overlay"
  metric <- ggchord_units_per_mm(params$normal_axis)
  # Integrated mode gaps the path body around non-terminal markers.
  if (identical(mode, "integrated") && any(body$.component == "path")) {
    cuts <- sort(at[visible[kinds[visible] != "arrow"]])
    if (length(cuts)) {
      seg_lens <- sqrt(diff(arc$x)^2 + diff(arc$y)^2)
      total_len <- sum(seg_lens)
      half_t <- if (total_len > 1e-12) (m_length * metric / 2) / total_len else 0
      if (half_t > 0) {
        # Compute remaining [a, b] intervals in [0, 1] after removing [ct - half_t, ct + half_t]
        starts <- numeric(); ends <- numeric()
        cur <- 0
        for (ct in cuts) {
          lo <- max(0, ct - half_t); hi <- min(1, ct + half_t)
          if (lo > cur + 1e-9) { starts <- c(starts, cur); ends <- c(ends, lo) }
          cur <- max(cur, hi)
        }
        if (1 > cur + 1e-9) { starts <- c(starts, cur); ends <- c(ends, 1) }
        split_body <- lapply(split(seq_len(nrow(body)), body$group), function(rows) {
          seg <- body[rows, , drop = FALSE]
          if (!identical(seg$.component[1L], "path") || nrow(seg) < 2L) return(seg)
          s_lens <- c(0, cumsum(sqrt(diff(seg$x)^2 + diff(seg$y)^2)))
          s_tot <- tail(s_lens, 1L)
          if (s_tot <= 1e-12) return(seg)
          ts <- s_lens / s_tot
          interp_seg <- function(t_val) {
            idx <- max(1L, min(length(ts) - 1L, findInterval(t_val, ts)))
            dt <- ts[idx + 1L] - ts[idx]
            w <- if (dt > 1e-12) (t_val - ts[idx]) / dt else 0
            c(seg$x[idx] + w * (seg$x[idx + 1L] - seg$x[idx]),
              seg$y[idx] + w * (seg$y[idx + 1L] - seg$y[idx]))
          }
          out_segs <- lapply(seq_along(starts), function(ri) {
            a <- starts[ri]; b <- ends[ri]
            inside <- which(ts > a + 1e-9 & ts < b - 1e-9)
            pa <- interp_seg(a); pb <- interp_seg(b)
            xs <- c(pa[1L], seg$x[inside], pb[1L])
            ys <- c(pa[2L], seg$y[inside], pb[2L])
            sub <- seg[rep(1L, length(xs)), , drop = FALSE]
            sub$x <- xs; sub$y <- ys
            sub$group <- paste(seg$group[1L], "seg", ri, sep = "\r")
            sub
          })
          if (length(out_segs)) do.call(rbind, out_segs) else seg[FALSE, , drop = FALSE]
        })
        body <- do.call(rbind, split_body)
      }
    }
  }
  body$.marker_width <- NA_real_
  body$.marker_fill <- NA_character_
  body$.marker_colour <- NA_character_
  pieces <- lapply(visible, function(i) {
    tip <- interpolate(at[i])
    h <- min(.001, 1 / (n - 1))
    vector <- interpolate(at[i] + h) - interpolate(at[i] - h)
    vlen <- sqrt(sum(vector^2))
    unit_t <- if (vlen > 1e-12) vector / vlen else c(1, 0)
    unit_n <- c(-unit_t[2], unit_t[1])
    k <- kinds[i]
    if (k %in% c("circle", "diamond")) {
      mark <- arc[1L, , drop = FALSE]
      mark$x <- tip[1]
      mark$y <- tip[2]
      mark$group <- paste(id, "marker", i, sep = "\r")
      mark$.component <- if (k == "diamond") "marker_diamond" else "marker_point"
      mark$.marker_width <- m_width
      mark$.marker_fill <- m_fill
      mark$.marker_colour <- m_col
      return(mark)
    }
    if (k == "triangle" && (!is.null(head_marker) || !is.null(spec$marker_width) || !is.null(spec$marker_length) ||
        !is.null(spec$marker_fill) || !is.null(spec$marker_colour))) {
      len_u <- m_length * metric
      wid_u <- m_width * metric / 2
      dir_t <- sign[i] * unit_t
      p1 <- tip + dir_t * (len_u / 2)
      p2 <- tip - dir_t * (len_u / 2) + unit_n * wid_u
      p3 <- tip - dir_t * (len_u / 2) - unit_n * wid_u
      mark <- arc[c(1L, 1L, 1L), , drop = FALSE]
      mark$x <- c(p1[1], p2[1], p3[1])
      mark$y <- c(p1[2], p2[2], p3[2])
      mark$group <- paste(id, "marker", i, sep = "\r")
      mark$.component <- "marker_poly"
      mark$.marker_width <- m_width
      mark$.marker_fill <- m_fill
      mark$.marker_colour <- m_col
      return(mark)
    }
    mark <- arc[c(1, 1), , drop = FALSE]
    mark$x <- tip[1] - c(sign[i] * vector[1], 0)
    mark$y <- tip[2] - c(sign[i] * vector[2], 0)
    mark$group <- paste(id, "marker", i, sep = "\r")
    mark$.component <- "marker"
    mark$.marker_width <- NA_real_
    mark$.marker_fill <- NA_character_
    mark$.marker_colour <- NA_character_
    mark
  })
  ggchord_rbind_fill(c(list(body), pieces))
}
