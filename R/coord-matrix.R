#' Project paired observations and relationships onto two reference axes
#'
#' Combine two independent one-dimensional reference axes into a two-dimensional
#' matrix plane. Draw 0D point pairs with [geom_link_point()] (or degraded
#' [geom_link_line()]), 1D oriented alignment segments or piecewise polylines
#' with [geom_link_segment()], and 2D interval Cartesian rectangles with
#' [geom_link_ribbon()]. Use [layout_matrix()] to configure axis order,
#' orientation, length allocation modes (`"proportional"`, `"equal"`, `"group"`),
#' gaps, windows, piecewise interval scaling, per-domain expansion, and cell
#' region selection.
#'
#' @param ratio Positive ratio of y to x layout units on the device (after
#'   deducting physical gaps), or `NULL` for unconstrained aspect ratio.
#'   When both axes use `"proportional"` mode without interval scaling,
#'   `ratio = 1` gives 1:1 source-unit scaling; when both axes use `"equal"`
#'   mode, `ratio = 1` gives equal-width, equal-height square cells regardless
#'   of matrix dimensions.
#' @param xlim,ylim Optional increasing pairs of view limits.
#' @param expand Whether to apply outer-axis panel expansion (default `FALSE`
#'   to preserve flush genomic dotplot and Hi-C boundaries). For independent
#'   per-domain padding inside each reference cell without affecting source
#'   domains, windows, or statistics, use `layout_matrix(x_expand = ..., y_expand = ...)`
#'   or `scale_seq_continuous(expand = ...)`.
#' @param clip Panel clipping, `"on"` or `"off"`.
#' @param fit Fit geometry, include labels, or require manual limits.
#' @return A coordinate system for a ggchord plot.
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
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_segment(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, colour = identity_pct),
#'     data = links
#'   ) +
#'   layout_matrix(x_order = "A", y_order = "B") +
#'   coord_matrix(ratio = 1)
coord_matrix <- function(ratio = 1, xlim = NULL, ylim = NULL,
    expand = FALSE, clip = "on", fit = "geometry") {

  ggchord_check_argument_names(sys.call(), sys.function())
  settings <- ggchord_coord_settings(ratio, xlim, ylim, expand, clip, fit)
  ggproto("CoordMatrix", ggplot2::CoordCartesian, !!!settings, ggchord_matrix = TRUE)
}

# Parse per-domain expansion into per-instance (mult_lo, add_lo, mult_hi, add_hi).
# Supports scalar mult, ggplot2::expansion() / length-2 or length-4 numeric,
# or named numeric vector keyed by instance_id / seq_id.
ggchord_matrix_parse_expand <- function(expand, instance_ids, seq_ids, caller = "layout_matrix()") {
  n <- length(instance_ids)
  zero <- list(mult_lo = rep(0, n), add_lo = rep(0, n), mult_hi = rep(0, n), add_hi = rep(0, n))
  if (is.null(expand) || is_waiver(expand)) return(zero)
  if (!is.numeric(expand) || any(!is.finite(expand))) {
    ggchord_stop(caller, ": expand must be finite numeric values (scalar, expansion(), or named vector)")
  }
  if (!is.null(names(expand))) {
    if (anyDuplicated(names(expand)) || anyNA(names(expand))) {
      ggchord_stop(caller, ": named expand values must have unique non-missing keys")
    }
    unknown <- setdiff(names(expand), union(instance_ids, seq_ids))
    if (length(unknown)) {
      ggchord_stop(caller, ": unknown expand keys: ", paste(unknown, collapse = ", "))
    }
    if (any(expand < 0)) ggchord_stop(caller, ": expand values must be nonnegative")
    val <- rep(0, n)
    hit_seq <- match(seq_ids, names(expand))
    val[!is.na(hit_seq)] <- unname(expand[hit_seq[!is.na(hit_seq)]])
    hit_inst <- match(instance_ids, names(expand))
    val[!is.na(hit_inst)] <- unname(expand[hit_inst[!is.na(hit_inst)]])
    return(list(mult_lo = val, add_lo = rep(0, n), mult_hi = val, add_hi = rep(0, n)))
  }
  if (length(expand) == 1L) {
    if (expand < 0) ggchord_stop(caller, ": expand must be nonnegative")
    return(list(mult_lo = rep(expand, n), add_lo = rep(0, n),
      mult_hi = rep(expand, n), add_hi = rep(0, n)))
  }
  if (length(expand) == 2L) {
    if (any(expand < 0)) ggchord_stop(caller, ": expand must be nonnegative")
    return(list(mult_lo = rep(expand[1L], n), add_lo = rep(expand[2L], n),
      mult_hi = rep(expand[1L], n), add_hi = rep(expand[2L], n)))
  }
  if (length(expand) == 4L) {
    if (any(expand < 0)) ggchord_stop(caller, ": expand must be nonnegative")
    return(list(mult_lo = rep(expand[1L], n), add_lo = rep(expand[2L], n),
      mult_hi = rep(expand[3L], n), add_hi = rep(expand[4L], n)))
  }
  ggchord_stop(caller, ": unnamed expand must have length 1, 2, or 4 (e.g. ggplot2::expansion())")
}

# Build one axis specification (pre-physical-gap resolution) using the Pack 1B
# unified 1D projection contract (windows, duplicate instances, interval_scale,
# serial length_mode, and per-domain display expansion).
ggchord_matrix_build_axis_spec <- function(seqs, config, axis, scale_expand = NULL) {
  caller <- "layout_matrix()"
  order_ids <- config[[paste0(axis, "_order")]]
  windows <- config[[paste0(axis, "_windows")]]
  length_mode <- config[[paste0(axis, "_length_mode")]] %||% "proportional"
  orientation_cfg <- config[[paste0(axis, "_orientation")]] %||% 1
  gap_cfg <- config[[paste0(axis, "_gap")]] %||% 0
  group_by <- config[[paste0(axis, "_group_by")]]
  group_gap_cfg <- config[[paste0(axis, "_group_gap")]]
  interval_scale_cfg <- config[[paste0(axis, "_interval_scale")]]
  expand_explicit <- isTRUE(config[[paste0(axis, "_expand_explicit")]])
  expand_cfg <- if (expand_explicit) config[[paste0(axis, "_expand")]] else
    if (!is.null(scale_expand) && !is_waiver(scale_expand)) scale_expand else config[[paste0(axis, "_expand")]] %||% 0

  # 1. Resolve display instances (reference identity seq_id vs instance_id)
  if (!is.null(windows)) {
    w <- as.data.frame(windows, stringsAsFactors = FALSE)
    ggchord_require_columns(w, c("instance_id", "seq_id", "start", "end"),
      paste0(caller, "(", axis, "_windows)"))
    w$instance_id <- as.character(w$instance_id)
    w$seq_id <- as.character(w$seq_id)
    if (anyNA(w$instance_id) || any(!nzchar(w$instance_id)) || anyDuplicated(w$instance_id)) {
      ggchord_stop(caller, ": ", axis, "_windows instance_id must be unique non-empty strings")
    }
    if (any(!w$seq_id %in% seqs$seq_id)) {
      ggchord_stop(caller, ": ", axis, "_windows references unknown seq_id")
    }
    if (!is.null(order_ids)) {
      if (!all(order_ids %in% w$instance_id)) {
        ggchord_stop(caller, ": ", axis, "_order must match ", axis, "_windows instance_id values")
      }
      w <- w[match(order_ids, w$instance_id), , drop = FALSE]
    }
    idx <- match(w$seq_id, seqs$seq_id)
    dom <- unname(ggchord_domain_types(seqs[idx, , drop = FALSE], paste("Matrix", axis, "axis")))
    cw <- ifelse(ggchord_is_point_domain(dom), 0, 1)
    ref_start <- ggchord_domain_start(w$seq_id, seqs)
    ref_end <- ggchord_domain_end(w$seq_id, seqs)
    ws <- as.numeric(w$start); we <- as.numeric(w$end)
    bad_w <- !is.finite(ws) | !is.finite(we) | ws < ref_start - 1e-10 | we > ref_end + 1e-10 |
      ifelse(cw == 0, ws >= we, ws > we | ws != trunc(ws) | we != trunc(we))
    if (any(bad_w)) {
      ggchord_stop(caller, ": invalid window bounds on ", axis, " axis for: ",
        paste(w$instance_id[bad_w], collapse = ", "))
    }
    inst_ids <- w$instance_id
    src_ids <- w$seq_id
    lens <- we - ws + cw
    dom_starts <- ws
    base_src_id <- if (".source_seq_id" %in% names(seqs)) as.character(seqs$.source_seq_id[idx]) else src_ids
    base_src_orig <- if (".source_origin" %in% names(seqs)) as.numeric(seqs$.source_origin[idx]) else ref_start
    src_orig <- base_src_orig + (ws - ref_start)
    win_ori <- if ("orientation" %in% names(w)) as.numeric(w$orientation) else NULL
  } else {
    ids <- order_ids %||% as.character(seqs$seq_id)
    if (!is.character(ids) || !length(ids) || anyNA(ids) || anyDuplicated(ids) ||
        any(!ids %in% seqs$seq_id)) {
      ggchord_stop("coord_matrix(): ", axis, "_order must contain unique known reference IDs")
    }
    idx <- match(ids, seqs$seq_id)
    dom <- unname(ggchord_domain_types(seqs[idx, , drop = FALSE], paste("Matrix", axis, "axis")))
    cw <- ifelse(ggchord_is_point_domain(dom), 0, 1)
    inst_ids <- ids
    src_ids <- ids
    lens <- as.numeric(seqs$length[idx])
    dom_starts <- ggchord_domain_start(ids, seqs)
    ws <- dom_starts
    we <- dom_starts + lens - cw
    base_src_id <- if (".source_seq_id" %in% names(seqs)) as.character(seqs$.source_seq_id[idx]) else src_ids
    src_orig <- if (".source_origin" %in% names(seqs)) as.numeric(seqs$.source_origin[idx]) else dom_starts
    win_ori <- NULL
  }

  # 2. Resolve orientation & groups (reusing ggchord_resolve_groups)
  orientation <- if (!is.null(win_ori)) {
    setNames(win_ori, inst_ids)
  } else {
    ggchord_layout_values(orientation_cfg, src_ids, inst_ids,
      field = paste0(axis, "_orientation"), default = 1)
  }
  if (any(!orientation %in% c(-1, 1))) {
    ggchord_stop("coord_matrix(): ", axis, "_orientation must be 1 or -1")
  }
  inst_map <- data.frame(instance_id = inst_ids, seq_id = src_ids, stringsAsFactors = FALSE)
  groups <- ggchord_resolve_groups(group_by, seqs, inst_map, inst_ids, orientation)
  if (!is.null(groups)) {
    ord_g <- match(groups$key, inst_ids)
    inst_ids <- inst_ids[ord_g]; src_ids <- src_ids[ord_g]
    dom <- dom[ord_g]; cw <- cw[ord_g]; lens <- lens[ord_g]
    dom_starts <- dom_starts[ord_g]; ws <- ws[ord_g]; we <- we[ord_g]
    base_src_id <- base_src_id[ord_g]; src_orig <- src_orig[ord_g]
    orientation <- setNames(groups$orientation, inst_ids)
    seq_group_id <- as.character(groups$seq_group_id)
  } else {
    seq_group_id <- NULL
  }

  # 3. Resolve interval_scale via Pack 1B unified piecewise builder
  pw <- NULL
  if (!is.null(interval_scale_cfg)) {
    validated_isc <- ggchord_validate_interval_scale(interval_scale_cfg,
      caller = paste0("layout_matrix(", axis, "_interval_scale)"))
    inst_tbl <- data.frame(
      key = inst_ids, instance_id = inst_ids, seq_id = src_ids,
      window_start = ws, window_end = we, stringsAsFactors = FALSE
    )
    dom_by_inst <- setNames(dom, inst_ids)
    clipped_isc <- ggchord_clip_interval_scale(validated_isc, inst_tbl, seqs,
      caller = paste0("layout_matrix(", axis, "_interval_scale)"))
    if (!is.null(clipped_isc) && nrow(clipped_isc)) {
      pw <- ggchord_build_piecewise_map(
        clipped_isc, inst_ids, setNames(lens, inst_ids),
        domain_type = dom_by_inst
      )
    }
  }
  display_lens <- if (!is.null(pw)) {
    vapply(inst_ids, function(id) if (!is.null(pw[[id]])) pw[[id]]$display_len else lens[match(id, inst_ids)], numeric(1L))
  } else lens

  # 4. Serial-topology length allocation (shared cell/group/display layout units)
  #   - proportional: layout unit = 1 transformed display unit (scale = 1)
  #   - equal:        layout unit = 1 reference cell unit (W = 1, scale = 1 / display_len)
  #   - group:        layout unit = 1 group unit (sum_{i in g} W_i = 1)
  if (identical(length_mode, "equal")) {
    scales <- 1 / display_lens
  } else if (identical(length_mode, "group")) {
    if (is.null(seq_group_id)) {
      ggchord_stop("layout_matrix(): ", axis, "_length_mode = 'group' requires ", axis, "_group_by")
    }
    ug <- unique(seq_group_id)
    grp_totals <- setNames(vapply(ug, function(g) sum(display_lens[seq_group_id == g]), numeric(1L)), ug)
    scales <- 1 / unname(grp_totals[seq_group_id])
  } else {
    scales <- rep(1, length(inst_ids))
  }
  data_spans <- display_lens * scales

  # 5. Per-domain display expansion (Layer 4: never modifies source/window/stat)
  exp_spec <- ggchord_matrix_parse_expand(expand_cfg, inst_ids, src_ids,
    caller = paste0("layout_matrix(", axis, "_expand)"))
  pad_lo <- exp_spec$mult_lo * data_spans + exp_spec$add_lo * scales
  pad_hi <- exp_spec$mult_hi * data_spans + exp_spec$add_hi * scales
  cell_spans <- pad_lo + data_spans + pad_hi

  # 6. Gaps: support numeric (axis layout units) OR grid::unit (physical mm)
  n <- length(inst_ids)
  parse_gap_spec <- function(val, field) {
    if (is.null(val)) return(list(numeric = rep(0, n), mm = rep(0, n), is_physical = FALSE))
    if (grid::is.unit(val)) {
      mm <- ggchord_physical_mm(val, field, TRUE)
      mm_vec <- ggchord_layout_values(mm, src_ids, inst_ids, field = field, default = 0)
      return(list(numeric = rep(0, n), mm = unname(as.numeric(mm_vec)), is_physical = TRUE))
    }
    nv <- ggchord_layout_values(val, src_ids, inst_ids, field = field, default = 0)
    if (!is.numeric(nv) || any(!is.finite(nv) | nv < 0)) {
      ggchord_stop("layout_matrix(): ", field, " must be nonnegative finite numbers or grid::unit()")
    }
    list(numeric = unname(as.numeric(nv)), mm = rep(0, n), is_physical = FALSE)
  }
  g_base <- parse_gap_spec(gap_cfg, paste0(axis, "_gap"))
  if (!is.null(seq_group_id) && !is.null(group_gap_cfg)) {
    g_grp <- parse_gap_spec(group_gap_cfg, paste0(axis, "_group_gap"))
    if (n > 1L) {
      boundary <- seq_group_id[-n] != seq_group_id[-1L]
      idx_b <- which(boundary)
      if (length(idx_b)) {
        if (g_grp$is_physical) {
          g_base$mm[idx_b] <- g_grp$mm[idx_b]
          g_base$numeric[idx_b] <- 0
        } else {
          g_base$numeric[idx_b] <- g_grp$numeric[idx_b]
          g_base$mm[idx_b] <- 0
        }
      }
    }
  }
  # Gap after the last segment is unused in serial layout
  if (n > 0L) {
    g_base$numeric[n] <- 0
    g_base$mm[n] <- 0
  }

  frame <- data.frame(
    axis = axis,
    instance_id = inst_ids,
    seq_id = inst_ids,
    source_ref_id = src_ids,
    logical_index = seq_len(n),
    length = lens,
    display_len = display_lens,
    scale = scales,
    data_span = data_spans,
    pad_lo = pad_lo,
    pad_hi = pad_hi,
    cell_span = cell_spans,
    gap_num = g_base$numeric,
    gap_mm = g_base$mm,
    orientation = unname(as.numeric(orientation)),
    domain_type = dom,
    cell_width = cw,
    .domain_start = dom_starts,
    window_start = ws,
    window_end = we,
    source_seq_id = base_src_id,
    source_origin = src_orig,
    stringsAsFactors = FALSE
  )
  if (!is.null(seq_group_id)) frame$seq_group_id <- seq_group_id
  attr(frame, "piecewise") <- pw
  attr(frame, "length_mode") <- length_mode
  frame
}

# Sum external marginal Track physical thickness + gap budgets (in mm) along X and Y.
ggchord_matrix_external_track_mm <- function(plot, track_layer_indices) {
  if (!length(track_layer_indices)) return(c(x = 0, y = 0))
  bands_cfg <- plot$ggchord$track_bands
  if (!length(bands_cfg)) return(c(x = 0, y = 0))
  t_ids <- unique(vapply(plot$layers[track_layer_indices],
    function(l) l$ggchord_params$track_id, character(1L)))
  active_ids <- intersect(names(bands_cfg), t_ids)
  tx <- 0; ty <- 0
  for (id in active_ids) {
    b <- bands_cfg[[id]]
    if (identical(b$side, "diag")) next
    w_mm <- as.numeric(unlist(b$width, use.names = FALSE)[1L])
    g_mm <- as.numeric(unlist(b$gap, use.names = FALSE)[1L])
    if (b$side %in% c("top", "bottom")) ty <- ty + w_mm + g_mm else tx <- tx + w_mm + g_mm
  }
  c(x = tx, y = ty)
}

# Finalize X and Y axis offsets jointly so physical grid::unit() gaps and external
# marginal Tracks convert to exact layout units without distorting coord_matrix(ratio = r).
# Consumes real measured available_panel_mm from ggchord_render_context() whenever available
# (including Fusion child containers), falling back to estimated dimensions only on Pass 0.
ggchord_matrix_finalize_axes <- function(x_frame, y_frame, ratio = 1,
    y_direction = "bottom_to_top", panel_mm = NULL, track_mm = c(x = 0, y = 0)) {
  ctx <- ggchord_render_context()
  measured <- FALSE
  axis_pad_mm <- c(0, 0)
  if (is.null(panel_mm)) {
    if (!is.null(ctx) && identical(ctx$status, "measured") &&
        length(ctx$available_panel_mm) == 2L && all(is.finite(ctx$available_panel_mm)) &&
        all(ctx$available_panel_mm > 0)) {
      panel_mm <- unname(as.numeric(ctx$available_panel_mm))
      measured <- TRUE
      if (length(ctx$matrix_axis_pad_mm) == 2L && all(is.finite(ctx$matrix_axis_pad_mm))) {
        axis_pad_mm <- pmax(0, unname(as.numeric(ctx$matrix_axis_pad_mm)))
      }
    } else if (!is.null(ctx) && identical(ctx$status, "measured") &&
        length(ctx$panel_mm) == 2L && all(is.finite(ctx$panel_mm)) && all(ctx$panel_mm > 0)) {
      panel_mm <- unname(as.numeric(ctx$panel_mm))
      measured <- TRUE
    } else if (!is.null(ctx) && length(ctx$available_canvas_mm) == 2L &&
        all(is.finite(ctx$available_canvas_mm)) && all(ctx$available_canvas_mm > 0)) {
      # Fusion child container estimate for Pass 0 (never uses full-canvas dev.size!)
      panel_mm <- pmax(20, unname(as.numeric(ctx$available_canvas_mm)) * 0.78)
    } else {
      dims_in <- if (grDevices::dev.cur() > 1L) grDevices::dev.size("in") else c(7, 7)
      panel_mm <- pmax(40, dims_in * 25.4 * 0.78)
    }
  }
  S_x <- sum(x_frame$cell_span) + sum(x_frame$gap_num)
  S_y <- sum(y_frame$cell_span) + sum(y_frame$gap_num)
  G_x_mm <- sum(x_frame$gap_mm)
  G_y_mm <- sum(y_frame$gap_mm)
  F_x_mm <- G_x_mm + track_mm[["x"]] + axis_pad_mm[1L]
  F_y_mm <- G_y_mm + track_mm[["y"]] + axis_pad_mm[2L]
  net_x_mm <- panel_mm[1L] - F_x_mm
  net_y_mm <- panel_mm[2L] - F_y_mm

  if (measured) {
    if ((F_x_mm > 0 && net_x_mm <= 4) || (F_y_mm > 0 && net_y_mm <= 4)) {
      ggchord_stop(
        "coord_matrix(): insufficient measured panel space (",
        round(panel_mm[1L], 1), " x ", round(panel_mm[2L], 1),
        " mm) for physical gaps and tracks (requires ",
        round(F_x_mm, 1), " x ", round(F_y_mm, 1),
        " mm); enlarge the device canvas or reduce gap/track thickness"
      )
    }
  } else {
    # Pass 0 / headless check: reject obviously impossible budgets (> total device),
    # otherwise leave a positive floor so Pass 1 measures the exact real panel.
    dev_mm <- if (!is.null(ctx) && length(ctx$available_canvas_mm) == 2L && all(is.finite(ctx$available_canvas_mm))) {
      unname(as.numeric(ctx$available_canvas_mm))
    } else if (grDevices::dev.cur() > 1L) grDevices::dev.size("in") * 25.4 else c(177.8, 177.8)
    if (F_x_mm >= dev_mm[1L] - 4 && F_x_mm > 0)
      ggchord_stop("layout_matrix(): physical x_gap/tracks (", round(F_x_mm, 1), " mm) exceed canvas width (", round(dev_mm[1L], 1), " mm)")
    if (F_y_mm >= dev_mm[2L] - 4 && F_y_mm > 0)
      ggchord_stop("layout_matrix(): physical y_gap/tracks (", round(F_y_mm, 1), " mm) exceed canvas height (", round(dev_mm[2L], 1), " mm)")
    if (net_x_mm <= 5) net_x_mm <- max(10, panel_mm[1L] * 0.25)
    if (net_y_mm <= 5) net_y_mm <- max(10, panel_mm[2L] * 0.25)
  }

  if (!is.null(ratio) && is.finite(ratio) && ratio > 0) {
    alpha <- min(net_x_mm / S_x, net_y_mm / (ratio * S_y))
    mm_per_ux <- alpha
    mm_per_uy <- ratio * alpha
  } else {
    mm_per_ux <- net_x_mm / S_x
    mm_per_uy <- net_y_mm / S_y
  }

  place_axis <- function(frame, mm_per_u, reverse_stack = FALSE) {
    n <- nrow(frame)
    gap_eff <- frame$gap_num + if (any(frame$gap_mm > 0)) frame$gap_mm / mm_per_u else 0
    if (n > 0L) gap_eff[n] <- 0
    if (!reverse_stack) {
      cell_min <- c(0, head(cumsum(frame$cell_span + gap_eff), -1L))
    } else {
      # top_to_bottom: logical row 1 sits at the TOP, row n sits at y = 0.
      # Gaps between row k and row k+1 remain between them visually.
      rev_spans <- rev(frame$cell_span)
      rev_gaps <- if (n > 1L) c(rev(gap_eff[-n]), 0) else 0
      rev_min <- c(0, head(cumsum(rev_spans + rev_gaps), -1L))
      cell_min <- rev(rev_min)
    }
    frame$gap_eff <- gap_eff
    frame$min <- cell_min
    frame$max <- cell_min + frame$cell_span
    frame$data_min <- cell_min + frame$pad_lo
    frame$data_max <- frame$data_min + frame$data_span
    frame$offset <- frame$data_min
    frame
  }
  list(
    x = place_axis(x_frame, mm_per_ux, reverse_stack = FALSE),
    y = place_axis(y_frame, mm_per_uy, reverse_stack = identical(y_direction, "top_to_bottom")),
    mm_per_ux = mm_per_ux,
    mm_per_uy = mm_per_uy,
    measurement_status = if (measured) "measured" else "estimated"
  )
}

# Unified 1D projection & closed-form inverse for Matrix axes (consumes Pack 1B core).
# Accepts optional precomputed integer `idx` to eliminate redundant character matching
# in high-frequency Matrix link/track projection paths.
ggchord_matrix_project_1d <- function(frame, instance_id, pos, inverse = FALSE,
    location_type = "center", boundary = FALSE, idx = NULL) {
  if (!length(pos)) return(numeric())
  if (is.null(idx)) {
    idx <- match(as.character(instance_id), frame$instance_id)
    if (anyNA(idx)) ggchord_stop("Matrix projection: reference instance is not on this axis")
  }
  pw <- attr(frame, "piecewise", exact = TRUE)
  dmin <- frame$data_min[idx]
  sc <- frame$scale[idx]
  dlen <- frame$display_len[idx]
  len <- frame$length[idx]
  dir <- frame$orientation[idx]

  if (inverse) {
    inst <- frame$instance_id[idx]
    d_raw <- (pos - dmin) / sc
    d <- ifelse(dir == 1, d_raw, dlen - d_raw)
    out_bounds <- !is.finite(d) | d < -1e-9 * pmax(1, dlen) | d > dlen + 1e-9 * pmax(1, dlen)
    d_clamped <- pmax(0, pmin(dlen, d))
    u <- if (!is.null(pw)) {
      res_u <- d_clamped
      for (id in unique(inst)) {
        if (is.null(pw[[id]])) next
        at <- which(inst == id)
        res_u[at] <- ggchord_piecewise_inverse(d_clamped[at], id, pw)
      }
      res_u
    } else d_clamped
    result <- ggchord_inverse_pos(u, inst, frame, location_type = location_type, boundary = boundary)
    result[out_bounds] <- NA_real_
    return(unname(result))
  }

  # Forward: delegate to shared Pack 1B indexed kernel in R/address.R
  u <- ggchord_project_pos_indexed(pos, idx, frame$.domain_start, frame$cell_width,
    location_type = location_type, boundary = boundary)
  tol_u <- 1e-9 * pmax(1, len)
  if (any(!is.finite(u)) || any(u < -tol_u | u > len + tol_u)) {
    ggchord_stop("Matrix projection: positions must lie within displayed reference bounds")
  }
  u <- pmax(0, pmin(len, u))
  d <- if (!is.null(pw)) {
    inst <- frame$instance_id[idx]
    res_d <- u
    for (id in unique(inst)) {
      if (is.null(pw[[id]])) next
      at <- which(inst == id)
      res_d[at] <- ggchord_piecewise_map(u[at], id, pw)
    }
    res_d
  } else u
  unname(dmin + ifelse(dir == 1, d, dlen - d) * sc)
}

# Resolve logical index cell mask [nrow(y_frame) x nrow(x_frame)].
# Explicitly separates logical index topology (region/diag) from reference
# entity identity (expressible via cells). Never rejects non-square or
# differently ordered axes for well-defined logical index selections.
ggchord_matrix_cell_mask <- function(x_frame, y_frame, config) {
  nx <- nrow(x_frame); ny <- nrow(y_frame)
  x_ids <- x_frame$instance_id; y_ids <- y_frame$instance_id
  cells <- config$cells
  region <- config$region %||% "all"
  diag_mode <- config$diag %||% "include"
  region_explicit <- isTRUE(config$region_explicit)
  diag_explicit <- isTRUE(config$diag_explicit)

  if (!is.null(cells) && (region_explicit || diag_explicit)) {
    ggchord_stop("layout_matrix(): supply either cells or region/diag, not both")
  }
  if (identical(diag_mode, "only") && region_explicit && !identical(region, "all")) {
    ggchord_stop("layout_matrix(): diag = 'only' cannot be combined with region = '", region, "'")
  }

  if (!is.null(cells)) {
    if (is.matrix(cells)) {
      if (!is.logical(cells) || anyNA(cells)) {
        ggchord_stop("layout_matrix(): matrix cells must be logical without NA")
      }
      if (!is.null(rownames(cells)) && !is.null(colnames(cells))) {
        if (!all(y_ids %in% rownames(cells)) || !all(x_ids %in% colnames(cells))) {
          ggchord_stop("layout_matrix(): named cells matrix must cover all y and x axis instances")
        }
        mask <- cells[y_ids, x_ids, drop = FALSE]
      } else {
        if (nrow(cells) != ny || ncol(cells) != nx) {
          ggchord_stop("layout_matrix(): unnamed cells matrix must have dimensions ", ny, " x ", nx)
        }
        mask <- cells
      }
    } else if (is.data.frame(cells)) {
      if (!all(c("x", "y") %in% names(cells))) {
        ggchord_stop("layout_matrix(): data.frame cells must contain columns 'x' and 'y'")
      }
      mask <- matrix(FALSE, nrow = ny, ncol = nx)
      cx <- if (is.numeric(cells$x)) as.integer(cells$x) else match(as.character(cells$x), x_ids)
      cy <- if (is.numeric(cells$y)) as.integer(cells$y) else match(as.character(cells$y), y_ids)
      if (anyNA(cx) || anyNA(cy) || any(cx < 1L | cx > nx) || any(cy < 1L | cy > ny)) {
        ggchord_stop("layout_matrix(): cells x/y values must identify valid displayed axis instances")
      }
      mask[cbind(cy, cx)] <- TRUE
    } else if (is.function(cells)) {
      grid_ij <- expand.grid(row = seq_len(ny), col = seq_len(nx))
      res <- cells(x_ids[grid_ij$col], y_ids[grid_ij$row], grid_ij$col, grid_ij$row)
      if (!is.logical(res) || length(res) != nrow(grid_ij) || anyNA(res)) {
        ggchord_stop("layout_matrix(): cells function must return a logical vector without NA")
      }
      mask <- matrix(res, nrow = ny, ncol = nx)
    } else {
      ggchord_stop("layout_matrix(): cells must be a logical matrix, data.frame(x, y), or predicate function")
    }
  } else {
    row_mat <- matrix(seq_len(ny), nrow = ny, ncol = nx)
    col_mat <- matrix(seq_len(nx), nrow = ny, ncol = nx, byrow = TRUE)
    mask <- switch(region,
      all = matrix(TRUE, nrow = ny, ncol = nx),
      lower = row_mat > col_mat,
      upper = row_mat < col_mat
    )
    if (identical(diag_mode, "include")) {
      mask[row_mat == col_mat] <- TRUE
    } else if (identical(diag_mode, "exclude")) {
      mask[row_mat == col_mat] <- FALSE
    } else if (identical(diag_mode, "only")) {
      mask <- (row_mat == col_mat)
    }
  }
  rownames(mask) <- y_ids
  colnames(mask) <- x_ids
  if (!any(mask)) {
    ggchord_stop("layout_matrix(): selected region/diag/cells leaves zero active matrix cells")
  }
  mask
}

ggchord_is_matrix_layer <- function(layer) {
  !is.null(layer$ggchord_type) &&
    layer$ggchord_type %in% c("link_point", "link", "link_segment", "ribbon", "track")
}

# Lightweight per-layer capability diagnostic for Matrix coordinates (Section 4.3 & 8.2):
# warns ONCE only when the user explicitly supplied or mapped an inapplicable
# skeleton parameter/aesthetic, never on defaults.
ggchord_matrix_diagnose_layer <- function(layer, mapping, caller) {
  type <- layer$ggchord_type
  p <- layer$ggchord_params
  exp_p <- p$explicit_params %||% character()
  ignored_params <- character()
  ignored_aes <- character()
  hint <- NULL

  if (identical(type, "link")) {
    bad_p <- intersect(exp_p, c("route", "crossing", "shape", "arrow", "curvature",
      "bulge", "side", "arc_scale", "corridor_width", "position", "linewidth", "linetype"))
    bad_a <- intersect(names(mapping), c("linewidth", "linetype"))
    ignored_params <- bad_p
    ignored_aes <- bad_a
    if (length(bad_p) || length(bad_a)) {
      hint <- "geom_link_line() degrades to points in coord_matrix() (linewidth is not mapped to size); use geom_link_point() for full point aesthetics"
    }
  } else if (identical(type, "link_segment")) {
    bad_p <- intersect(exp_p, c("route", "crossing", "gap", "avoid", "curvature",
      "bulge", "side", "arc_scale", "position"))
    ignored_params <- bad_p
    if (length(bad_p)) {
      hint <- "skeleton routing/avoidance controls do not apply to 2D segments in coord_matrix()"
    }
  } else if (identical(type, "ribbon")) {
    bad_p <- intersect(exp_p, c("route", "crossing", "gap", "avoid", "avoid_strength",
      "tip", "tip_length", "fill_mode", "curvature", "bulge", "side", "arc_scale",
      "corridor_width", "position"))
    ignored_params <- bad_p
    if (length(bad_p)) {
      hint <- "skeleton routing/avoidance/tip controls do not apply to 2D interval rectangles in coord_matrix()"
    }
  }
  if (!length(ignored_params) && !length(ignored_aes)) return(NULL)
  parts <- c(
    if (length(ignored_params)) paste0("parameters (", paste(ignored_params, collapse = ", "), ")"),
    if (length(ignored_aes)) paste0("mapped aesthetics (", paste(ignored_aes, collapse = ", "), ")")
  )
  msg <- paste0(caller, ": ignoring inapplicable ", paste(parts, collapse = " and "), " in coord_matrix(); ", hint)
  warning(msg, call. = FALSE)
  data.frame(
    layer_id = layer$ggchord_layer_id,
    code = "matrix_inapplicable_controls",
    message = msg,
    stringsAsFactors = FALSE
  )
}

# Synchronized window cropping & piecewise knot-union path generation for
# geom_link_segment() on Matrix coordinates.
# Preserves exact original alignment slope under window cropping and exact local
# piecewise correspondence P(t) = (T_x(a(t)), T_y(b(t))) under interval_scale.
ggchord_matrix_segment_project <- function(d, rows_in, x_frame, y_frame, mask,
    direction, loc1, loc2, layer_id, panel_idx) {
  if (!nrow(d)) {
    return(list(
      geom_df = data.frame(),
      is_path = FALSE,
      report = data.frame(layer_id = character(), source_row = integer(),
        PANEL = integer(), retained = logical(), reason = character(), stringsAsFactors = FALSE)
    ))
  }
  pw_x <- attr(x_frame, "piecewise", exact = TRUE)
  pw_y <- attr(y_frame, "piecewise", exact = TRUE)

  # Match each link row to all matching (x_instance, y_instance) pairs
  # (supports duplicate reference instances and windows cleanly!)
  x_by_ref <- split(seq_len(nrow(x_frame)), x_frame$source_ref_id)
  y_by_ref <- split(seq_len(nrow(y_frame)), y_frame$source_ref_id)
  x_by_inst <- setNames(seq_len(nrow(x_frame)), x_frame$instance_id)
  y_by_inst <- setNames(seq_len(nrow(y_frame)), y_frame$instance_id)

  find_instances <- function(id_str, by_inst, by_ref) {
    hit <- by_inst[id_str]
    if (!is.na(hit)) return(unname(hit))
    by_ref[[id_str]] %||% integer()
  }

  # Vectorized fast path when 1:1 no-window, no-piecewise, all-cell-mask or simple mask
  has_windows_x <- any(x_frame$window_start != x_frame$.domain_start | x_frame$instance_id != x_frame$source_ref_id)
  has_windows_y <- any(y_frame$window_start != y_frame$.domain_start | y_frame$instance_id != y_frame$source_ref_id)
  simple_fast <- is.null(pw_x) && is.null(pw_y) && !has_windows_x && !has_windows_y &&
    !anyDuplicated(x_frame$source_ref_id) && !anyDuplicated(y_frame$source_ref_id)

  if (simple_fast) {
    xi <- unname(x_by_inst[as.character(d$seq_id)])
    yi <- unname(y_by_inst[as.character(d$seq_id2)])
    on_axis <- !is.na(xi) & !is.na(yi)
    in_region <- rep(FALSE, nrow(d))
    if (any(on_axis)) in_region[on_axis] <- mask[cbind(yi[on_axis], xi[on_axis])]
    keep <- on_axis & in_region
    reason <- ifelse(!on_axis, "outside_axis_selection",
      ifelse(!in_region, "outside_matrix_region", "retained"))
    rep_df <- data.frame(layer_id = rep(layer_id, nrow(d)), source_row = rows_in,
      PANEL = rep(panel_idx, nrow(d)), retained = keep, reason = reason, stringsAsFactors = FALSE)
    all_keep <- all(keep)
    dk <- if (all_keep) d else d[keep, , drop = FALSE]
    if (!nrow(dk)) return(list(geom_df = data.frame(), is_path = FALSE, report = rep_df))
    slope <- if (all_keep) direction else direction[keep]
    xi_k <- if (all_keep) xi else xi[keep]
    yi_k <- if (all_keep) yi else yi[keep]
    dk$x <- ggchord_matrix_project_1d(x_frame, NULL, dk$start, location_type = loc1[1L], idx = xi_k)
    dk$xend <- ggchord_matrix_project_1d(x_frame, NULL, dk$end, location_type = loc1[2L], idx = xi_k)
    dk$y <- ggchord_matrix_project_1d(y_frame, NULL, ifelse(slope > 0, dk$start2, dk$end2),
      location_type = ifelse(slope > 0, loc2[1L], loc2[2L]), idx = yi_k)
    dk$yend <- ggchord_matrix_project_1d(y_frame, NULL, ifelse(slope > 0, dk$end2, dk$start2),
      location_type = ifelse(slope > 0, loc2[2L], loc2[1L]), idx = yi_k)
    dk$source_row <- if (all_keep) rows_in else rows_in[keep]
    dk$layer_id <- rep(layer_id, nrow(dk))
    dk$component <- rep("link_segment", nrow(dk))
    dk$PANEL <- rep(panel_idx, nrow(dk))
    return(list(geom_df = dk, is_path = FALSE, report = rep_df))
  }

  # General path: handles windows (synchronized t-clipping), duplicate instances,
  # single/dual-axis piecewise interval_scale knot union P(t) = (T_x(a(t)), T_y(b(t))),
  # single-end and dual-end zero-span point intervals, and single-cell intervals.
  # Hoists frame vectors and batches 1D projection to eliminate per-row overhead.
  q1 <- ggchord_anchor_fraction(loc1[1L]); q2 <- ggchord_anchor_fraction(loc1[2L])
  r1 <- ggchord_anchor_fraction(loc2[1L]); r2 <- ggchord_anchor_fraction(loc2[2L])

  x_ws <- x_frame$window_start; x_cw <- x_frame$cell_width; x_L <- x_frame$length; x_id <- x_frame$instance_id
  y_ws <- y_frame$window_start; y_cw <- y_frame$cell_width; y_L <- y_frame$length; y_id <- y_frame$instance_id
  x_knots <- if (!is.null(pw_x)) lapply(x_id, function(nm) if (!is.null(pw_x[[nm]])) pw_x[[nm]]$u else NULL) else NULL
  y_knots <- if (!is.null(pw_y)) lapply(y_id, function(nm) if (!is.null(pw_y[[nm]])) pw_y[[nm]]$u else NULL) else NULL

  d_seq1 <- as.character(d$seq_id); d_seq2 <- as.character(d$seq_id2)
  d_st1 <- d$start; d_en1 <- d$end; d_st2 <- d$start2; d_en2 <- d$end2

  n_in <- nrow(d)
  cap <- max(16L, n_in)
  out_k <- integer(cap); out_sr <- integer(cap); out_grp <- integer(cap)
  out_xi <- integer(cap); out_yi <- integer(cap)
  out_ua <- vector("list", cap); out_ub <- vector("list", cap)
  out_nv <- integer(cap)
  n_out <- 0L
  any_multi_knot <- FALSE

  rep_cap <- cap
  rep_sr <- integer(rep_cap); rep_ret <- logical(rep_cap); rep_rea <- character(rep_cap)
  n_rep <- 0L

  add_rep <- function(sr, ret, rea) {
    n_rep <<- n_rep + 1L
    if (n_rep > rep_cap) {
      rep_cap <<- rep_cap * 2L
      length(rep_sr) <<- rep_cap; length(rep_ret) <<- rep_cap; length(rep_rea) <<- rep_cap
    }
    rep_sr[n_rep] <<- sr; rep_ret[n_rep] <<- ret; rep_rea[n_rep] <<- rea
  }

  for (k in seq_len(n_in)) {
    sr <- rows_in[k]
    xis <- find_instances(d_seq1[k], x_by_inst, x_by_ref)
    yis <- find_instances(d_seq2[k], y_by_inst, y_by_ref)
    if (!length(xis) || !length(yis)) {
      add_rep(sr, FALSE, "outside_axis_selection")
      next
    }
    s_dir <- direction[k]
    st1 <- d_st1[k]; en1 <- d_en1[k]; st2 <- d_st2[k]; en2 <- d_en2[k]
    for (xi in xis) {
      ax <- x_ws[xi]; wx <- x_cw[xi]; Lx <- x_L[xi]
      ux0 <- st1 - ax + wx * q1; ux1 <- en1 - ax + wx * q2
      dx <- ux1 - ux0; tol_x <- 1e-10 * max(1, Lx)
      kx_all <- if (!is.null(x_knots)) x_knots[[xi]] else NULL
      for (yi in yis) {
        if (!isTRUE(mask[yi, xi])) {
          add_rep(sr, FALSE, "outside_matrix_region")
          next
        }
        ay <- y_ws[yi]; wy <- y_cw[yi]; Ly <- y_L[yi]
        uy_lo <- st2 - ay + wy * r1; uy_hi <- en2 - ay + wy * r2
        uy0 <- if (s_dir > 0) uy_lo else uy_hi
        uy1 <- if (s_dir > 0) uy_hi else uy_lo

        dy <- uy1 - uy0; tol_y <- 1e-10 * max(1, Ly)
        t_lo <- 0; t_hi <- 1
        if (abs(dx) <= 1e-15) {
          if (ux0 < -tol_x || ux0 > Lx + tol_x) { t_lo <- 2; t_hi <- -1 }
        } else {
          tx0 <- (0 - ux0) / dx; tx1 <- (Lx - ux0) / dx
          t_lo <- max(t_lo, min(tx0, tx1)); t_hi <- min(t_hi, max(tx0, tx1))
        }
        if (t_lo <= t_hi + 1e-12) {
          if (abs(dy) <= 1e-15) {
            if (uy0 < -tol_y || uy0 > Ly + tol_y) { t_lo <- 2; t_hi <- -1 }
          } else {
            ty0 <- (0 - uy0) / dy; ty1 <- (Ly - uy0) / dy
            t_lo <- max(t_lo, min(ty0, ty1)); t_hi <- min(t_hi, max(ty0, ty1))
          }
        }
        if (t_lo > t_hi + 1e-12) {
          add_rep(sr, FALSE, "outside_window")
          next
        }
        t_lo <- max(0, min(1, t_lo)); t_hi <- max(t_lo, min(1, t_hi))
        add_rep(sr, TRUE, "retained")

        t_knots <- c(t_lo, t_hi)
        if (!is.null(kx_all) && abs(dx) > 1e-15) {
          ux_a <- ux0 + t_lo * dx; ux_b <- ux0 + t_hi * dx
          kx <- kx_all[kx_all > min(ux_a, ux_b) + 1e-10 & kx_all < max(ux_a, ux_b) - 1e-10]
          if (length(kx)) t_knots <- c(t_knots, (kx - ux0) / dx)
        }
        ky_all <- if (!is.null(y_knots)) y_knots[[yi]] else NULL
        if (!is.null(ky_all) && abs(dy) > 1e-15) {
          uy_a <- uy0 + t_lo * dy; uy_b <- uy0 + t_hi * dy
          ky <- ky_all[ky_all > min(uy_a, uy_b) + 1e-10 & ky_all < max(uy_a, uy_b) - 1e-10]
          if (length(ky)) t_knots <- c(t_knots, (ky - uy0) / dy)
        }
        if (length(t_knots) > 2L) {
          t_knots <- sort(t_knots)
          keep_t <- c(TRUE, diff(t_knots) > 1e-12)
          keep_t[length(keep_t)] <- TRUE
          t_knots <- t_knots[keep_t]
          if (length(t_knots) > 2L) any_multi_knot <- TRUE
        }
        ua <- pmax(0, pmin(Lx, ux0 + t_knots * dx))
        ub <- pmax(0, pmin(Ly, uy0 + t_knots * dy))
        n_out <- n_out + 1L
        if (n_out > cap) {
          cap <- cap * 2L
          length(out_k) <- cap; length(out_sr) <- cap; length(out_grp) <- cap
          length(out_xi) <- cap; length(out_yi) <- cap; length(out_nv) <- cap
          length(out_ua) <- cap; length(out_ub) <- cap
        }
        out_k[n_out] <- k; out_sr[n_out] <- sr; out_grp[n_out] <- n_out
        out_xi[n_out] <- xi; out_yi[n_out] <- yi
        out_ua[[n_out]] <- ua; out_ub[[n_out]] <- ub
        out_nv[n_out] <- length(ua)
      }
    }
  }
  rep_df <- if (n_rep > 0L) {
    idx_r <- seq_len(n_rep)
    data.frame(layer_id = rep(layer_id, n_rep), source_row = rep_sr[idx_r],
      PANEL = rep(panel_idx, n_rep), retained = rep_ret[idx_r],
      reason = rep_rea[idx_r], stringsAsFactors = FALSE)
  } else {
    data.frame(layer_id = character(), source_row = integer(), PANEL = integer(),
      retained = logical(), reason = character(), stringsAsFactors = FALSE)
  }
  if (n_out == 0L) return(list(geom_df = data.frame(), is_path = FALSE, report = rep_df))

  idx_o <- seq_len(n_out)
  lens_v <- out_nv[idx_o]
  all_ua <- unlist(out_ua[idx_o], use.names = FALSE)
  all_ub <- unlist(out_ub[idx_o], use.names = FALSE)
  all_xi <- rep(out_xi[idx_o], lens_v)
  all_yi <- rep(out_yi[idx_o], lens_v)
  all_px <- ggchord_matrix_project_1d(x_frame, NULL, all_ua, boundary = TRUE, idx = all_xi)
  all_py <- ggchord_matrix_project_1d(y_frame, NULL, all_ub, boundary = TRUE, idx = all_yi)

  if (!any_multi_knot) {
    starts_v <- cumsum(c(1L, head(lens_v, -1L)))
    ends_v <- cumsum(lens_v)
    res <- d[out_k[idx_o], , drop = FALSE]
    res$x <- all_px[starts_v]; res$xend <- all_px[ends_v]
    res$y <- all_py[starts_v]; res$yend <- all_py[ends_v]
    res$source_row <- out_sr[idx_o]
    res$layer_id <- rep(layer_id, n_out)
    res$component <- rep("link_segment", n_out)
    res$PANEL <- rep(panel_idx, n_out)
    return(list(geom_df = res, is_path = FALSE, report = rep_df))
  }

  ks <- rep(out_k[idx_o], lens_v)
  res <- d[ks, , drop = FALSE]
  res$x <- all_px; res$y <- all_py
  res$group <- rep(out_grp[idx_o], lens_v)
  res$source_row <- rep(out_sr[idx_o], lens_v)
  res$layer_id <- rep(layer_id, nrow(res))
  res$component <- rep("link_segment", nrow(res))
  res$PANEL <- rep(panel_idx, nrow(res))
  list(geom_df = res, is_path = TRUE, report = rep_df)
}

# Independent axis clipping & 2D Cartesian rectangle projection for geom_link_ribbon()
# on Matrix coordinates (preserves native fill aesthetic).
ggchord_matrix_ribbon_project <- function(d, rows_in, x_frame, y_frame, mask,
    loc1, loc2, layer_id, panel_idx) {
  if (!nrow(d)) {
    return(list(
      geom_df = data.frame(),
      report = data.frame(layer_id = character(), source_row = integer(),
        PANEL = integer(), retained = logical(), reason = character(), stringsAsFactors = FALSE)
    ))
  }
  x_by_ref <- split(seq_len(nrow(x_frame)), x_frame$source_ref_id)
  y_by_ref <- split(seq_len(nrow(y_frame)), y_frame$source_ref_id)
  x_by_inst <- setNames(seq_len(nrow(x_frame)), x_frame$instance_id)
  y_by_inst <- setNames(seq_len(nrow(y_frame)), y_frame$instance_id)

  has_windows_x <- any(x_frame$window_start != x_frame$.domain_start | x_frame$instance_id != x_frame$source_ref_id)
  has_windows_y <- any(y_frame$window_start != y_frame$.domain_start | y_frame$instance_id != y_frame$source_ref_id)
  simple_fast <- !has_windows_x && !has_windows_y &&
    !anyDuplicated(x_frame$source_ref_id) && !anyDuplicated(y_frame$source_ref_id)

  if (simple_fast) {
    xi <- unname(x_by_inst[as.character(d$seq_id)])
    yi <- unname(y_by_inst[as.character(d$seq_id2)])
    on_axis <- !is.na(xi) & !is.na(yi)
    in_region <- rep(FALSE, nrow(d))
    if (any(on_axis)) in_region[on_axis] <- mask[cbind(yi[on_axis], xi[on_axis])]
    keep <- on_axis & in_region
    reason <- ifelse(!on_axis, "outside_axis_selection",
      ifelse(!in_region, "outside_matrix_region", "retained"))
    rep_df <- data.frame(layer_id = rep(layer_id, nrow(d)), source_row = rows_in,
      PANEL = rep(panel_idx, nrow(d)), retained = keep, reason = reason, stringsAsFactors = FALSE)
    all_keep <- all(keep)
    dk <- if (all_keep) d else d[keep, , drop = FALSE]
    if (!nrow(dk)) return(list(geom_df = data.frame(), report = rep_df))
    xi_k <- if (all_keep) xi else xi[keep]
    yi_k <- if (all_keep) yi else yi[keep]
    px1 <- ggchord_matrix_project_1d(x_frame, NULL, dk$start, location_type = loc1[1L], idx = xi_k)
    px2 <- ggchord_matrix_project_1d(x_frame, NULL, dk$end, location_type = loc1[2L], idx = xi_k)
    py1 <- ggchord_matrix_project_1d(y_frame, NULL, dk$start2, location_type = loc2[1L], idx = yi_k)
    py2 <- ggchord_matrix_project_1d(y_frame, NULL, dk$end2, location_type = loc2[2L], idx = yi_k)
    dk$xmin <- pmin(px1, px2); dk$xmax <- pmax(px1, px2)
    dk$ymin <- pmin(py1, py2); dk$ymax <- pmax(py1, py2)
    dk$source_row <- if (all_keep) rows_in else rows_in[keep]
    dk$layer_id <- rep(layer_id, nrow(dk))
    dk$component <- rep("ribbon", nrow(dk))
    dk$PANEL <- rep(panel_idx, nrow(dk))
    return(list(geom_df = dk, report = rep_df))
  }

  q1 <- ggchord_anchor_fraction(loc1[1L]); q2 <- ggchord_anchor_fraction(loc1[2L])
  r1 <- ggchord_anchor_fraction(loc2[1L]); r2 <- ggchord_anchor_fraction(loc2[2L])

  out_rows <- list(); rep_list <- list()
  for (k in seq_len(nrow(d))) {
    sr <- rows_in[k]
    xis <- if (!is.na(x_by_inst[as.character(d$seq_id[k])])) unname(x_by_inst[as.character(d$seq_id[k])]) else x_by_ref[[as.character(d$seq_id[k])]] %||% integer()
    yis <- if (!is.na(y_by_inst[as.character(d$seq_id2[k])])) unname(y_by_inst[as.character(d$seq_id2[k])]) else y_by_ref[[as.character(d$seq_id2[k])]] %||% integer()
    if (!length(xis) || !length(yis)) {
      rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
        PANEL = panel_idx, retained = FALSE, reason = "outside_axis_selection", stringsAsFactors = FALSE)
      next
    }
    for (xi in xis) {
      for (yi in yis) {
        if (!isTRUE(mask[yi, xi])) {
          rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
            PANEL = panel_idx, retained = FALSE, reason = "outside_matrix_region", stringsAsFactors = FALSE)
          next
        }
        ax <- x_frame$window_start[xi]; wx <- x_frame$cell_width[xi]; Lx <- x_frame$length[xi]
        ay <- y_frame$window_start[yi]; wy <- y_frame$cell_width[yi]; Ly <- y_frame$length[yi]
        ux0 <- max(0, d$start[k] - ax + wx * q1); ux1 <- min(Lx, d$end[k] - ax + wx * q2)
        uy0 <- max(0, d$start2[k] - ay + wy * r1); uy1 <- min(Ly, d$end2[k] - ay + wy * r2)
        if (ux0 > ux1 + 1e-12 || uy0 > uy1 + 1e-12 ||
            (wx == 0 && (ux0 >= Lx + 1e-12 || ux1 <= -1e-12 || uy0 >= Ly + 1e-12 || uy1 <= -1e-12))) {
          rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
            PANEL = panel_idx, retained = FALSE, reason = "outside_window", stringsAsFactors = FALSE)
          next
        }
        rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
          PANEL = panel_idx, retained = TRUE, reason = "retained", stringsAsFactors = FALSE)
        px <- ggchord_matrix_project_1d(x_frame, rep(x_frame$instance_id[xi], 2L), c(ux0, ux1), boundary = TRUE)
        py <- ggchord_matrix_project_1d(y_frame, rep(y_frame$instance_id[yi], 2L), c(uy0, uy1), boundary = TRUE)
        out_rows[[length(out_rows) + 1L]] <- c(k = k, sr = sr,
          xmin = min(px), xmax = max(px), ymin = min(py), ymax = max(py))
      }
    }
  }
  rep_df <- if (length(rep_list)) do.call(rbind, rep_list) else
    data.frame(layer_id = character(), source_row = integer(), PANEL = integer(),
      retained = logical(), reason = character(), stringsAsFactors = FALSE)
  if (!length(out_rows)) return(list(geom_df = data.frame(), report = rep_df))
  mat <- do.call(rbind, out_rows)
  res <- d[as.integer(mat[, "k"]), , drop = FALSE]
  res$xmin <- mat[, "xmin"]; res$xmax <- mat[, "xmax"]
  res$ymin <- mat[, "ymin"]; res$ymax <- mat[, "ymax"]
  res$source_row <- as.integer(mat[, "sr"])
  res$layer_id <- rep(layer_id, nrow(res))
  res$component <- rep("ribbon", nrow(res))
  res$PANEL <- rep(panel_idx, nrow(res))
  list(geom_df = res, report = rep_df)
}

# Point-pair projection for geom_link_point() and degraded geom_link_line() on Matrix.
ggchord_matrix_point_project <- function(d, rows_in, x_frame, y_frame, mask,
    loc1, loc2, layer_id, panel_idx, comp_name) {
  if (!nrow(d)) {
    return(list(
      geom_df = data.frame(),
      report = data.frame(layer_id = character(), source_row = integer(),
        PANEL = integer(), retained = logical(), reason = character(), stringsAsFactors = FALSE)
    ))
  }
  x_by_ref <- split(seq_len(nrow(x_frame)), x_frame$source_ref_id)
  y_by_ref <- split(seq_len(nrow(y_frame)), y_frame$source_ref_id)
  x_by_inst <- setNames(seq_len(nrow(x_frame)), x_frame$instance_id)
  y_by_inst <- setNames(seq_len(nrow(y_frame)), y_frame$instance_id)

  has_windows_x <- any(x_frame$window_start != x_frame$.domain_start | x_frame$instance_id != x_frame$source_ref_id)
  has_windows_y <- any(y_frame$window_start != y_frame$.domain_start | y_frame$instance_id != y_frame$source_ref_id)
  simple_fast <- !has_windows_x && !has_windows_y &&
    !anyDuplicated(x_frame$source_ref_id) && !anyDuplicated(y_frame$source_ref_id)

  if (simple_fast) {
    xi <- unname(x_by_inst[as.character(d$seq_id)])
    yi <- unname(y_by_inst[as.character(d$seq_id2)])
    on_axis <- !is.na(xi) & !is.na(yi)
    in_region <- rep(FALSE, nrow(d))
    if (any(on_axis)) in_region[on_axis] <- mask[cbind(yi[on_axis], xi[on_axis])]
    keep <- on_axis & in_region
    reason <- ifelse(!on_axis, "outside_axis_selection",
      ifelse(!in_region, "outside_matrix_region", "retained"))
    rep_df <- data.frame(layer_id = rep(layer_id, nrow(d)), source_row = rows_in,
      PANEL = rep(panel_idx, nrow(d)), retained = keep, reason = reason, stringsAsFactors = FALSE)
    all_keep <- all(keep)
    dk <- if (all_keep) d else d[keep, , drop = FALSE]
    if (!nrow(dk)) return(list(geom_df = data.frame(), report = rep_df))
    xi_k <- if (all_keep) xi else xi[keep]
    yi_k <- if (all_keep) yi else yi[keep]
    dk$x <- ggchord_matrix_project_1d(x_frame, NULL, dk$pos, location_type = loc1, idx = xi_k)
    dk$y <- ggchord_matrix_project_1d(y_frame, NULL, dk$pos2, location_type = loc2, idx = yi_k)
    dk$source_row <- if (all_keep) rows_in else rows_in[keep]
    dk$layer_id <- rep(layer_id, nrow(dk))
    dk$component <- rep(comp_name, nrow(dk))
    dk$PANEL <- rep(panel_idx, nrow(dk))
    return(list(geom_df = dk, report = rep_df))
  }

  qx <- ggchord_anchor_fraction(loc1); qy <- ggchord_anchor_fraction(loc2)
  out_rows <- list(); rep_list <- list()
  for (k in seq_len(nrow(d))) {
    sr <- rows_in[k]
    xis <- if (!is.na(x_by_inst[as.character(d$seq_id[k])])) unname(x_by_inst[as.character(d$seq_id[k])]) else x_by_ref[[as.character(d$seq_id[k])]] %||% integer()
    yis <- if (!is.na(y_by_inst[as.character(d$seq_id2[k])])) unname(y_by_inst[as.character(d$seq_id2[k])]) else y_by_ref[[as.character(d$seq_id2[k])]] %||% integer()
    if (!length(xis) || !length(yis)) {
      rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
        PANEL = panel_idx, retained = FALSE, reason = "outside_axis_selection", stringsAsFactors = FALSE)
      next
    }
    for (xi in xis) {
      for (yi in yis) {
        if (!isTRUE(mask[yi, xi])) {
          rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
            PANEL = panel_idx, retained = FALSE, reason = "outside_matrix_region", stringsAsFactors = FALSE)
          next
        }
        ax <- x_frame$window_start[xi]; wx <- x_frame$cell_width[xi]; Lx <- x_frame$length[xi]
        ay <- y_frame$window_start[yi]; wy <- y_frame$cell_width[yi]; Ly <- y_frame$length[yi]
        ux <- d$pos[k] - ax + wx * qx; uy <- d$pos2[k] - ay + wy * qy
        if (ux < -1e-9 * max(1, Lx) || ux > Lx + 1e-9 * max(1, Lx) ||
            uy < -1e-9 * max(1, Ly) || uy > Ly + 1e-9 * max(1, Ly)) {
          rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
            PANEL = panel_idx, retained = FALSE, reason = "outside_window", stringsAsFactors = FALSE)
          next
        }
        rep_list[[length(rep_list) + 1L]] <- data.frame(layer_id = layer_id, source_row = sr,
          PANEL = panel_idx, retained = TRUE, reason = "retained", stringsAsFactors = FALSE)
        px <- ggchord_matrix_project_1d(x_frame, x_frame$instance_id[xi], ux, boundary = TRUE)
        py <- ggchord_matrix_project_1d(y_frame, y_frame$instance_id[yi], uy, boundary = TRUE)
        out_rows[[length(out_rows) + 1L]] <- c(k = k, sr = sr, x = px, y = py)
      }
    }
  }
  rep_df <- if (length(rep_list)) do.call(rbind, rep_list) else
    data.frame(layer_id = character(), source_row = integer(), PANEL = integer(),
      retained = logical(), reason = character(), stringsAsFactors = FALSE)
  if (!length(out_rows)) return(list(geom_df = data.frame(), report = rep_df))
  mat <- do.call(rbind, out_rows)
  res <- d[as.integer(mat[, "k"]), , drop = FALSE]
  res$x <- mat[, "x"]; res$y <- mat[, "y"]
  res$source_row <- as.integer(mat[, "sr"])
  res$layer_id <- rep(layer_id, nrow(res))
  res$component <- rep(comp_name, nrow(res))
  res$PANEL <- rep(panel_idx, nrow(res))
  list(geom_df = res, report = rep_df)
}

ggchord_matrix_geometry <- function(plot, for_drawing = FALSE) {
  ggchord_validate_coord_contract(plot)
  keys <- ggchord_facet_vars(plot)
  seqs <- plot$ggchord$data$seq_data
  dom_map <- ggchord_domain_types(seqs, "coord_matrix()")
  seq_is_pt <- ggchord_is_point_domain(unname(dom_map[seqs$seq_id]))
  bad_len <- ifelse(seq_is_pt, seqs$length <= 0, seqs$length < 1)
  if (anyNA(seqs$seq_id) || anyDuplicated(seqs$seq_id) || !is.numeric(seqs$length) ||
      any(!is.finite(seqs$length)) || any(bad_len)) {
    ggchord_stop("coord_matrix(): reference IDs must be unique with positive finite lengths")
  }
  inputs <- list()
  track_layer_indices <- integer()
  for (li in seq_along(plot$layers)) {
    layer <- plot$layers[[li]]
    if (is.null(layer$ggchord_type) || identical(layer$ggchord_type, "seq_group_label")) next
    if (identical(layer$ggchord_type, "seq")) {
      seq_shape <- layer$ggchord_params$seq_profile$name %||% "auto"
      if (seq_shape %in% c("auto", "none")) next
    }
    if (!ggchord_is_matrix_layer(layer)) {
      ggchord_stop("coord_matrix(): use geom_link_point(), geom_link_line(), geom_link_segment(), geom_link_ribbon(), or geom_track_*(); unsupported layer: ", layer$ggchord_type)
    }
    if (identical(layer$ggchord_type, "track")) {
      track_layer_indices <- c(track_layer_indices, li)
      next
    }
    fallback <- ggchord_layer_fallback(layer, plot$ggchord$data)
    source <- ggchord_layer_source(layer, fallback)
    input <- ggchord_resolve_layer_input(layer, fallback, data = source)
    is_pt_layer <- layer$ggchord_type %in% c("link_point", "link")
    role <- if (is_pt_layer) "point_link" else "interval_link"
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
      for (key in intersect(keys, names(source))) {
        if (!identical(as.character(input[[key]]), as.character(source[[key]]))) {
          ggchord_stop(caller, ": prepare canonical ", key, " values before faceting")
        }
      }
    }
    ggchord_check_interval_domain(input, dom_map, caller)
    inputs[[layer$ggchord_layer_id]] <- list(alignment = input)
    if (for_drawing) inputs[[layer$ggchord_layer_id]]$source <- source
  }

  config <- plot$ggchord$matrix_layout %||% layout_matrix()
  seq_pos_scale <- plot$scales$get_scales("seq_position")
  scale_expand <- if (!is.null(seq_pos_scale)) seq_pos_scale$ggchord_expand else NULL
  scale_labels <- if (!is.null(seq_pos_scale) && !is_waiver(seq_pos_scale$ggchord_axis_spec$labels))
    seq_pos_scale$ggchord_axis_spec$labels else NULL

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

  build_panel_axis <- function(axis) {
    base_spec <- ggchord_matrix_build_axis_spec(seqs, config, axis, scale_expand = scale_expand)
    if (!isTRUE(free[[axis]])) return(rep(list(base_spec), count))
    key <- paste0("SCALE_", toupper(axis))
    scales_idx <- panels[[key]]
    frames <- lapply(unique(scales_idx), function(group) {
      selected <- unique(unlist(lapply(membership[scales_idx == group], `[[`, "displayed")))
      local_ids <- base_spec$instance_id[base_spec$instance_id %in% selected |
        base_spec$source_ref_id %in% selected]
      if (!length(local_ids)) ggchord_stop("No complete reference for free Matrix ", axis, " axis")
      sub_cfg <- config
      sub_cfg[[paste0(axis, "_order")]] <- local_ids
      ggchord_matrix_build_axis_spec(seqs, sub_cfg, axis, scale_expand = scale_expand)
    })
    frames[match(scales_idx, unique(scales_idx))]
  }

  x_specs <- build_panel_axis("x")
  y_specs <- build_panel_axis("y")
  x <- vector("list", count); y <- vector("list", count)
  masks <- vector("list", count)
  mm_x_list <- vector("list", count); mm_y_list <- vector("list", count)
  track_mm_budget <- ggchord_matrix_external_track_mm(plot, track_layer_indices)
  for (i in seq_len(count)) {
    fin <- ggchord_matrix_finalize_axes(x_specs[[i]], y_specs[[i]],
      ratio = plot$coordinates$ratio, y_direction = config$y_direction %||% "bottom_to_top",
      track_mm = track_mm_budget)
    x[[i]] <- fin$x; y[[i]] <- fin$y
    mm_x_list[[i]] <- fin$mm_per_ux; mm_y_list[[i]] <- fin$mm_per_uy
    masks[[i]] <- ggchord_matrix_cell_mask(x[[i]], y[[i]], config)
  }

  # Prepare & project Matrix Track layers (reusing ggchord_prepare_track_layers on source domains)
  track_result <- NULL
  if (length(track_layer_indices)) {
    track_seqs <- ggchord_matrix_track_sequences(plot, seqs, x, y)
    plot <- ggchord_prepare_track_layers(plot, track_seqs)
    track_result <- ggchord_matrix_project_tracks(plot, track_layer_indices, x, y, masks,
      mm_x_list, mm_y_list)
  }

  link_layers <- Filter(function(l) !is.null(l$ggchord_type) &&
    l$ggchord_type %in% c("link_point", "link", "link_segment", "ribbon"), plot$layers)
  matrix_layers <- setNames(link_layers, names(inputs))
  geometries <- list(); geom_is_path <- list(); reports <- list()
  for (id in names(inputs)) {
    input <- inputs[[id]]$alignment
    lyr <- matrix_layers[[id]]
    ltype <- lyr$ggchord_type
    caller <- ggchord_layer_input_context(lyr)
    direction <- NULL
    if (identical(ltype, "link_segment")) {
      aggregated <- ggchord_link_is_summary(input)
      if (any(aggregated)) ggchord_stop(caller, ": aggregated intervals cannot be drawn with geom_link_segment()",
        ggchord_input_rows(aggregated))
      direction <- ggchord_reference_direction(input, caller)
      if (anyNA(direction)) ggchord_stop(caller, ": missing link direction (supply strand/strand2 or direction)",
        ggchord_input_rows(is.na(direction)))
    }
    if (is.null(panels)) {
      members <- data.frame(.ggchord_row = seq_len(nrow(input)), PANEL = rep(1L, nrow(input)))
    } else {
      rows <- input[intersect(keys, names(input))]
      rows$.ggchord_row <- seq_len(nrow(input))
      attr(rows, "layout") <- lyr$layout
      members <- plot$facet$map_data(rows, panels, facet$params)
    }
    drawn <- vector("list", count); skipped <- vector("list", count)
    is_path_any <- FALSE
    p <- lyr$ggchord_params
    loc1 <- p$location_type %||% p$route$location_type %||%
      if (ltype %in% c("link_point", "link")) "center" else c("start", "end")
    loc2 <- p$location_type2 %||% p$route$location_type2 %||% loc1

    for (i in seq_len(count)) {
      rows <- members$.ggchord_row[as.integer(members$PANEL) == i]
      d <- input[rows, , drop = FALSE]
      if (ltype %in% c("link_point", "link")) {
        proj <- ggchord_matrix_point_project(d, rows, x[[i]], y[[i]], masks[[i]],
          loc1, loc2, id, i, ltype)
      } else if (identical(ltype, "ribbon")) {
        proj <- ggchord_matrix_ribbon_project(d, rows, x[[i]], y[[i]], masks[[i]],
          loc1, loc2, id, i)
      } else {
        proj <- ggchord_matrix_segment_project(d, rows, x[[i]], y[[i]], masks[[i]],
          direction[rows], loc1, loc2, id, i)
        if (isTRUE(proj$is_path)) is_path_any <- TRUE
      }
      drawn[[i]] <- proj$geom_df
      skipped[[i]] <- proj$report
    }
    non_empty <- Filter(function(z) is.data.frame(z) && nrow(z) > 0L, drawn)
    geometries[[id]] <- if (length(non_empty)) ggchord_rbind_fill(non_empty) else data.frame()
    geom_is_path[[id]] <- is_path_any
    reports[[id]] <- ggchord_rbind_fill(skipped) %||% data.frame()
  }

  report <- ggchord_rbind_fill(reports) %||% data.frame()
  axis_panels <- lapply(seq_len(count), function(i) {
    out <- ggchord_rbind_fill(list(x[[i]], y[[i]]))
    out$PANEL <- i
    attr(out, "piecewise_x") <- attr(x[[i]], "piecewise", exact = TRUE)
    attr(out, "piecewise_y") <- attr(y[[i]], "piecewise", exact = TRUE)
    out
  })
  axis <- if (any(unlist(free))) do.call(rbind, axis_panels) else {
    out <- axis_panels[[1L]]
    out$PANEL <- NULL
    out
  }
  matrix_xlim <- c(min(vapply(x, function(d) min(d$min), numeric(1))),
                   max(vapply(x, function(d) max(d$max), numeric(1))))
  matrix_ylim <- c(min(vapply(y, function(d) min(d$min), numeric(1))),
                   max(vapply(y, function(d) max(d$max), numeric(1))))
  xlim <- if (!is.null(track_result)) track_result$xlim else matrix_xlim
  ylim <- if (!is.null(track_result)) track_result$ylim else matrix_ylim
  # Track axis labels placed inside the panel can extend blank limits past xlim/ylim.
  # Record exact excess padding in mm so Pass 1/2 deducts it cleanly from available_panel_mm.
  ax_pad_mm <- c(0, 0)
  if (!is.null(track_result) && !is.null(track_result$axis_limits) && nrow(track_result$axis_limits)) {
    al <- track_result$axis_limits
    ex_x <- max(0, xlim[1L] - min(al$x, na.rm = TRUE)) + max(0, max(al$x, na.rm = TRUE) - xlim[2L])
    ex_y <- max(0, ylim[1L] - min(al$y, na.rm = TRUE)) + max(0, max(al$y, na.rm = TRUE) - ylim[2L])
    ax_pad_mm <- c(ex_x * mm_x_list[[1L]], ex_y * mm_y_list[[1L]])
  }
  list(
    matrix = TRUE,
    axis_layout = axis,
    x_frames = x,
    y_frames = y,
    cell_masks = masks,
    mm_per_ux = mm_x_list[[1L]],
    mm_per_uy = mm_y_list[[1L]],
    matrix_solved_units = c(x = 1 / mm_x_list[[1L]], y = 1 / mm_y_list[[1L]]),
    matrix_axis_pad_mm = ax_pad_mm,
    alignment = geometries,
    geom_is_path = geom_is_path,
    layer_inputs = inputs,
    connection_report = report,
    track_result = track_result,
    prepared_track_layers = if (length(track_layer_indices)) setNames(plot$layers[track_layer_indices],
      vapply(plot$layers[track_layer_indices], function(l) l$ggchord_layer_id, character(1L))) else NULL,
    facet_layout = facet$panels,
    domain_type = dom_map,
    seqs = as.character(seqs$seq_id),
    axis_panels = axis_panels,
    free_axes = free,
    scale_labels = scale_labels,
    matrix_xlim = matrix_xlim,
    matrix_ylim = matrix_ylim,
    xlim = xlim,
    ylim = ylim,
    rotation = 0,
    ratio = plot$coordinates$ratio
  )
}

ggchord_prepare_matrix <- function(plot) {
  plot <- ggchord_prepare_position_scales(ggchord_register_layers(plot))
  plot$scales <- plot$scales$clone()
  layout <- ggchord_matrix_geometry(plot, for_drawing = TRUE)
  config <- plot$ggchord$matrix_layout %||% layout_matrix()
  group_sides <- character()
  diagnostics <- list()
  track_drawn_owners <- list()

  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (is.null(layer$ggchord_type)) next
    if (identical(layer$ggchord_type, "seq")) {
      plot$layers[[i]] <- ggplot2::geom_blank(data = data.frame(), inherit.aes = FALSE)
      next
    }
    if (identical(layer$ggchord_type, "seq_group_label")) {
      geometry <- ggchord_axis_group_labels(layer, layout$axis_layout, layout)
      group_sides <- unique(c(group_sides, attr(geometry, "ggchord_matrix_group_sides")))
      plot$layers[[i]] <- reconstruct_layer(layer, geometry, ggchord_effective_mapping(layer))
      layout$layer_geometry[[layer$ggchord_layer_id]] <- list(seq_group_label = geometry)
      next
    }
    if (identical(layer$ggchord_type, "track")) {
      owner <- layer$ggchord_layer_id
      prep_layer <- layout$prepared_track_layers[[owner]] %||% layer
      prep_layer <- ggchord_bind_visual_mapping(prep_layer, plot)
      t_geom <- layout$track_result$layer_geoms[[owner]] %||% ggchord_empty_track_geometry()
      t_data <- prep_layer$ggchord_input_data
      drawn_l <- ggchord_draw_layer(prep_layer, ggchord_attach_input_columns(t_geom, t_data), t_data)
      if (!is.null(layout$facet_layout) && nrow(t_geom)) drawn_l$data$.ggchord_panel <- t_geom$PANEL
      plot$layers[[i]] <- drawn_l
      track_drawn_owners[[owner]] <- drawn_l
      next
    }
    layer <- ggchord_resolve_style_defaults(layer, plot$mapping)
    layer <- ggchord_bind_visual_mapping(layer, plot)
    inputs <- layout$layer_inputs[[layer$ggchord_layer_id]]
    layout$layer_inputs[[layer$ggchord_layer_id]]$source <- NULL
    layer$ggchord_resolved_input <- inputs$alignment
    geometry <- layout$alignment[[layer$ggchord_layer_id]]
    ltype <- layer$ggchord_type
    mapping <- ggchord_effective_mapping(layer)
    caller <- ggchord_layer_input_context(layer)

    diag_row <- ggchord_matrix_diagnose_layer(layer, mapping, caller)
    if (!is.null(diag_row)) diagnostics[[length(diagnostics) + 1L]] <- diag_row

    if (!nrow(geometry)) {
      plot$layers[[i]] <- reconstruct_layer(layer, data.frame(), mapping = aes())
      plot$layers[[i]]$inherit.aes <- FALSE
      next
    }

    drawing <- inputs$alignment[geometry$source_row, , drop = FALSE]
    if (is.null(layer$ggchord_params$source_stat) &&
        identical(NROW(inputs$source), NROW(inputs$alignment))) {
      restore <- names(inputs$source)
      drawing[restore] <- inputs$source[geometry$source_row, restore, drop = FALSE]
    }

    is_path_seg <- identical(ltype, "link_segment") && isTRUE(layout$geom_is_path[[layer$ggchord_layer_id]])
    if (identical(ltype, "ribbon")) {
      layer$geom <- ggplot2::GeomRect
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      layer$aes_params <- layer$aes_params[intersect(names(layer$aes_params),
        layer$geom$aesthetics())]
      mapping[intersect(names(mapping), c("x", "y", "group"))] <- NULL
    } else if (identical(ltype, "link")) {
      layer$geom <- ggplot2::GeomPoint
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      layer$aes_params <- layer$aes_params[intersect(names(layer$aes_params),
        c("colour", "alpha"))]
      mapping[intersect(names(mapping), c("linewidth", "linetype", "group"))] <- NULL
    } else if (identical(ltype, "link_segment")) {
      layer$geom <- if (is_path_seg) ggplot2::GeomPath else ggplot2::GeomSegment
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      layer$aes_params <- layer$aes_params[intersect(names(layer$aes_params),
        layer$geom$aesthetics())]
      if (!is_path_seg) mapping$group <- NULL
    } else if (identical(ltype, "link_point")) {
      layer$geom <- ggplot2::GeomPoint
      layer$geom_params <- layer$geom_params[intersect(names(layer$geom_params),
        c(layer$geom$parameters(TRUE), "na.rm"))]
      layer$aes_params <- layer$aes_params[intersect(names(layer$aes_params),
        layer$geom$aesthetics())]
      mapping$group <- NULL
    }

    axes <- if (ltype %in% c("link_point", "link")) c("x", "y") else
      if (identical(ltype, "ribbon")) c("xmin", "xmax", "ymin", "ymax") else
      if (is_path_seg) c("x", "y", "group") else c("x", "y", "xend", "yend")

    for (axis_col in axes) {
      field <- tail(make.unique(c(names(drawing), paste0(".ggchord_", axis_col))), 1L)
      drawing[[field]] <- geometry[[axis_col]]
      mapping[[axis_col]] <- new_quosure(sym(field), emptyenv())
    }
    if (!is.null(layout$facet_layout)) drawing$.ggchord_panel <- geometry$PANEL
    plot$layers[[i]] <- reconstruct_layer(layer, drawing, mapping)
    if (!is.null(layout$facet_layout)) plot$layers[[i]]$layout <- NULL
  }

  # Append Track numerical axis layers if any
  if (!is.null(layout$track_result) && length(layout$track_result$axes)) {
    style_fields <- c("axis_line_params", "axis_tick_params", "axis_text_params",
      "axis_title_params", "axis_check_overlap")
    for (ax_spec in layout$track_result$axes) {
      owner_layer <- track_drawn_owners[[ax_spec$owner]]
      if (is.null(owner_layer)) next
      owner_copy <- ggproto(NULL, owner_layer)
      owner_copy$geom_params[style_fields] <- ax_spec$style[style_fields]
      plot$layers[[length(plot$layers) + 1L]] <- ggchord_track_axis_layer(owner_copy, ax_spec$data)
    }
  }

  if (length(diagnostics)) {
    layout$diagnostics <- ggchord_rbind_fill(c(list(layout$diagnostics), diagnostics))
  }

  plot <- ggchord_add_link_scales(plot)
  plot <- ggchord_track_mapping_titles(plot)

  # Adaptive point-domain formatter (prevents duplicate ticks & duplicate header bounds)
  fmt_pt_vals <- function(v) {
    if (!length(v)) return(character())
    for (dg in c(4L, 7L, 12L, 15L)) {
      s <- format(signif(v, dg), trim = TRUE, scientific = FALSE, digits = dg)
      if (!anyDuplicated(s) || length(unique(v)) < length(v)) return(s)
    }
    format(v, trim = TRUE, scientific = FALSE, digits = 15L)
  }

  axis_display <- config$axis_display %||% "default"
  xf <- layout$x_frames[[1L]]; yf <- layout$y_frames[[1L]]
  mask <- layout$cell_masks[[1L]]
  has_diag_track <- isTRUE(layout$track_result$has_diag)
  n_diag_tr <- if (has_diag_track) length(layout$track_result$diag_cols) else 0L

  # Determine which Y rows actually need reference Y ticks in "outer" mode:
  # any row whose ONLY occupied cell is a diagonal reuse Track skips the reference Y axis.
  y_row_needs_ref_axis <- vapply(seq_len(nrow(yf)), function(r) {
    other_cols <- setdiff(seq_len(nrow(xf)), r)
    has_offdiag <- length(other_cols) > 0L && any(mask[r, other_cols])
    if (has_offdiag) return(TRUE)
    is_diag_track_cell <- has_diag_track && r <= n_diag_tr
    if (is_diag_track_cell) return(FALSE)
    r <= nrow(xf) && isTRUE(mask[r, r])
  }, logical(1L))
  x_col_needs_ref_axis <- vapply(seq_len(nrow(xf)), function(c_i) {
    any(mask[, c_i]) || (has_diag_track && c_i <= n_diag_tr)
  }, logical(1L))

  # Compute per-segment tick positions (shared between reference axes and cell gridlines!)
  axis_ticks_proj <- list(x = vector("list", nrow(xf)), y = vector("list", nrow(yf)))
  axis_ticks_lbl <- list(x = vector("list", nrow(xf)), y = vector("list", nrow(yf)))

  for (axis in c("x", "y")) {
    frame <- if (axis == "x") xf else yf
    total_span <- max(frame$max) - min(frame$min)
    is_pt_vec <- ggchord_is_point_domain(frame$domain_type)
    axis_origins <- frame$window_start
    axis_ends <- frame$window_end
    for (k in seq_len(nrow(frame))) {
      is_pt_k <- is_pt_vec[k]
      extent <- c(axis_origins[k], axis_ends[k])
      if (identical(axis_display, "outer")) {
        pos <- pretty(extent, n = 4L)
        pos <- pos[pos >= extent[1L] - 1e-10 * max(1, frame$length[k]) &
                   pos <= extent[2L] + 1e-10 * max(1, frame$length[k])]
        pos <- pmax(extent[1L], pmin(extent[2L], pos))
        pos <- sort(unique(pos))
        if (length(pos) < 2L) pos <- sort(unique(extent))
      } else if (nrow(frame) > 1L) {
        pos <- pretty(extent, n = 2)
        min_edge <- max(0.28 * frame$length[k], 0.08 * total_span / max(frame$scale[k], 1e-12))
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
      axis_ticks_proj[[axis]][[k]] <- ggchord_matrix_project_1d(frame, NULL, pos, idx = rep(k, length(pos)))
      axis_ticks_lbl[[axis]][[k]] <- if (is.function(layout$scale_labels)) {
        ggchord_axis_label_text(layout$scale_labels(pos))
      } else if (is_pt_k) {
        fmt_pt_vals(pos)
      } else {
        format(pos, trim = TRUE, scientific = FALSE,
          big.mark = if (nrow(frame) > 1L && !identical(axis_display, "outer")) "," else "")
      }
    }
  }

  # Build X & Y continuous scales
  outer_label_layers <- list()
  for (axis in c("x", "y")) {
    frame <- if (axis == "x") xf else yf
    if (plot$scales$has_scale(axis)) {
      if (is_waiver(plot$scales$get_scales(axis)$name) && !axis %in% names(plot$labels)) {
        role <- if (axis == "x") "Query" else "Subject"
        what <- if (nrow(frame) == 1L && !isTRUE(layout$free_axes[[axis]]))
          paste0(": ", frame$instance_id) else " position"
        plot$labels[[axis]] <- paste0(role, what)
      }
      next
    }
    scale <- if (axis == "x") scale_x_continuous else scale_y_continuous
    if (isTRUE(layout$free_axes[[axis]])) {
      name <- if (axis == "x") "Query position" else "Subject position"
      plot$scales$add(scale(name = name))
      next
    }
    if (identical(axis_display, "none")) {
      plot$scales$add(scale(name = NULL, breaks = NULL, labels = NULL))
      next
    }
    if (identical(axis_display, "outer")) {
      keep_seg <- if (axis == "x") x_col_needs_ref_axis else y_row_needs_ref_axis
      all_br <- unlist(axis_ticks_proj[[axis]][keep_seg])
      all_lb <- unlist(axis_ticks_lbl[[axis]][keep_seg])
      if (length(all_br)) {
        ord_br <- order(all_br)
        all_br <- all_br[ord_br]; all_lb <- all_lb[ord_br]
      }
      plot$scales$add(scale(name = NULL, breaks = all_br, labels = all_lb,
        guide = guide_axis(check.overlap = TRUE)))
      # Add crisp outer variable/reference names centered on each active column / row
      if (any(keep_seg)) {
        metric_x <- 1 / (layout$mm_per_ux %||% 20)
        metric_y <- 1 / (layout$mm_per_uy %||% 20)
        centers <- (frame$min[keep_seg] + frame$max[keep_seg]) / 2
        lbls <- frame$instance_id[keep_seg]
        if (axis == "x") {
          lbl_df <- data.frame(
            x = centers,
            y = rep(layout$ylim[1L] - 7.5 * metric_y, length(centers)),
            label = lbls, stringsAsFactors = FALSE
          )
          outer_label_layers[[length(outer_label_layers) + 1L]] <- ggplot2::geom_text(
            data = lbl_df, aes(x = !!sym("x"), y = !!sym("y"), label = !!sym("label")),
            inherit.aes = FALSE, show.legend = FALSE, size = 3.2, vjust = 1, colour = "#222222"
          )
        } else {
          lbl_df <- data.frame(
            x = rep(layout$xlim[1L] - 11.0 * metric_x, length(centers)),
            y = centers,
            label = lbls, stringsAsFactors = FALSE
          )
          outer_label_layers[[length(outer_label_layers) + 1L]] <- ggplot2::geom_text(
            data = lbl_df, aes(x = !!sym("x"), y = !!sym("y"), label = !!sym("label")),
            inherit.aes = FALSE, show.legend = FALSE, size = 3.2, angle = 90, vjust = 0, colour = "#222222"
          )
        }
      }
      next
    }

    # Standard "default" mode (preserves Dotplot / Hi-C dual axes, with adaptive header precision!)
    is_pt_vec <- ggchord_is_point_domain(frame$domain_type)
    axis_origins <- frame$window_start; axis_ends <- frame$window_end
    start_fmt <- character(nrow(frame))
    end_fmt <- character(nrow(frame))
    for (k in seq_len(nrow(frame))) {
      if (is_pt_vec[k]) {
        pair_f <- fmt_pt_vals(c(axis_origins[k], axis_ends[k]))
        start_fmt[k] <- pair_f[1L]; end_fmt[k] <- pair_f[2L]
      } else {
        start_fmt[k] <- format(axis_origins[k], trim = TRUE, scientific = FALSE, big.mark = ",")
        end_fmt[k] <- format(axis_ends[k], trim = TRUE, scientific = FALSE, big.mark = ",")
      }
    }
    segment_labels <- paste0(frame$instance_id, "\n", start_fmt, "-", end_fmt)
    centers <- (frame$min + frame$max) / 2
    all_br <- unlist(axis_ticks_proj[[axis]]); all_lb <- unlist(axis_ticks_lbl[[axis]])
    ord_br <- order(all_br)
    all_br <- all_br[ord_br]; all_lb <- all_lb[ord_br]
    ord_c <- order(centers)
    centers <- centers[ord_c]; segment_labels <- segment_labels[ord_c]

    if (nrow(frame) > 1L) {
      header <- ggplot2::dup_axis(name = NULL, breaks = centers, labels = segment_labels,
        guide = guide_axis(check.overlap = FALSE))
      if (axis == "x") {
        plot$scales$add(scale(name = "Query position",
          breaks = all_br, labels = all_lb, sec.axis = header,
          guide = guide_axis(check.overlap = TRUE, n.dodge = 2)))
      } else {
        local <- ggplot2::dup_axis(name = "Subject position",
          breaks = all_br, labels = all_lb, guide = guide_axis(check.overlap = TRUE))
        plot$scales$add(scale(name = "Subject sequence", breaks = centers,
          labels = segment_labels, sec.axis = local,
          guide = guide_axis(check.overlap = FALSE)))
      }
    } else {
      plot$scales$add(scale(name = paste0(if (axis == "x") "Query" else "Subject",
        ": ", frame$instance_id),
        breaks = all_br, labels = all_lb,
        guide = guide_axis(check.overlap = TRUE)))
    }
  }

  blank <- do.call(rbind, lapply(seq_along(layout$x_frames), function(p_i) {
    bx <- if (!is.null(layout$track_result)) layout$track_result$track_bands_info[[p_i]]$xlim else
      c(min(layout$x_frames[[p_i]]$min), max(layout$x_frames[[p_i]]$max))
    by <- if (!is.null(layout$track_result)) layout$track_result$track_bands_info[[p_i]]$ylim else
      c(min(layout$y_frames[[p_i]]$min), max(layout$y_frames[[p_i]]$max))
    data.frame(x = bx, y = by, .ggchord_panel = p_i)
  }))
  if (!is.null(layout$track_result) && !is.null(layout$track_result$axis_limits)) {
    ax_lim <- layout$track_result$axis_limits
    ax_lim$.ggchord_panel <- 1L
    blank <- rbind(blank, ax_lim)
  }
  plot$layers[[length(plot$layers) + 1L]] <- ggplot2::geom_blank(
    data = blank, aes(x, y), inherit.aes = FALSE)
  if (!is.null(layout$facet_layout))
    plot$facet <- ggchord_precomputed_facet(plot$facet, layout$facet_layout)

  # Draw cell background fills, aligned region gridlines, and cell borders
  cs <- config$cell_style
  if (!any(unlist(layout$free_axes)) && (nrow(xf) > 1L || nrow(yf) > 1L || !is.null(cs))) {
    cells <- expand.grid(query = seq_len(nrow(xf)), subject = seq_len(nrow(yf)))
    active <- mask[cbind(cells$subject, cells$query)]
    if (has_diag_track) {
      diag_hit <- cells$query == cells$subject & cells$query <= n_diag_tr
      active <- active | diag_hit
    }
    cells <- cells[active, , drop = FALSE]
    if (nrow(cells)) {
      cells$xmin <- xf$min[cells$query]; cells$xmax <- xf$max[cells$query]
      cells$ymin <- yf$min[cells$subject]; cells$ymax <- yf$max[cells$subject]
      nt <- plot$ggchord$native_theme
      pb_user <- if (!is.null(nt)) nt$panel.border else NULL
      border_fallback_col <- if (inherits(pb_user, "element_blank")) {
        NA_character_
      } else if (inherits(pb_user, "element_rect")) {
        pb_user$colour %||% "#A9BBB4"
      } else "#A9BBB4"
      border_fallback_lw <- if (inherits(pb_user, "element_blank")) {
        0
      } else if (inherits(pb_user, "element_rect")) {
        pb_user$linewidth %||% 0.35
      } else 0.35

      if (is.null(cs)) {
        bg_cols <- ifelse((cells$query + cells$subject) %% 2 == 0, "#F0F6F3", "#FFFFFF")
        bg_layer <- ggplot2::geom_rect(data = cells,
          aes(xmin = !!sym("xmin"), xmax = !!sym("xmax"),
              ymin = !!sym("ymin"), ymax = !!sym("ymax")),
          inherit.aes = FALSE, show.legend = FALSE,
          fill = bg_cols, colour = border_fallback_col, linewidth = border_fallback_lw)
        plot$layers <- c(list(bg_layer), plot$layers)
      } else {
        # Resolve per-region styling (lower / upper / diag inheriting from default)
        def_st <- cs$default %||% list()
        get_reg <- function(r, c_i) if (r == c_i) "diag" else if (r > c_i) "lower" else "upper"
        regs <- mapply(get_reg, cells$subject, cells$query, USE.NAMES = FALSE)
        resolve_attr <- function(attr_nm, fallback) {
          is_num <- is.numeric(fallback)
          vapply(regs, function(rg) {
            entry <- cs[[rg]]
            val <- if (!is.null(entry) && attr_nm %in% names(entry)) entry[[attr_nm]] else
              if (attr_nm %in% names(def_st)) def_st[[attr_nm]] else fallback
            if (is_num) as.numeric(val) else as.character(val)
          }, if (is_num) numeric(1L) else character(1L))
        }
        cells$fill_col <- resolve_attr("fill", "#FFFFFF")
        cells$border_col <- resolve_attr("colour", border_fallback_col)
        cells$border_lw <- resolve_attr("linewidth", border_fallback_lw)
        cells$grid_mode <- resolve_attr("grid", "none")

        under_layers <- list()
        has_fill <- !is.na(cells$fill_col)
        if (any(has_fill)) {
          cells_f <- cells[has_fill, , drop = FALSE]
          under_layers[[length(under_layers) + 1L]] <- ggplot2::geom_rect(
            data = cells_f,
            aes(xmin = !!sym("xmin"), xmax = !!sym("xmax"),
                ymin = !!sym("ymin"), ymax = !!sym("ymax")),
            inherit.aes = FALSE, show.legend = FALSE, fill = cells_f$fill_col, colour = NA
          )
        }
        # Aligned per-region gridlines inheriting from theme(panel.grid.major.x/.y)
        if (any(cells$grid_mode != "none")) {
          gx_el <- if (!is.null(nt)) nt$panel.grid.major.x %||% nt$panel.grid.major %||% nt$panel.grid else NULL
          gy_el <- if (!is.null(nt)) nt$panel.grid.major.y %||% nt$panel.grid.major %||% nt$panel.grid else NULL
          resolve_grid_style <- function(el) {
            if (inherits(el, "element_blank")) return(NULL)
            list(
              colour = if (inherits(el, "element_line") && !is.null(el$colour) && !is.na(el$colour)) el$colour else "#E5E7EB",
              linewidth = if (inherits(el, "element_line") && !is.null(el$linewidth) && !is.na(el$linewidth)) el$linewidth else 0.28,
              linetype = if (inherits(el, "element_line") && !is.null(el$linetype) && !is.na(el$linetype)) el$linetype else "solid"
            )
          }
          gx_st <- resolve_grid_style(gx_el)
          gy_st <- resolve_grid_style(gy_el)
          gx_list <- list(); gy_list <- list()
          for (ci in seq_len(nrow(cells))) {
            gmode <- cells$grid_mode[ci]
            if (!is.null(gx_st) && gmode %in% c("x", "both")) {
              tx <- axis_ticks_proj$x[[cells$query[ci]]]
              if (length(tx)) {
                gx_list[[length(gx_list) + 1L]] <- data.frame(
                  x = tx, xend = tx,
                  y = rep(cells$ymin[ci], length(tx)), yend = rep(cells$ymax[ci], length(tx))
                )
              }
            }
            if (!is.null(gy_st) && gmode %in% c("y", "both")) {
              ty <- axis_ticks_proj$y[[cells$subject[ci]]]
              if (length(ty)) {
                gy_list[[length(gy_list) + 1L]] <- data.frame(
                  x = rep(cells$xmin[ci], length(ty)), xend = rep(cells$xmax[ci], length(ty)),
                  y = ty, yend = ty
                )
              }
            }
          }
          if (length(gx_list)) {
            gx_segs <- ggchord_rbind_fill(gx_list)
            if (NROW(gx_segs)) under_layers[[length(under_layers) + 1L]] <- ggplot2::geom_segment(
              data = gx_segs,
              aes(x = !!sym("x"), xend = !!sym("xend"), y = !!sym("y"), yend = !!sym("yend")),
              inherit.aes = FALSE, show.legend = FALSE,
              colour = gx_st$colour, linewidth = gx_st$linewidth, linetype = gx_st$linetype
            )
          }
          if (length(gy_list)) {
            gy_segs <- ggchord_rbind_fill(gy_list)
            if (NROW(gy_segs)) under_layers[[length(under_layers) + 1L]] <- ggplot2::geom_segment(
              data = gy_segs,
              aes(x = !!sym("x"), xend = !!sym("xend"), y = !!sym("y"), yend = !!sym("yend")),
              inherit.aes = FALSE, show.legend = FALSE,
              colour = gy_st$colour, linewidth = gy_st$linewidth, linetype = gy_st$linetype
            )
          }
        }
        plot$layers <- c(under_layers, plot$layers)
        # Draw cell borders on top of gridlines & data (skipping cells with colour = NA!)
        has_border <- !is.na(cells$border_col) & cells$border_lw > 0
        if (any(has_border)) {
          cells_b <- cells[has_border, , drop = FALSE]
          plot$layers[[length(plot$layers) + 1L]] <- ggplot2::geom_rect(
            data = cells_b,
            aes(xmin = !!sym("xmin"), xmax = !!sym("xmax"),
                ymin = !!sym("ymin"), ymax = !!sym("ymax")),
            inherit.aes = FALSE, show.legend = FALSE, fill = NA,
            colour = cells_b$border_col, linewidth = cells_b$border_lw
          )
        }
      }
    }
  }

  if (length(outer_label_layers)) {
    plot$layers <- c(plot$layers, outer_label_layers)
  }

  need_unclipped <- (length(group_sides) > 0L || length(outer_label_layers) > 0L) && !any(unlist(layout$free_axes))
  if (need_unclipped) {
    # Construct a fresh CoordMatrix copy so per-render limits/clip never mutate the source plot object!
    oc <- plot$coordinates
    plot$coordinates <- coord_matrix(
      ratio = oc$ratio,
      xlim = oc$limits$x %||% layout$xlim,
      ylim = oc$limits$y %||% layout$ylim,
      expand = oc$expand %||% FALSE,
      clip = "off",
      fit = oc$fit %||% "geometry"
    )
  }
  base <- ggplot2::theme_gray()
  axes_th <- base[grepl("^axis\\.", names(base))]
  plot$theme <- plot$theme + do.call(theme, axes_th) + theme(
    axis.line = ggchord_theme_element(plot, "ggchord.axis.line"),
    axis.text = ggchord_theme_element(plot, "ggchord.axis.text"),
    axis.ticks = ggchord_theme_element(plot, "ggchord.axis.ticks"))
  if (identical(axis_display, "outer")) {
    plot$theme <- plot$theme + theme(
      axis.line = element_blank(),
      plot.margin = margin(t = 8, r = 10, b = 22, l = 28, unit = "pt")
    )
  } else if (identical(axis_display, "none")) {
    plot$theme <- plot$theme + theme(
      axis.line = element_blank(), axis.ticks = element_blank(),
      axis.text = element_blank(), axis.title = element_blank()
    )
  }
  if ("top" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.text.x.top = element_text(margin = margin(t = 9, b = 2, unit = "mm")))
  if ("right" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.y.right = element_text(margin = margin(l = 2, r = 11, unit = "mm")))
  if ("bottom" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.x.bottom = element_text(margin = margin(t = 2, b = 9, unit = "mm")))
  if ("left" %in% group_sides)
    plot$theme <- plot$theme + theme(axis.title.y.left = element_text(margin = margin(l = 9, r = 2, unit = "mm")))
  if (!is.null(plot$ggchord$native_theme)) plot$theme <- plot$theme + plot$ggchord$native_theme
  # When cell_style draws cell-level aligned gridlines, suppress panel-wide
  # background gridlines so inactive regions (e.g. upper triangle) remain clean.
  if (!is.null(cs)) {
    plot$theme <- plot$theme + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
  }
  ggchord_cache_layout(plot, layout)
  plot
}
