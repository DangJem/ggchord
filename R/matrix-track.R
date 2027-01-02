# Matrix Track host layout, grouped scale training, geometry projection,
# and Track numerical axis rendering.
# Reuses ggchord_prepare_track_layers(), ggchord_train_track_scale(),
# ggchord_grouped_track_domains(), ggchord_track_native_geometry(),
# ggchord_track_points(), ggchord_track_axis_geometry(), and
# ggchord_matrix_project_1d() without introducing Matrix-only Track geoms.

ggchord_matrix_track_sequences <- function(plot, seqs, x_frames, y_frames) {
  track_layers <- Filter(function(l) identical(l$ggchord_type, "track"), plot$layers)
  if (!length(track_layers)) return(seqs)
  # Build a union reference table if any Track layer explicitly references
  # window instance_ids not present in base seqs$seq_id.
  extra <- list()
  seen <- as.character(seqs$seq_id)
  for (fr in c(x_frames, y_frames)) {
    novel <- which(!fr$instance_id %in% seen)
    if (length(novel)) {
      sub <- data.frame(
        seq_id = fr$instance_id[novel],
        length = fr$length[novel],
        domain_type = fr$domain_type[novel],
        topology = rep("linear", length(novel)),
        .domain_start = fr$window_start[novel],
        .domain_end = fr$window_end[novel],
        stringsAsFactors = FALSE
      )
      extra[[length(extra) + 1L]] <- sub
      seen <- c(seen, sub$seq_id)
    }
  }
  if (!length(extra)) return(seqs)
  ggchord_rbind_fill(c(list(seqs), extra))
}

# Convert Track source coordinates (from ggchord_prepare_track_layers) into
# window-local [0, L] coordinates for one Matrix axis display instance.
ggchord_matrix_track_local_coords <- function(d, p, ws, cw) {
  is_pt <- (cw == 0)
  out <- d
  is_cov <- identical(p$native_stat, "coverage")
  if (is.null(p$native_geom)) {
    # Pure geom_track_interval()
    loc <- p$location_type %||% c("start", "end")
    q1 <- ggchord_anchor_fraction(loc[1L])
    q2 <- ggchord_anchor_fraction(loc[2L])
    out$start <- d$start - ws + cw * q1
    out$end <- d$end - ws + cw * q2
    out$pos <- (out$start + out$end) / 2
    return(out)
  }
  if (is_cov) {
    shift <- if (is_pt) ws else (ws - 1)
    out$start <- d$start - shift
    out$end <- d$end - shift
    out$pos <- (out$start + out$end) / 2
    return(out)
  }
  if (identical(p$native_geom, "rect")) {
    loc <- p$location_type %||% c("start", "end")
    q1 <- ggchord_anchor_fraction(loc[1L])
    q2 <- ggchord_anchor_fraction(loc[2L])
    out$start <- d$start - ws + cw * q1
    out$end <- d$end - ws + cw * q2
    out$pos <- (out$start + out$end) / 2
    return(out)
  }
  if (identical(p$native_geom, "segment")) {
    loc <- p$location_type %||% if (isTRUE(p$segment_interval_x)) c("start", "end") else c("center", "center")
    q1 <- ggchord_anchor_fraction(loc[1L])
    q2 <- ggchord_anchor_fraction(loc[2L])
    out$pos <- d$pos - ws + cw * q1
    if (!is.null(d$xend)) out$xend <- d$xend - ws + cw * q2
    out$start <- out$pos
    out$end <- out$xend %||% out$pos
    return(out)
  }
  q_pos <- ggchord_anchor_fraction(p$location_type %||% "center")
  out$pos <- d$pos - ws + cw * q_pos
  if (!is.null(d$xend)) out$xend <- d$xend - ws + cw * 0.5
  out$start <- d$start - ws + cw * 0.5
  out$end <- d$end - ws + cw * 0.5
  out
}

# Allocate external marginal bands (top/bottom/left/right) and diagonal reuse
# cells (region = 'diag') for one Matrix panel.
ggchord_matrix_track_bands <- function(plot, track_ids, x_frame, y_frame, mask,
    mm_per_ux, mm_per_uy) {
  bands_cfg <- plot$ggchord$track_bands
  if (!length(track_ids) || !length(bands_cfg)) {
    return(list(
      placements = list(),
      has_diag = FALSE,
      diag_cols = integer(),
      xlim = c(min(x_frame$min), max(x_frame$max)),
      ylim = c(min(y_frame$min), max(y_frame$max))
    ))
  }
  x_lo <- min(x_frame$min); x_hi <- max(x_frame$max)
  y_lo <- min(y_frame$min); y_hi <- max(y_frame$max)
  cursors <- list(top = y_hi, bottom = y_lo, right = x_hi, left = x_lo)

  active_ids <- intersect(names(bands_cfg), unique(track_ids))
  orders <- vapply(active_ids, function(id) bands_cfg[[id]]$track_order %||% 1L, numeric(1L))
  active_ids <- active_ids[order(orders, active_ids)]

  placements <- list()
  has_diag <- FALSE
  n_diag <- min(nrow(x_frame), nrow(y_frame))

  for (id in active_ids) {
    band <- bands_cfg[[id]]
    side <- band$side
    if (identical(side, "diag")) {
      has_diag <- TRUE
      placements[[id]] <- list(
        track_id = id,
        side = "diag",
        space_mode = "region_reuse",
        host_axis = "x",
        n_diag = n_diag,
        axis_show = isTRUE(band$axis_show),
        axis_position = band$axis_position %||% "start",
        width_mm = mean((y_frame$max[seq_len(n_diag)] - y_frame$min[seq_len(n_diag)]) * mm_per_uy)
      )
      next
    }
    w_mm <- as.numeric(unlist(band$width, use.names = FALSE)[1L])
    g_mm <- as.numeric(unlist(band$gap, use.names = FALSE)[1L])
    horizontal <- side %in% c("top", "bottom")
    mm_per_u <- if (horizontal) mm_per_uy else mm_per_ux
    dir_sign <- if (side %in% c("top", "right")) 1 else -1
    near <- cursors[[side]] + dir_sign * (g_mm / mm_per_u)
    far <- near + dir_sign * (w_mm / mm_per_u)
    cursors[[side]] <- far
    placements[[id]] <- list(
      track_id = id,
      side = side,
      space_mode = "external",
      host_axis = if (horizontal) "x" else "y",
      near = near,
      far = far,
      dir = dir_sign,
      width_u = abs(far - near),
      width_mm = w_mm,
      gap_mm = g_mm,
      axis_show = isTRUE(band$axis_show),
      axis_position = band$axis_position %||% "start"
    )
  }

  list(
    placements = placements,
    has_diag = has_diag,
    diag_cols = if (has_diag) seq_len(n_diag) else integer(),
    xlim = c(min(x_lo, cursors$left), max(x_hi, cursors$right)),
    ylim = c(min(y_lo, cursors$bottom), max(y_hi, cursors$top))
  )
}

# Compute Track geometry and Track numerical axes across all Matrix panels.
ggchord_matrix_project_tracks <- function(plot, track_layer_indices, x_frames, y_frames,
    masks, mm_x_list, mm_y_list) {
  n_panels <- length(x_frames)
  if (!length(track_layer_indices)) {
    return(list(
      layer_geoms = list(),
      axes = list(),
      has_diag = FALSE,
      diag_cols = integer(),
      track_bands_info = vector("list", n_panels),
      xlim = c(min(vapply(x_frames, function(d) min(d$min), numeric(1L))),
               max(vapply(x_frames, function(d) max(d$max), numeric(1L)))),
      ylim = c(min(vapply(y_frames, function(d) min(d$min), numeric(1L))),
               max(vapply(y_frames, function(d) max(d$max), numeric(1L))))
    ))
  }

  track_layers <- plot$layers[track_layer_indices]
  t_ids <- vapply(track_layers, function(l) l$ggchord_params$track_id, character(1L))
  l_ids <- vapply(track_layers, function(l) l$ggchord_layer_id, character(1L))
  t_data <- lapply(track_layers, function(l) l$ggchord_input_data)

  # 1. Allocate band placements per panel
  panel_bands <- vector("list", n_panels)
  has_diag_any <- FALSE
  for (p_i in seq_len(n_panels)) {
    panel_bands[[p_i]] <- ggchord_matrix_track_bands(
      plot, t_ids, x_frames[[p_i]], y_frames[[p_i]], masks[[p_i]],
      mm_x_list[[p_i]], mm_y_list[[p_i]]
    )
    if (isTRUE(panel_bands[[p_i]]$has_diag)) has_diag_any <- TRUE
  }

  # 2. Expand Track rows onto displayed host instances so instance-level
  # scale_for(by = ~ instance_id) and window clipping work identically.
  expand_for_panel <- function(layer, d, pl, xf, yf) {
    host_frame <- if (identical(pl$host_axis, "x")) xf else yf
    n_k <- if (identical(pl$side, "diag")) pl$n_diag else nrow(host_frame)
    if (!nrow(d) || n_k == 0L) {
      return(list(data = d[FALSE, , drop = FALSE], inst_id = character(), inst_k = integer(), orig_row = integer()))
    }
    parts <- list()
    inst_ids <- list()
    inst_ks <- list()
    orig_rows <- list()
    for (k in seq_len(n_k)) {
      inst_id <- host_frame$instance_id[k]
      src_id <- host_frame$source_ref_id[k]
      hit <- which(as.character(d$seq_id) == inst_id)
      matched_by_inst <- length(hit) > 0L
      if (!matched_by_inst) hit <- which(as.character(d$seq_id) == src_id)
      if (!length(hit)) next
      # When projecting source-level observations onto a display window narrower
      # than the source domain, retain only observations overlapping this window
      # so instance-scoped scales (by = ~ instance_id) train on visible window data
      # while keeping upstream source-domain statistics untouched.
      is_win <- !matched_by_inst && (host_frame$window_start[k] != host_frame$.domain_start[k] ||
        host_frame$instance_id[k] != host_frame$source_ref_id[k])
      if (is_win) {
        ws_k <- host_frame$window_start[k]; we_k <- host_frame$window_end[k]
        sub_chk <- d[hit, , drop = FALSE]
        in_win <- if ("start" %in% names(sub_chk) && "end" %in% names(sub_chk) &&
                      any(is.finite(sub_chk$start)) && any(is.finite(sub_chk$end))) {
          sub_chk$end >= ws_k & sub_chk$start <= we_k
        } else if ("pos" %in% names(sub_chk)) {
          sub_chk$pos >= ws_k & sub_chk$pos <= we_k
        } else rep(TRUE, length(hit))
        hit <- hit[in_win]
        if (!length(hit)) next
      }
      sub <- d[hit, , drop = FALSE]
      # Preserve any user column named `instance_id`; return engine display instance separately.
      parts[[length(parts) + 1L]] <- sub
      inst_ids[[length(inst_ids) + 1L]] <- rep(inst_id, nrow(sub))
      inst_ks[[length(inst_ks) + 1L]] <- rep(k, nrow(sub))
      orig_rows[[length(orig_rows) + 1L]] <- hit
    }
    if (!length(parts)) {
      return(list(data = d[FALSE, , drop = FALSE], inst_id = character(), inst_k = integer(), orig_row = integer()))
    }
    list(
      data = ggchord_rbind_fill(parts),
      inst_id = unlist(inst_ids, use.names = FALSE),
      inst_k = unlist(inst_ks, use.names = FALSE),
      orig_row = unlist(orig_rows, use.names = FALSE)
    )
  }

  # Build expanded per-layer data for panel 1 (and panel-specific if faceted)
  # First compute global shared scales (when by == "shared"), and per-group scales
  # via ggchord_grouped_track_domains() (when by == ~ ... / vars(...)).
  layer_geoms <- setNames(vector("list", length(track_layers)), l_ids)
  axis_layers <- list()
  axis_limit_pts <- list()

  for (p_i in seq_len(n_panels)) {
    xf <- x_frames[[p_i]]; yf <- y_frames[[p_i]]
    pb <- panel_bands[[p_i]]
    mm_x <- mm_x_list[[p_i]]; mm_y <- mm_y_list[[p_i]]
    metric <- c(1 / mm_x, 1 / mm_y) # layout units per mm

    expanded <- lapply(seq_along(track_layers), function(idx_t) {
      id <- t_ids[idx_t]
      pl <- pb$placements[[id]]
      expand_for_panel(track_layers[[idx_t]], t_data[[idx_t]], pl, xf, yf)
    })
    exp_data <- lapply(expanded, `[[`, "data")
    exp_inst <- lapply(expanded, `[[`, "inst_id")

    # Train ungrouped (shared/panel) scales across numeric track layers
    numeric_idx <- which(vapply(track_layers, function(l) l$ggchord_params$track_kind != "tile", logical(1L)))
    values_by_track <- lapply(split(numeric_idx, t_ids[numeric_idx]), function(rows)
      unlist(lapply(rows, function(j) ggchord_track_domain_values(exp_data[[j]],
        track_layers[[j]]$ggchord_params)), use.names = FALSE))
    base_domains <- ggchord_train_track_domains(plot, values_by_track)
    grouped_domains <- ggchord_grouped_track_domains(plot, track_layers, exp_data,
      instance_ids_list = exp_inst, panel = p_i)

    # Project each Track layer
    drawn_axes <- character()
    for (idx_t in seq_along(track_layers)) {
      layer <- track_layers[[idx_t]]
      p <- layer$ggchord_params
      id <- t_ids[idx_t]
      owner <- l_ids[idx_t]
      pl <- pb$placements[[id]]
      host_frame <- if (identical(pl$host_axis, "x")) xf else yf
      pw_host <- attr(host_frame, "piecewise", exact = TRUE)

      exp_item <- expanded[[idx_t]]
      ed <- exp_item$data
      e_k <- exp_item$inst_k
      e_orig <- exp_item$orig_row
      is_interval_tile <- is.null(p$native_geom) && identical(p$track_kind, "tile")

      base_trained <- base_domains[[id]]
      grp_info <- grouped_domains[[id]]
      row_keys <- if (!is.null(grp_info)) grp_info$row_keys[[idx_t]] else NULL

      parts <- list()
      grp_offset <- 0L
      n_k <- if (identical(pl$side, "diag")) pl$n_diag else nrow(host_frame)

      for (k in seq_len(n_k)) {
        rows_k <- which(e_k == k)
        if (!length(rows_k)) next
        inst_k <- host_frame$instance_id[k]
        ws <- host_frame$window_start[k]
        cw <- host_frame$cell_width[k]
        len_k <- host_frame$length[k]

        # Build at_value(u, acc, frac) for this host band / diagonal cell
        at_value <- if (identical(pl$side, "diag")) {
          y_lo_k <- yf$min[k]; y_span_k <- yf$max[k] - yf$min[k]
          function(u, acc, frac) {
            along <- ggchord_matrix_project_1d(xf, rep(inst_k, length(u)), u,
              boundary = TRUE, idx = rep(k, length(u)))
            cbind(along, y_lo_k + frac * y_span_k)
          }
        } else if (pl$side %in% c("top", "bottom")) {
          near_k <- pl$near; dir_k <- pl$dir; width_k <- pl$width_u
          function(u, acc, frac) {
            along <- ggchord_matrix_project_1d(xf, rep(inst_k, length(u)), u,
              boundary = TRUE, idx = rep(k, length(u)))
            cbind(along, near_k + dir_k * frac * width_k)
          }
        } else {
          near_k <- pl$near; dir_k <- pl$dir; width_k <- pl$width_u
          function(u, acc, frac) {
            along <- ggchord_matrix_project_1d(yf, rep(inst_k, length(u)), u,
              boundary = TRUE, idx = rep(k, length(u)))
            cbind(near_k + dir_k * frac * width_k, along)
          }
        }

        sub_d <- ed[rows_k, , drop = FALSE]
        loc_d <- ggchord_matrix_track_local_coords(sub_d, p, ws, cw)
        loc_d$seq_id <- rep(inst_k, nrow(loc_d))
        is_windowed <- host_frame$window_start[k] != host_frame$.domain_start[k] ||
          host_frame$instance_id[k] != host_frame$source_ref_id[k]

        if (is_interval_tile) {
          keep_iv <- which(is.finite(loc_d$start) & is.finite(loc_d$end))
          if (length(keep_iv)) {
            st <- loc_d$start[keep_iv]; en <- loc_d$end[keep_iv]
            if (is_windowed || identical(p$bounds, "clip")) {
              inside <- en > 0 & st < len_k
              keep_iv <- keep_iv[inside]; st <- pmax(0, st[inside]); en <- pmin(len_k, en[inside])
            }
            if (length(keep_iv)) {
              u_poly <- as.vector(rbind(st, en, en, st))
              f_poly <- rep(c(0, 0, 1, 1), length(keep_iv))
              xy <- at_value(u_poly, inst_k, f_poly)
              g_ids <- grp_offset + seq_len(length(keep_iv))
              grp_offset <- grp_offset + length(keep_iv)
              parts[[length(parts) + 1L]] <- data.frame(
                x = xy[, 1L], y = xy[, 2L],
                group = rep(g_ids, each = 4L),
                source_row = rep(e_orig[rows_k[keep_iv]], each = 4L),
                seq_id = rep(inst_k, length(u_poly)),
                track_id = rep(id, length(u_poly)),
                label = rep(NA_character_, length(u_poly)),
                .component = rep("track_poly", length(u_poly)),
                stringsAsFactors = FALSE
              )
            }
          }
          next
        }

        # Quantitative Track layer: partition by scale group key if grouped
        mini_layout <- list(
          collinear = TRUE,
          sequence_reference = list(
            lens = setNames(len_k, inst_k),
            piecewise = setNames(list(if (!is.null(pw_host)) pw_host[[inst_k]]), inst_k)
          )
        )
        p_draw <- p
        if (is_windowed) p_draw$bounds <- "clip"

        key_groups <- if (!is.null(row_keys)) {
          split(seq_len(nrow(loc_d)), row_keys[rows_k])
        } else list(.all = seq_len(nrow(loc_d)))

        for (gk in names(key_groups)) {
          sub_rows <- key_groups[[gk]]
          trained <- if (!is.null(grp_info)) grp_info$scales[[gk]] else base_trained
          if (is.null(trained) || !isTRUE(trained$has_domain)) next
          sc <- trained$scale
          d_g <- loc_d[sub_rows, , drop = FALSE]

          # Filter/clip to [0, len_k] when windowed or bounds == "clip"
          draw_rows <- seq_len(nrow(d_g))
          if (identical(p_draw$bounds, "clip")) {
            if (p_draw$track_kind == "bar" || identical(p_draw$native_geom, "rect")) {
              inside <- is.finite(d_g$start) & is.finite(d_g$end) & d_g$end > 0 & d_g$start < len_k
              draw_rows <- which(inside)
              d_g$start[draw_rows] <- pmax(0, d_g$start[draw_rows])
              d_g$end[draw_rows] <- pmin(len_k, d_g$end[draw_rows])
            } else if (identical(p_draw$native_geom, "segment")) {
              lo <- pmin(d_g$pos, d_g$xend); hi <- pmax(d_g$pos, d_g$xend)
              draw_rows <- which(is.finite(lo) & is.finite(hi) & hi >= 0 & lo <= len_k)
            } else {
              draw_rows <- which(is.finite(d_g$pos) & d_g$pos >= 0 & d_g$pos <= len_k)
            }
          }
          if (!length(draw_rows)) next

          g_df <- if (identical(p_draw$native_geom, "point")) {
            d_pt <- d_g[draw_rows, , drop = FALSE]
            frac <- ggchord_track_fraction(sc, suppressWarnings(sc$transform(d_pt$track_value)))
            res_pt <- ggchord_track_points(d_pt, p_draw, mini_layout, at_value, frac)
            if (nrow(res_pt)) res_pt$source_row <- draw_rows[res_pt$source_row]
            res_pt
          } else {
            ggchord_track_native_geometry(d_g, p_draw, mini_layout, sc, at_value, draw_rows)
          }
          if (nrow(g_df)) {
            g_df$source_row <- e_orig[rows_k[sub_rows[g_df$source_row]]]
            g_df$group <- paste(p_i, k, gk, g_df$group, sep = "/")
            parts[[length(parts) + 1L]] <- g_df
          }
        }
      }

      geom_p <- if (length(parts)) ggchord_rbind_fill(parts) else ggchord_empty_track_geometry()
      if (nrow(geom_p)) geom_p$PANEL <- p_i
      layer_geoms[[owner]] <- if (is.null(layer_geoms[[owner]])) geom_p else
        ggchord_rbind_fill(list(layer_geoms[[owner]], geom_p))

      # Render Track numerical axis once per track_id (on its first numeric layer)
      if (!is_interval_tile && !id %in% drawn_axes && isTRUE(pl$axis_show)) {
        sc_meta <- if (!is.null(base_trained)) base_trained$scale else NULL
        show_axis <- if (!is.null(sc_meta)) isTRUE(sc_meta$ggchord_track_axis) else TRUE
        if (show_axis) {
          drawn_axes <- c(drawn_axes, id)
          style <- ggchord_track_axis_style(plot, id)
          rulers <- list()
          if (identical(pl$side, "diag")) {
            for (k in seq_len(pl$n_diag)) {
              inst_k <- xf$instance_id[k]; src_k <- xf$source_ref_id[k]
              rows_k_ax <- which(e_k == k)
              if (!is.null(grp_info)) {
                u_keys <- unique(row_keys[rows_k_ax])
                if (length(u_keys) > 1L) {
                  warning("Track '", id, "' diagonal cell '", inst_k,
                    "' contains multiple independent scale groups; omitting ambiguous single axis", call. = FALSE)
                  next
                }
                sc_k <- if (length(u_keys) == 1L) grp_info$scales[[u_keys[1L]]]$scale else NULL
              } else if (!is.null(base_trained) && isTRUE(base_trained$has_domain)) {
                sc_k <- base_trained$scale
              } else sc_k <- NULL
              if (is.null(sc_k)) next
              ax_sc <- sc_k$clone()
              if (is_waiver(ax_sc$breaks) && is.null(ax_sc$n.breaks)) ax_sc$n.breaks <- 3L
              y_lo_k <- yf$min[k]; y_span_k <- yf$max[k] - yf$min[k]
              x_edge_k <- xf$min[k]
              point_fn <- function(f) cbind(rep(x_edge_k, length(f)), y_lo_k + f * y_span_k)
              ruler <- ggchord_track_axis_geometry(ax_sc, id, inst_k, style, point_fn,
                c(-1, 0) * metric, c(-1, 0), width_mm = y_span_k * mm_y)
              ruler$group <- paste("diag", k, ruler$group, sep = "/")
              rulers[[length(rulers) + 1L]] <- ruler
            }
          } else if (!is.null(grp_info)) {
            # Grouped marginal scale (e.g. by = ~ seq_id or by = ~ instance_id):
            # render each displayed segment's own numerical axis when unambiguous,
            # or warn and skip if multiple incompatible scale groups overlap in one segment.
            horizontal <- pl$side %in% c("top", "bottom")
            for (k in seq_len(nrow(host_frame))) {
              inst_k <- host_frame$instance_id[k]
              rows_k_ax <- which(e_k == k)
              u_keys <- unique(row_keys[rows_k_ax])
              if (!length(u_keys)) next
              if (length(u_keys) > 1L) {
                warning("Track '", id, "' segment '", inst_k,
                  "' contains multiple independent scale groups; omitting ambiguous single axis", call. = FALSE)
                next
              }
              tr_k <- grp_info$scales[[u_keys[1L]]]
              if (is.null(tr_k) || !isTRUE(tr_k$has_domain)) next
              ax_sc <- tr_k$scale$clone()
              if (is_waiver(ax_sc$breaks) && is.null(ax_sc$n.breaks)) {
                ax_sc$n.breaks <- max(2L, min(4L, as.integer(floor(pl$width_mm / 4))))
              }
              for (start_end in ggchord_track_ends(pl$axis_position)) {
                if (horizontal) {
                  x_anchor <- if (start_end) xf$min[k] else xf$max[k]
                  point_fn <- function(f) cbind(rep(x_anchor, length(f)), pl$near + pl$dir * f * pl$width_u)
                  tang <- c(if (start_end) -1 else 1, 0)
                } else {
                  y_anchor <- if (start_end) yf$min[k] else yf$max[k]
                  point_fn <- function(f) cbind(pl$near + pl$dir * f * pl$width_u, rep(y_anchor, length(f)))
                  tang <- c(0, if (start_end) -1 else 1)
                }
                ruler <- ggchord_track_axis_geometry(ax_sc, id, inst_k, style, point_fn,
                  tang * metric, tang, width_mm = pl$width_mm)
                ruler$group <- paste(pl$side, k, start_end, ruler$group, sep = "/")
                rulers[[length(rulers) + 1L]] <- ruler
              }
            }
          } else if (!is.null(base_trained) && isTRUE(base_trained$has_domain)) {
            ax_sc <- base_trained$scale$clone()
            if (is_waiver(ax_sc$breaks) && is.null(ax_sc$n.breaks)) {
              ax_sc$n.breaks <- max(2L, min(4L, as.integer(floor(pl$width_mm / 4))))
            }
            horizontal <- pl$side %in% c("top", "bottom")
            for (start_end in ggchord_track_ends(pl$axis_position)) {
              if (horizontal) {
                x_anchor <- if (start_end) min(xf$min) else max(xf$max)
                point_fn <- function(f) cbind(rep(x_anchor, length(f)), pl$near + pl$dir * f * pl$width_u)
                tang <- c(if (start_end) -1 else 1, 0)
              } else {
                y_anchor <- if (start_end) min(yf$min) else max(yf$max)
                point_fn <- function(f) cbind(pl$near + pl$dir * f * pl$width_u, rep(y_anchor, length(f)))
                tang <- c(0, if (start_end) -1 else 1)
              }
              ruler <- ggchord_track_axis_geometry(ax_sc, id, pl$side, style, point_fn,
                tang * metric, tang, width_mm = pl$width_mm)
              ruler$group <- paste(pl$side, start_end, ruler$group, sep = "/")
              rulers[[length(rulers) + 1L]] <- ruler
            }
          }
          if (length(rulers)) {
            ax_df <- ggchord_rbind_fill(rulers)
            ax_df$PANEL <- p_i
            axis_layers[[id]] <- list(owner = owner, style = style, data = ax_df)
            for (kind in c("text", "title")) {
              lbs <- ax_df[ax_df$.component == paste0("track_axis_", kind) & !ax_df$.axis_hidden, , drop = FALSE]
              if (!nrow(lbs)) next
              ax_st <- style[[paste0("axis_", kind, "_params")]]
              wide <- (ggchord_track_axis_extent(lbs$label, ax_st, c(1, 0)) + 2.5) * metric[1L]
              high <- (ggchord_track_axis_extent(lbs$label, ax_st, c(0, 1)) + 1.5) * metric[2L]
              axis_limit_pts[[length(axis_limit_pts) + 1L]] <- data.frame(
                x = c(lbs$x - wide, lbs$x + wide), y = c(lbs$y - high, lbs$y + high))
            }
          }
        }
      }
    }
  }

  xlim <- c(min(vapply(panel_bands, function(b) b$xlim[1L], numeric(1L))),
            max(vapply(panel_bands, function(b) b$xlim[2L], numeric(1L))))
  ylim <- c(min(vapply(panel_bands, function(b) b$ylim[1L], numeric(1L))),
            max(vapply(panel_bands, function(b) b$ylim[2L], numeric(1L))))

  list(
    layer_geoms = layer_geoms,
    axes = axis_layers,
    axis_limits = if (length(axis_limit_pts)) ggchord_rbind_fill(axis_limit_pts) else NULL,
    has_diag = has_diag_any,
    diag_cols = if (has_diag_any) panel_bands[[1L]]$diag_cols else integer(),
    track_bands_info = panel_bands,
    xlim = xlim,
    ylim = ylim
  )
}
