# Pack 3B: Unified L2 (Panel) and L3/L5 (Axis/Entity) Fusion Alignment Engine.
# Consumes real-device measured panel_bounds_mm and available_panel_mm from
# Pack 3A without mutating source plots or breaking fixed aspect ratios.

ggchord_fusion_built_margin_mm <- function(built) {
  th <- ggplot2::theme_get() + built$plot$theme
  m <- ggplot2::calc_element("plot.margin", th)
  if (inherits(m, "unit") && length(m) == 4L) {
    vapply(seq_len(4L), function(k) grid::convertUnit(m[k], "mm", valueOnly = TRUE), numeric(1L))
  } else c(2, 2, 2, 2)
}

ggchord_fusion_with_margin <- function(plot, base_mm, extra_mm) {
  m <- pmax(0, base_mm + extra_mm)
  m_theme <- ggplot2::theme(plot.margin = ggplot2::margin(m[1L], m[2L], m[3L], m[4L], unit = "mm"))
  if (ggchord_sequence_plot(plot)) {
    p <- ggchord_render_plot_copy(plot)
    attr(p, "ggchord_collected_inputs") <- NULL
    p + m_theme
  } else if (inherits(plot, "ggchord")) {
    p <- ggchord_fusion_clone_layers(plot)
    p$scales <- p$scales$clone()
    p + m_theme
  } else {
    p <- ggchord_fusion_clone_layers(plot)
    p$scales <- p$scales$clone()
    p$theme <- p$theme + m_theme
    p
  }
}

ggchord_fusion_nested_envelope <- function(child_export) {
  p_tbl <- child_export$panels
  if (!is.data.frame(p_tbl) || !nrow(p_tbl)) return(NULL)
  is_cont <- if ("is_container" %in% names(p_tbl)) {
    ifelse(is.na(p_tbl$is_container), FALSE, as.logical(p_tbl$is_container))
  } else rep(FALSE, nrow(p_tbl))
  leaves <- p_tbl[!is_cont, , drop = FALSE]
  if (!nrow(leaves)) leaves <- p_tbl
  c(
    xmin = min(leaves$panel_xmin, na.rm = TRUE),
    xmax = max(leaves$panel_xmax, na.rm = TRUE),
    ymin = min(leaves$panel_ymin, na.rm = TRUE),
    ymax = max(leaves$panel_ymax, na.rm = TRUE)
  )
}

ggchord_fusion_rebuild_child <- function(state, id, new_plot = NULL, extra_mm = NULL,
    allow_error = FALSE) {
  rect <- state$rectangles[[id]]
  base_dims <- c(diff(rect[1:2]), diff(rect[3:4])) * state$area
  base_ctr <- c(mean(rect[1:2]), mean(rect[3:4])) * state$area + state$shift
  cx0 <- base_ctr[1L] - base_dims[1L] / 2
  cx1 <- base_ctr[1L] + base_dims[1L] / 2
  cy0 <- base_ctr[2L] - base_dims[2L] / 2
  cy1 <- base_ctr[2L] + base_dims[2L] / 2
  is_nested <- isTRUE(state$panel_meta[[id]]$is_nested)
  if (is.null(extra_mm)) extra_mm <- state$extra_margins_mm[[id]] %||% c(0, 0, 0, 0)

  if (is_nested) {
    nx0 <- cx0 + extra_mm[4L]
    nx1 <- cx1 - extra_mm[2L]
    ny0 <- cy0 + extra_mm[3L]
    ny1 <- cy1 - extra_mm[1L]
    if (nx1 - nx0 <= 0.5 || ny1 - ny0 <= 0.5) {
      ggchord_stop("Fusion align_panels: nested composition '", id,
        "' has insufficient remaining space after margin alignment")
    }
    dimensions <- c(nx1 - nx0, ny1 - ny0)
    center <- c((nx0 + nx1) / 2, (ny0 + ny1) / 2)
    viewport <- grid::viewport(x = center[1L], y = center[2L], width = dimensions[1L],
      height = dimensions[2L], default.units = "mm", clip = "off", name = paste0("fusion-", id))
    panel_path <- ggchord_fusion_path_ids(id)
    child_error <- if (!is.null(state$on_error)) function(path, error, layer_id = NULL)
      state$on_error(c(panel_path, path), error, layer_id)
    nested_plot <- new_plot %||% state$working_plots[[id]]
    nested <- local({
      pushViewport(viewport)
      on.exit(popViewport())
      ggchord_build_fusion(nested_plot, child_error, nested = TRUE)
    })
    offset <- center - dimensions / 2
    child <- ggchord_fusion_nested_export(nested$export, id, offset)
    state$nested_results[[id]] <- list(export = child)
    state$obstacle_parts[[id]] <- child$routing_obstacles[child$routing_obstacles$kind != "container", , drop = FALSE]
    prefix <- paste0(id, "/")
    old_panel_keys <- names(state$panels)[startsWith(names(state$panels), prefix)]
    for (k in old_panel_keys) state$panels[[k]] <- NULL
    for (key in names(nested$panel_registry)) {
      full <- paste0(id, "/", key)
      panel <- nested$panel_registry[[key]]
      panel$context$panel_bounds_mm <- panel$context$panel_bounds_mm + rep(offset, each = 2L)
      state$panels[[full]] <- panel
    }
    container <- data.frame(panel_id = id, side = "area", coordinate = "fusion", is_container = TRUE,
      container_xmin = cx0, container_xmax = cx1, container_ymin = cy0, container_ymax = cy1,
      panel_xmin = offset[1L], panel_xmax = offset[1L] + dimensions[1L],
      panel_ymin = offset[2L], panel_ymax = offset[2L] + dimensions[2L],
      measurement = "measured_nested_composition", geometry_metric_status = "nested", converged = TRUE)
    state$panel_rows[[id]] <- ggchord_rbind_fill(list(container, child$panels))
    state$instances[[id]] <- child$instances
    old_diag_keys <- names(state$diagnostics)[startsWith(names(state$diagnostics), prefix)]
    for (k in old_diag_keys) state$diagnostics[[k]] <- NULL
    state$diagnostics[[id]] <- list(panel_id = id, canvas_mm = dimensions, nested = TRUE,
      guide_layout = child$metadata$guide_layout, panel_layout = child$metadata$panel_layout,
      plot_decoration = child$metadata$plot_decoration, content_bounds_mm = child$metadata$content_bounds_mm,
      composition_guide_bounds_mm = child$metadata$guide_bounds_mm)
    for (key in names(child$diagnostics)) {
      diagnostic <- child$diagnostics[[key]]
      diagnostic$panel_id <- paste0(id, "/", key)
      if (!is.null(diagnostic$render_context$panel_bounds_mm))
        diagnostic$render_context$panel_bounds_mm <- diagnostic$render_context$panel_bounds_mm + rep(offset, each = 2L)
      state$diagnostics[[paste0(id, "/", key)]] <- diagnostic
    }
    state$sources[[id]] <- nested$export$source_data
    # Replace render_events, connection_grobs, overlay_grobs belonging to `id` in-place
    ev_pos <- which(vapply(state$render_events, function(e) identical(e$owner_id, id), logical(1L)))
    new_evs <- lapply(nested$render_events, function(event) {
      if (!is.null(event$panel_id)) event$panel_id <- paste0(id, "/", event$panel_id)
      event$owner_id <- id
      event$background <- grobTree(event$background, vp = viewport)
      event$foreground <- grobTree(event$foreground, vp = viewport)
      if (!is.null(event$bounds)) event$bounds <- event$bounds + rep(offset, each = 2L)
      if (!is.null(event$container_bounds)) event$container_bounds <- event$container_bounds + rep(offset, each = 2L)
      event
    })
    if (length(ev_pos)) {
      first_pos <- ev_pos[1L]
      keep_before <- if (first_pos > 1L) state$render_events[seq_len(first_pos - 1L)] else list()
      keep_after <- if (max(ev_pos) < length(state$render_events)) {
        idx_a <- setdiff(seq.int(first_pos, length(state$render_events)), ev_pos)
        state$render_events[idx_a]
      } else list()
      state$render_events <- c(keep_before, new_evs, keep_after)
    } else {
      state$render_events <- c(state$render_events, new_evs)
    }
    state$connection_grobs <- Filter(function(g) !identical(attr(g, "ggchord_owner_id"), id), state$connection_grobs)
    connection_viewport <- viewport
    connection_viewport$clip <- grid::viewport(clip = "inherit")$clip
    new_conns <- lapply(nested$connection_grobs, function(g) {
      res <- grobTree(g, vp = connection_viewport)
      attr(res, "ggchord_owner_id") <- id
      res
    })
    state$connection_grobs <- c(state$connection_grobs, new_conns)
    keep_ov <- !startsWith(names(state$overlay_grobs) %||% rep("", length(state$overlay_grobs)), prefix)
    state$overlay_grobs <- state$overlay_grobs[keep_ov]
    for (j in seq_along(nested$overlay_grobs)) {
      state$overlay_grobs <- c(state$overlay_grobs,
        setNames(list(grobTree(nested$overlay_grobs[[j]], vp = viewport)),
          paste0(id, "/", names(nested$overlay_grobs)[j])))
    }
    env_b <- ggchord_fusion_nested_envelope(child)
    state$panel_bounds[[id]] <- env_b
    state$extra_margins_mm[[id]] <- extra_mm
    state$panel_meta[[id]]$panel_mm <- c(width = diff(env_b[1:2]), height = diff(env_b[3:4]))
    state$panel_meta[[id]]$avail_mm <- state$panel_meta[[id]]$panel_mm
    state$rebuild_counts[[id]] <- (state$rebuild_counts[[id]] %||% 0L) + 1L
    return(invisible(TRUE))
  }

  # Leaf panel rebuild (ggchord sequence/matrix, grid, or ordinary ggplot2)
  base_plot <- new_plot %||% state$working_plots[[id]]
  plot_to_build <- if (any(extra_mm > 0)) {
    ggchord_fusion_with_margin(base_plot, state$base_margins_mm[[id]], extra_mm)
  } else if (ggchord_sequence_plot(base_plot)) {
    p <- ggchord_render_plot_copy(base_plot)
    attr(p, "ggchord_collected_inputs") <- NULL
    p
  } else {
    p <- ggchord_fusion_clone_layers(base_plot)
    p$scales <- p$scales$clone()
    p
  }
  dimensions <- base_dims
  center <- base_ctr
  viewport <- grid::viewport(x = center[1L], y = center[2L], width = dimensions[1L],
    height = dimensions[2L], default.units = "mm", clip = "off", name = paste0("fusion-", id))
  genomic_panel <- ggchord_sequence_plot(plot_to_build)
  rebuilt_table <- local({
    pushViewport(viewport)
    on.exit(popViewport())
    if (!genomic_panel) {
      ggchord_with_render_context(list(available_canvas_mm = dimensions),
        ggchord_fusion_native_table(plot_to_build))
    } else {
      p_copy <- ggchord_fusion_clone_layers(plot_to_build)
      rc_init <- list(available_canvas_mm = dimensions)
      if (!is.null(p_copy$ggchord$fusion_aligned_row_gaps_mm) &&
          !is.null(state$panels[[id]]$context$units_per_mm)) {
        rc_init$units_per_mm <- state$panels[[id]]$context$units_per_mm
      }
      ggchord_with_render_context(rc_init, {
        prev_p0 <- .ggchord_render_state$pass0_probe
        .ggchord_render_state$pass0_probe <- TRUE
        on.exit(.ggchord_render_state$pass0_probe <- prev_p0, add = TRUE)
        b_obj <- ggplot_build(p_copy)
        .ggchord_render_state$pass0_probe <- prev_p0
        ggchord_output_render_stage(ggchord_render_table(b_obj), b_obj)
      })
    }
  })
  new_ctx <- attr(rebuilt_table, "ggchord_render_context")
  if (!identical(new_ctx$status, "measured")) {
    ggchord_stop("Fusion panel '", id, "': actual panel measurement unavailable after alignment rebuild")
  }
  if (is.null(new_ctx$panel_bounds_mm) && length(new_ctx$facet_contexts)) {
    b <- do.call(rbind, lapply(new_ctx$facet_contexts, `[[`, "panel_bounds_mm"))
    new_ctx$panel_bounds_mm <- c(min(b[, 1L]), max(b[, 2L]), min(b[, 3L]), max(b[, 4L]))
  }
  new_ctx$device_panel_bounds_mm <- new_ctx$panel_bounds_mm
  new_ctx$panel_bounds_mm <- new_ctx$panel_bounds_mm - rep(state$origin, each = 2L)
  new_layout <- attr(rebuilt_table, "ggchord_render_layout")
  new_built <- attr(rebuilt_table, "ggchord_render_built")
  attr(rebuilt_table, "ggchord_render_built") <- NULL
  local({
    pushViewport(viewport)
    on.exit(popViewport())
    state$obstacle_parts[[id]] <- ggchord_fusion_guide_obstacles(rebuilt_table, id, state$origin)
  })
  spec_plot <- state$x$panels[[id]]$plot
  state$panels[[id]] <- ggchord_scene(new_built, new_layout, new_ctx)
  state$panels[[id]]$seq_data <- state$panels[[id]]$seq_data %||% spec_plot$ggchord$data$seq_data
  state$panels[[id]]$guides <- ggchord_diagnostic_guides(rebuilt_table, dimensions)
  state$panels[[id]]$magnify_scale_status <- spec_plot$ggchord$magnify_scale_status
  state$measured_leaves[[id]] <- state$panels[[id]]
  if (!is.null(new_layout))
    state$obstacle_parts[[paste0(id, "/text")]] <- ggchord_fusion_text_obstacles(state$panels[[id]], id)
  state$backgrounds[[id]] <- grobTree(ggchord_canvas_background(plot_to_build),
    ggchord_fusion_partition(ggchord_clear_table_paper(rebuilt_table), TRUE), vp = viewport)
  state$foregrounds[[id]] <- grobTree(ggchord_fusion_partition(rebuilt_table, FALSE), vp = viewport)
  nb <- new_ctx$panel_bounds_mm
  ev_idx <- which(vapply(state$render_events, function(e) identical(e$panel_id, id), logical(1L)))
  if (length(ev_idx) == 1L) {
    state$render_events[[ev_idx]]$background <- state$backgrounds[[id]]
    state$render_events[[ev_idx]]$foreground <- state$foregrounds[[id]]
    state$render_events[[ev_idx]]$bounds <- nb
  }
  state$panel_rows[[id]]$panel_xmin <- nb[1L]
  state$panel_rows[[id]]$panel_xmax <- nb[2L]
  state$panel_rows[[id]]$panel_ymin <- nb[3L]
  state$panel_rows[[id]]$panel_ymax <- nb[4L]
  state$diagnostics[[id]]$render_context <- new_ctx
  state$panel_bounds[[id]] <- nb
  state$extra_margins_mm[[id]] <- extra_mm
  state$panel_meta[[id]]$panel_mm <- c(width = diff(nb[1:2]), height = diff(nb[3:4]))
  state$panel_meta[[id]]$avail_mm <- new_ctx$available_panel_mm %||% state$panel_meta[[id]]$panel_mm
  state$panel_meta[[id]]$respect <- isTRUE(new_ctx$respect)
  state$rebuild_counts[[id]] <- (state$rebuild_counts[[id]] %||% 0L) + 1L
  invisible(TRUE)
}

# Compute max boundary residual across active L2 edge groups
ggchord_fusion_l2_residuals <- function(cells, panel_bounds, do_h, do_v) {
  res <- numeric()
  details <- list()
  if (do_h) {
    for (col_idx in sort(unique(cells$col_left))) {
      ids <- cells$key[cells$col_left == col_idx]
      if (length(ids) >= 2L) {
        vals <- vapply(ids, function(id) panel_bounds[[id]][1L], numeric(1L))
        r <- diff(range(vals))
        res <- c(res, r)
        details[[paste0("col_left_", col_idx)]] <- list(edge = "left", index = col_idx,
          panels = ids, bounds_mm = vals, residual_mm = r)
      }
    }
    for (col_idx in sort(unique(cells$col_right))) {
      ids <- cells$key[cells$col_right == col_idx]
      if (length(ids) >= 2L) {
        vals <- vapply(ids, function(id) panel_bounds[[id]][2L], numeric(1L))
        r <- diff(range(vals))
        res <- c(res, r)
        details[[paste0("col_right_", col_idx)]] <- list(edge = "right", index = col_idx,
          panels = ids, bounds_mm = vals, residual_mm = r)
      }
    }
  }
  if (do_v) {
    for (row_idx in sort(unique(cells$row_top))) {
      ids <- cells$key[cells$row_top == row_idx]
      if (length(ids) >= 2L) {
        vals <- vapply(ids, function(id) panel_bounds[[id]][4L], numeric(1L))
        r <- diff(range(vals))
        res <- c(res, r)
        details[[paste0("row_top_", row_idx)]] <- list(edge = "top", index = row_idx,
          panels = ids, bounds_mm = vals, residual_mm = r)
      }
    }
    for (row_idx in sort(unique(cells$row_bot))) {
      ids <- cells$key[cells$row_bot == row_idx]
      if (length(ids) >= 2L) {
        vals <- vapply(ids, function(id) panel_bounds[[id]][3L], numeric(1L))
        r <- diff(range(vals))
        res <- c(res, r)
        details[[paste0("row_bot_", row_idx)]] <- list(edge = "bottom", index = row_idx,
          panels = ids, bounds_mm = vals, residual_mm = r)
      }
    }
  }
  list(max_mm = if (length(res)) max(res) else 0, details = details)
}

# L2: Panel inner plot-area alignment (align_panels = "h" | "v" | "hv")
ggchord_fusion_align_panels <- function(state, mode, cells) {
  if (identical(mode, "none") || is.null(cells) || nrow(cells) < 2L) {
    return(list(mode = "none", iterations = 0L, max_residual_mm = 0, converged = TRUE))
  }
  do_h <- mode %in% c("h", "hv")
  do_v <- mode %in% c("v", "hv")
  tol_mm <- 0.08
  max_iter <- 6L
  min_extent_mm <- 0.2

  # Capture Pass-0 base chrome and aspect invariants before adding margins
  base_info <- setNames(lapply(cells$key, function(id) {
    pb <- state$panel_bounds[[id]]
    meta <- state$panel_meta[[id]]
    cb <- meta$container_bounds
    pw <- diff(pb[1:2]); ph <- diff(pb[3:4])
    aw <- meta$avail_mm[[1L]]; ah <- meta$avail_mm[[2L]]
    resp <- isTRUE(meta$respect)
    sx <- if (resp) max(0, aw - pw) else 0
    sy <- if (resp) max(0, ah - ph) else 0
    list(
      cb = cb, respect = resp,
      aspect = if (resp && pw > 0) ph / pw else NA_real_,
      chrome_L = (pb[1L] - cb[1L]) - sx / 2,
      chrome_R = (cb[2L] - pb[2L]) - sx / 2,
      chrome_B = (pb[3L] - cb[3L]) - sy / 2,
      chrome_T = (cb[4L] - pb[4L]) - sy / 2
    )
  }), cells$key)

  # Pre-check if any active edge group has >= 2 panels
  res0 <- ggchord_fusion_l2_residuals(cells, state$panel_bounds, do_h, do_v)
  if (!length(res0$details) || res0$max_mm <= tol_mm) {
    return(list(mode = mode, iterations = 0L, max_residual_mm = res0$max_mm,
      converged = TRUE, details = res0$details))
  }

  iters_run <- 0L
  for (iter in seq_len(max_iter)) {
    res <- ggchord_fusion_l2_residuals(cells, state$panel_bounds, do_h, do_v)
    if (res$max_mm <= tol_mm) break

    # Compute tightened edge targets from all measured bounds
    X_L <- X_R <- Y_B <- Y_T <- numeric()
    if (do_h) {
      for (c_i in unique(cells$col_left)) {
        ids <- cells$key[cells$col_left == c_i]
        X_L[as.character(c_i)] <- max(vapply(ids, function(id) state$panel_bounds[[id]][1L], numeric(1L)))
      }
      for (c_i in unique(cells$col_right)) {
        ids <- cells$key[cells$col_right == c_i]
        X_R[as.character(c_i)] <- min(vapply(ids, function(id) state$panel_bounds[[id]][2L], numeric(1L)))
      }
    }
    if (do_v) {
      for (r_i in unique(cells$row_top)) {
        ids <- cells$key[cells$row_top == r_i]
        Y_T[as.character(r_i)] <- min(vapply(ids, function(id) state$panel_bounds[[id]][4L], numeric(1L)))
      }
      for (r_i in unique(cells$row_bot)) {
        ids <- cells$key[cells$row_bot == r_i]
        Y_B[as.character(r_i)] <- max(vapply(ids, function(id) state$panel_bounds[[id]][3L], numeric(1L)))
      }
    }

    # Check feasibility & compute new extra margins per panel
    planned <- list()
    for (row_i in seq_len(nrow(cells))) {
      id <- cells$key[row_i]
      pb <- state$panel_bounds[[id]]
      meta <- state$panel_meta[[id]]
      bi <- base_info[[id]]
      old_ex <- state$extra_margins_mm[[id]] %||% c(0, 0, 0, 0)
      pw <- diff(pb[1:2]); ph <- diff(pb[3:4])
      aw <- meta$avail_mm[[1L]]; ah <- meta$avail_mm[[2L]]
      resp <- isTRUE(meta$respect)
      cur_sx <- if (resp) max(0, aw - pw) else 0
      cur_sy <- if (resp) max(0, ah - ph) else 0

      cl <- as.character(cells$col_left[row_i])
      cr <- as.character(cells$col_right[row_i])
      rt <- as.character(cells$row_top[row_i])
      rb <- as.character(cells$row_bot[row_i])
      has_l_peer <- do_h && sum(cells$col_left == cells$col_left[row_i]) >= 2L
      has_r_peer <- do_h && sum(cells$col_right == cells$col_right[row_i]) >= 2L
      has_t_peer <- do_v && sum(cells$row_top == cells$row_top[row_i]) >= 2L
      has_b_peer <- do_v && sum(cells$row_bot == cells$row_bot[row_i]) >= 2L

      tx0 <- if (has_l_peer) X_L[[cl]] else pb[1L]
      tx1 <- if (has_r_peer) X_R[[cr]] else pb[2L]
      ty0 <- if (has_b_peer) Y_B[[rb]] else pb[3L]
      ty1 <- if (has_t_peer) Y_T[[rt]] else pb[4L]

      if (do_h && (tx1 - tx0) <= min_extent_mm) {
        ggchord_stop("Fusion align_panels = '", mode, "': infeasible horizontal alignment for panel '",
          id, "'; aligned inner bounds [", round(tx0, 2), ", ", round(tx1, 2),
          "] mm leave no drawable width (check fixed aspect ratios, margins, or spanning cells)")
      }
      if (do_v && (ty1 - ty0) <= min_extent_mm) {
        ggchord_stop("Fusion align_panels = '", mode, "': infeasible vertical alignment for panel '",
          id, "'; aligned inner bounds [", round(ty0, 2), ", ", round(ty1, 2),
          "] mm leave no drawable height (check fixed aspect ratios, margins, or spanning cells)")
      }

      # Fixed aspect ratio feasibility check (single-direction and two-direction)
      if (resp && is.finite(bi$aspect) && bi$aspect > 0) {
        max_aw <- (bi$cb[2L] - bi$cb[1L]) - bi$chrome_L - bi$chrome_R
        max_ah <- (bi$cb[4L] - bi$cb[3L]) - bi$chrome_B - bi$chrome_T
        if (do_h) {
          w_req <- tx1 - tx0
          w_max <- min(max_aw, max_ah / bi$aspect)
          if (w_req > w_max + 0.25) {
            ggchord_stop("Fusion align_panels = '", mode, "': panel '", id,
              "' has fixed aspect ratio (H/W = ", round(bi$aspect, 3),
              ") with max feasible width ", round(w_max, 2),
              " mm (container height budget ", round(max_ah, 2),
              " mm), which cannot align horizontally to ", round(w_req, 2),
              " mm without breaking ratio")
          }
        }
        if (do_v) {
          h_req <- ty1 - ty0
          h_max <- min(max_ah, max_aw * bi$aspect)
          if (h_req > h_max + 0.25) {
            ggchord_stop("Fusion align_panels = '", mode, "': panel '", id,
              "' has fixed aspect ratio (H/W = ", round(bi$aspect, 3),
              ") with max feasible height ", round(h_max, 2),
              " mm (container width budget ", round(max_aw, 2),
              " mm), which cannot align vertically to ", round(h_req, 2),
              " mm without breaking ratio")
          }
        }
      }

      new_ex <- old_ex
      if (do_h && (has_l_peer || has_r_peer)) {
        if (resp) {
          if (abs(tx0 - pb[1L]) > tol_mm / 2 || abs(tx1 - pb[2L]) > tol_mm / 2) {
            avail_x0 <- pb[1L] - cur_sx / 2
            avail_x1 <- pb[2L] + cur_sx / 2
            new_ex[4L] <- max(0, old_ex[4L] + (tx0 - avail_x0))
            new_ex[2L] <- max(0, old_ex[2L] + (avail_x1 - tx1))
          }
        } else {
          if (has_l_peer) new_ex[4L] <- max(0, old_ex[4L] + (tx0 - pb[1L]))
          if (has_r_peer) new_ex[2L] <- max(0, old_ex[2L] + (pb[2L] - tx1))
        }
      }
      if (do_v && (has_t_peer || has_b_peer)) {
        if (resp) {
          if (abs(ty0 - pb[3L]) > tol_mm / 2 || abs(ty1 - pb[4L]) > tol_mm / 2) {
            avail_y0 <- pb[3L] - cur_sy / 2
            avail_y1 <- pb[4L] + cur_sy / 2
            new_ex[3L] <- max(0, old_ex[3L] + (ty0 - avail_y0))
            new_ex[1L] <- max(0, old_ex[1L] + (avail_y1 - ty1))
          }
        } else {
          if (has_b_peer) new_ex[3L] <- max(0, old_ex[3L] + (ty0 - pb[3L]))
          if (has_t_peer) new_ex[1L] <- max(0, old_ex[1L] + (pb[4L] - ty1))
        }
      }
      if (max(abs(new_ex - old_ex)) > 0.02) {
        planned[[id]] <- new_ex
      }
    }

    if (!length(planned)) break
    iters_run <- iter
    for (id in names(planned)) {
      tryCatch(
        ggchord_fusion_rebuild_child(state, id, extra_mm = planned[[id]]),
        error = function(e) {
          ggchord_stop("Fusion align_panels = '", mode, "': infeasible alignment for panel '",
            id, "': ", conditionMessage(e))
        }
      )
    }
  }

  final_res <- ggchord_fusion_l2_residuals(cells, state$panel_bounds, do_h, do_v)
  if (final_res$max_mm > tol_mm * 2) {
    bad <- Filter(function(d) d$residual_mm > tol_mm * 2, final_res$details)
    desc <- vapply(bad, function(d) {
      paste0(d$edge, " edge ", d$index, " (panels: ", paste(d$panels, collapse = ", "),
        "; residual ", round(d$residual_mm, 2), " mm)")
    }, character(1L))
    fixed_ids <- cells$key[vapply(cells$key, function(id) isTRUE(base_info[[id]]$respect), logical(1L))]
    ggchord_stop("Fusion align_panels = '", mode,
      "': panel boundary alignment did not converge within ", max_iter,
      " iterations (max residual ", round(final_res$max_mm, 2), " mm; ",
      paste(desc, collapse = "; "),
      if (length(fixed_ids)) paste0("; fixed-aspect panel(s): ", paste(fixed_ids, collapse = ", "),
        " may have incompatible aspect/space constraints") else "",
      ")")
  }
  list(mode = mode, iterations = iters_run, max_residual_mm = final_res$max_mm,
    converged = TRUE, details = final_res$details)
}

# ==============================================================================
# L3 / L5: Entity & Reference-Domain Alignment (align_rows / align_cols)
# ==============================================================================

ggchord_fusion_piecewise_equal <- function(pw1, pw2, tol = 1e-8) {
  is_nonunif <- function(pw) {
    if (is.null(pw)) return(FALSE)
    if (is.null(pw$u) || is.null(pw$d) || length(pw$u) < 2L) return(FALSE)
    du <- diff(pw$u); dd <- diff(pw$d)
    if (any(du <= 0)) return(TRUE)
    slopes <- dd / du
    max(abs(slopes - slopes[1L])) > tol * max(1, abs(slopes[1L]))
  }
  nu1 <- is_nonunif(pw1); nu2 <- is_nonunif(pw2)
  if (!nu1 && !nu2) return(TRUE)
  if (nu1 != nu2) return(FALSE)
  if (length(pw1$u) != length(pw2$u)) return(FALSE)
  max(abs(pw1$u - pw2$u)) <= tol * max(1, max(abs(pw1$u))) &&
    max(abs(pw1$d - pw2$d)) <= tol * max(1, max(abs(pw1$d)))
}

ggchord_fusion_extract_collinear_l3 <- function(panel, spec_plot, seq_key) {
  layout <- panel$layout
  ref <- layout$sequence_reference
  records <- panel$seq_data
  idx <- match(seq_key, records$seq_id)
  dom <- unname(ref$domain_type[seq_key] %||% "cell")
  is_pt <- ggchord_is_point_domain(dom)
  cw <- if (is_pt) 0 else 1
  len <- unname(ref$lens[seq_key])
  src_id <- if (!is.na(idx) && ".source_seq_id" %in% names(records)) {
    as.character(records$.source_seq_id[idx])
  } else seq_key
  origin <- if (!is.na(idx) && ".source_origin" %in% names(records)) {
    as.numeric(records$.source_origin[idx])
  } else if (!is.na(idx) && ".focus_start" %in% names(records)) {
    as.numeric(records$.focus_start[idx])
  } else if (!is.na(idx) && ".domain_start" %in% names(records)) {
    as.numeric(records$.domain_start[idx])
  } else if (is_pt) 0 else 1
  w_end <- origin + len - cw
  pw <- if (!is.null(ref$piecewise)) ref$piecewise[[seq_key]] else NULL
  list(
    seq_id = seq_key,
    source_seq_id = src_id,
    window_start = origin,
    window_end = w_end,
    length = len,
    domain_type = dom,
    orientation = unname(ref$orientation[seq_key]),
    piecewise = pw
  )
}

ggchord_fusion_extract_matrix_l3 <- function(frame, row_idx = 1L) {
  pw_all <- attr(frame, "piecewise", exact = TRUE)
  inst <- frame$instance_id[row_idx]
  list(
    seq_id = inst,
    source_seq_id = as.character(frame$source_seq_id[row_idx] %||% frame$source_ref_id[row_idx]),
    window_start = as.numeric(frame$window_start[row_idx]),
    window_end = as.numeric(frame$window_end[row_idx]),
    length = as.numeric(frame$length[row_idx]),
    domain_type = as.character(frame$domain_type[row_idx]),
    orientation = as.numeric(frame$orientation[row_idx]),
    piecewise = if (!is.null(pw_all)) pw_all[[inst]] else NULL
  )
}

ggchord_fusion_check_l3_compat <- function(ref_dom, tgt_dom, ref_id, tgt_id, arg_name) {
  caller <- paste0("Fusion ", arg_name, " ('", ref_id, "' -> '", tgt_id, "')")
  if (!identical(ref_dom$source_seq_id, tgt_dom$source_seq_id)) {
    ggchord_stop(caller, ": reference entity '", ref_dom$source_seq_id,
      "' does not match target entity '", tgt_dom$source_seq_id, "'")
  }
  if (!identical(ref_dom$domain_type, tgt_dom$domain_type)) {
    ggchord_stop(caller, ": incompatible coordinate domain_type for '", ref_dom$source_seq_id,
      "' (reference '", ref_dom$domain_type, "' vs target '", tgt_dom$domain_type, "')")
  }
  if (!isTRUE(all.equal(ref_dom$window_start, tgt_dom$window_start, tolerance = 1e-8)) ||
      !isTRUE(all.equal(ref_dom$window_end, tgt_dom$window_end, tolerance = 1e-8)) ||
      !isTRUE(all.equal(ref_dom$length, tgt_dom$length, tolerance = 1e-8))) {
    ggchord_stop(caller, ": incompatible displayed reference window/instance for '",
      ref_dom$source_seq_id, "' (reference [", ref_dom$window_start, ", ", ref_dom$window_end,
      "] length ", ref_dom$length, " vs target [", tgt_dom$window_start, ", ", tgt_dom$window_end,
      "] length ", tgt_dom$length, ")")
  }
  if (!identical(as.numeric(ref_dom$orientation), as.numeric(tgt_dom$orientation))) {
    ggchord_stop(caller, ": incompatible reference orientation for '", ref_dom$source_seq_id,
      "' (reference ", ref_dom$orientation, " vs target ", tgt_dom$orientation, ")")
  }
  if (!ggchord_fusion_piecewise_equal(ref_dom$piecewise, tgt_dom$piecewise)) {
    ggchord_stop(caller, ": incompatible piecewise interval_scale transform for '",
      ref_dom$source_seq_id, "'; cannot align domains with different piecewise scaling")
  }
  invisible(TRUE)
}

# Measure per-entity transverse footprint (neg/pos in mm) of a collinear target panel
# so dual-ggchord entity alignment never crushes tracks, genes, or other geometry.
ggchord_fusion_collinear_extents_mm <- function(panel, dir) {
  layout <- panel$layout
  seqs <- layout$seqs
  axis_ch <- if (dir == "rows") "y" else "x"
  u_mm <- unname(panel$context$units_per_mm[axis_ch])
  centers <- vapply(seqs, function(s) layout$seq_arcs[[s]][[axis_ch]][1L], numeric(1L))
  neg_mm <- setNames(numeric(length(seqs)), seqs)
  pos_mm <- setNames(numeric(length(seqs)), seqs)

  accumulate_df <- function(d) {
    if (!is.data.frame(d) || !nrow(d) || !"seq_id" %in% names(d)) return()
    cols <- intersect(c(axis_ch, paste0(axis_ch, c("0", "1", "end")),
      paste0("bbox_", axis_ch, c("min", "max"))), names(d))
    if (!length(cols)) return()
    sids <- as.character(d$seq_id)
    for (s in intersect(unique(sids), seqs)) {
      at <- which(sids == s)
      vals <- unlist(d[at, cols, drop = FALSE], use.names = FALSE)
      vals <- vals[is.finite(vals)]
      if (!length(vals)) next
      c0 <- centers[[s]]
      neg_mm[[s]] <<- max(neg_mm[[s]], (c0 - min(vals)) / u_mm)
      pos_mm[[s]] <<- max(pos_mm[[s]], (max(vals) - c0) / u_mm)
    }
  }
  for (owner in layout$layer_geometry) {
    for (nm in names(owner)) {
      if (nm %in% c("ribbon", "link", "ribbon_polys", "link_lines")) next
      accumulate_df(owner[[nm]])
    }
  }
  for (band in layout$track_band_polygons) accumulate_df(band)
  accumulate_df(layout$gene_polys)
  list(neg_mm = neg_mm, pos_mm = pos_mm)
}

# Describe what a reference panel offers along `dir` ("rows" = Y physical axis, "cols" = X physical axis)
ggchord_fusion_describe_ref <- function(ref_panel, ref_plot, ref_id, dir, arg_name, tgt_is_parallel_or_cont = FALSE) {
  caller <- paste0("Fusion ", arg_name, " ('", ref_id, "')")
  if (is.null(ref_panel)) ggchord_stop(caller, ": reference panel measurements are unavailable")
  layout <- ref_panel$layout
  if (is.null(layout)) {
    ggchord_stop(caller, ": reference panel '", ref_id,
      "' is not a supported ggchord linear/matrix reference (syntax is ref -> target, e.g. list(ref = c('target1', ...)))")
  }
  if (!is.null(layout$facet_layout) || length(ref_panel$context$facet_contexts)) {
    ggchord_stop(caller, ": faceted reference panel '", ref_id, "' is not supported for entity alignment")
  }
  pb_idx <- if (dir == "rows") 3:4 else 1:2
  pb <- ref_panel$context$panel_bounds_mm[pb_idx]
  rng <- if (dir == "rows") ref_panel$context$y_range else ref_panel$context$x_range
  if (!all(is.finite(c(pb, rng))) || diff(pb) <= 0 || diff(rng) <= 0) {
    ggchord_stop(caller, ": reference panel physical bounds are unavailable")
  }
  to_mm <- function(val) pb[1L] + (val - rng[1L]) / diff(rng) * diff(pb)

  if (isTRUE(layout$collinear)) {
    if (isTRUE(layout$curved_backbone)) {
      ggchord_stop(caller, ": curved collinear reference '", ref_id, "' cannot be linearly aligned")
    }
    seq_axis <- layout$seq_axis %||% ref_plot$coordinates$collinear_seq_axis %||% "horizontal"
    is_orth <- (dir == "rows" && identical(seq_axis, "horizontal")) ||
      (dir == "cols" && identical(seq_axis, "vertical"))
    is_par <- (dir == "cols" && identical(seq_axis, "horizontal")) ||
      (dir == "rows" && identical(seq_axis, "vertical"))
    seqs <- layout$seqs
    if (is_orth) {
      if (length(seqs) < 2L) {
        ggchord_stop(caller, ": reference panel '", ref_id, "' must contain at least two entities for ", arg_name)
      }
      axis_ch <- if (dir == "rows") "y" else "x"
      pos_data <- vapply(seqs, function(s) layout$seq_arcs[[s]][[axis_ch]][1L], numeric(1L))
      if (anyDuplicated(round(pos_data, 8L))) {
        ggchord_stop(caller, ": reference panel '", ref_id,
          "' places multiple entities on the same ", if (dir == "rows") "row" else "column",
          "; ambiguous 1-to-many entity correspondence")
      }
      pos_mm <- unname(to_mm(pos_data))
      # Order top-to-bottom for rows (descending mm), left-to-right for cols (ascending mm)
      ord <- if (dir == "rows") order(pos_mm, decreasing = TRUE) else order(pos_mm, decreasing = FALSE)
      seqs_ord <- seqs[ord]
      pos_mm <- pos_mm[ord]
      records <- ref_panel$seq_data
      src_ids <- if (!is.null(records) && ".source_seq_id" %in% names(records)) {
        as.character(records$.source_seq_id[match(seqs_ord, records$seq_id)])
      } else seqs_ord
      return(list(mode = "entity_center", kind = "collinear", entities = seqs_ord,
        source_ids = src_ids, has_dup_source = anyDuplicated(src_ids) > 0L,
        pos_mm = pos_mm, panel_bounds = pb))
    }
    if (is_par) {
      if (length(seqs) != 1L) {
        ggchord_stop(caller, ": along-axis interval alignment requires a single reference sequence in '", ref_id, "'")
      }
      axis_ch <- if (dir == "rows") "y" else "x"
      arc <- layout$seq_arcs[[seqs[1L]]]
      span_mm <- sort(to_mm(range(arc[[axis_ch]], na.rm = TRUE)))
      l3 <- ggchord_fusion_extract_collinear_l3(ref_panel, ref_plot, seqs[1L])
      return(list(mode = "interval_domain", kind = "collinear", span_mm = span_mm,
        l3 = l3, panel_bounds = pb))
    }
    ggchord_stop(caller, ": unsupported collinear axis orientation in reference '", ref_id, "'")
  }

  if (isTRUE(layout$matrix)) {
    if (any(unlist(layout$free_axes))) {
      ggchord_stop(caller, ": Matrix reference '", ref_id, "' with free facet axes is not supported")
    }
    frame <- if (dir == "rows") layout$y_frames[[1L]] else layout$x_frames[[1L]]
    if (is.null(frame) || !nrow(frame)) {
      ggchord_stop(caller, ": Matrix reference '", ref_id, "' has no axis domains on ", dir)
    }
    if (nrow(frame) == 1L && isTRUE(tgt_is_parallel_or_cont)) {
      span_mm <- sort(to_mm(c(frame$data_min[1L], frame$data_max[1L])))
      l3 <- ggchord_fusion_extract_matrix_l3(frame, 1L)
      return(list(mode = "interval_domain", kind = "matrix", span_mm = span_mm,
        l3 = l3, panel_bounds = pb))
    }
    if (nrow(frame) < 2L) {
      ggchord_stop(caller, ": Matrix reference '", ref_id, "' has only one domain on ", dir,
        " and target is not a compatible single-domain interval panel")
    }
    centers_mm <- unname(to_mm((frame$data_min + frame$data_max) / 2))
    ord <- if (dir == "rows") order(centers_mm, decreasing = TRUE) else order(centers_mm, decreasing = FALSE)
    frame <- frame[ord, , drop = FALSE]
    centers_mm <- centers_mm[ord]
    src_ids <- as.character(frame$source_seq_id %||% frame$source_ref_id)
    return(list(mode = "entity_center", kind = "matrix", entities = as.character(frame$instance_id),
      source_ids = src_ids, has_dup_source = anyDuplicated(src_ids) > 0L,
      pos_mm = centers_mm, panel_bounds = pb))
  }

  ggchord_stop(caller, ": reference panel '", ref_id,
    "' must use straight coord_collinear() or coord_matrix() (syntax is ref -> target)")
}

# Pre-harmonize reference panel margins when L2 align_panels did not align `dir`,
# reusing the exact unified margin-rebuild machinery (with no hard-coded 10 mm floor).
ggchord_fusion_l5_harmonize_ref <- function(state, edges, dir, cells, align_panels) {
  already_l2 <- (dir == "rows" && align_panels %in% c("v", "hv")) ||
    (dir == "cols" && align_panels %in% c("h", "hv"))
  if (already_l2 || is.null(edges) || !nrow(edges)) return(invisible(NULL))
  pb_idx <- if (dir == "rows") 3:4 else 1:2
  refs <- unique(edges$ref)
  for (ref_id in refs) {
    ref_panel <- state$panels[[ref_id]]
    if (is.null(ref_panel) || isTRUE(state$panel_meta[[ref_id]]$is_nested)) next
    # Only harmonize collinear entity_center references against same-row/same-col targets
    if (!isTRUE(ref_panel$layout$collinear) || isTRUE(ref_panel$layout$curved_backbone) ||
        !is.null(ref_panel$layout$facet_layout)) next
    seq_axis <- ref_panel$layout$seq_axis %||%
      state$working_plots[[ref_id]]$coordinates$collinear_seq_axis %||% "horizontal"
    is_orth <- (dir == "rows" && identical(seq_axis, "horizontal")) ||
      (dir == "cols" && identical(seq_axis, "vertical"))
    if (!is_orth) next
    tgt_ids <- edges$target[edges$ref == ref_id]
    if (!is.null(cells)) {
      ref_cell <- cells[cells$key == ref_id, , drop = FALSE]
      tgt_ids <- Filter(function(tid) {
        tc <- cells[cells$key == tid, , drop = FALSE]
        if (!nrow(ref_cell) || !nrow(tc)) return(FALSE)
        if (dir == "rows") ref_cell$row_top == tc$row_top && ref_cell$row_bot == tc$row_bot
        else ref_cell$col_left == tc$col_left && ref_cell$col_right == tc$col_right
      }, tgt_ids)
    }
    tgt_ids <- intersect(tgt_ids, names(state$panel_bounds))
    if (!length(tgt_ids)) next
    ref_pb <- state$panel_bounds[[ref_id]][pb_idx]
    tgt_pbs <- do.call(rbind, lapply(tgt_ids, function(tid) state$panel_bounds[[tid]][pb_idx]))
    common_lo <- max(c(ref_pb[1L], tgt_pbs[, 1L]), na.rm = TRUE)
    common_hi <- min(c(ref_pb[2L], tgt_pbs[, 2L]), na.rm = TRUE)
    extra_lo <- max(0, common_lo - ref_pb[1L])
    extra_hi <- max(0, ref_pb[2L] - common_hi)
    if ((extra_lo > 0.2 || extra_hi > 0.2) && (common_hi - common_lo) > 0.5) {
      cur_ex <- state$extra_margins_mm[[ref_id]] %||% c(0, 0, 0, 0)
      if (dir == "rows") {
        cur_ex[3L] <- cur_ex[3L] + extra_lo
        cur_ex[1L] <- cur_ex[1L] + extra_hi
      } else {
        cur_ex[4L] <- cur_ex[4L] + extra_lo
        cur_ex[2L] <- cur_ex[2L] + extra_hi
      }
      ggchord_fusion_rebuild_child(state, ref_id, extra_mm = cur_ex)
    }
  }
  invisible(NULL)
}

ggchord_fusion_align_one_target <- function(state, ref_id, target_id, dir, arg_name) {
  caller <- paste0("Fusion ", arg_name, " ('", ref_id, "' -> '", target_id, "')")
  if (isTRUE(state$panel_meta[[ref_id]]$is_nested) || isTRUE(state$panel_meta[[target_id]]$is_nested)) {
    ggchord_stop(caller, ": entity alignment requires leaf panels, not nested compositions")
  }
  ref_panel <- state$panels[[ref_id]]
  tgt_panel <- state$panels[[target_id]]
  if (is.null(ref_panel) || is.null(tgt_panel)) {
    ggchord_stop(caller, ": panel measurements are unavailable")
  }
  ref_plot <- state$working_plots[[ref_id]]
  tgt_plot <- state$working_plots[[target_id]]

  tgt_is_ggchord <- inherits(tgt_plot, "ggchord")
  tgt_is_par_collinear <- FALSE
  if (tgt_is_ggchord && isTRUE(tgt_panel$layout$collinear)) {
    t_axis <- tgt_panel$layout$seq_axis %||% tgt_plot$coordinates$collinear_seq_axis %||% "horizontal"
    tgt_is_par_collinear <- ((dir == "cols" && identical(t_axis, "horizontal")) ||
      (dir == "rows" && identical(t_axis, "vertical"))) && length(tgt_panel$layout$seqs) == 1L
  }
  tgt_is_cont_ggplot <- FALSE
  if (!tgt_is_ggchord && length(tgt_panel$built$layout$panel_params) == 1L) {
    sc_probe <- if (dir == "rows") tgt_panel$built$layout$panel_scales_y[[1L]] else tgt_panel$built$layout$panel_scales_x[[1L]]
    tgt_is_cont_ggplot <- inherits(sc_probe, "ScaleContinuousPosition")
  }

  ref_desc <- ggchord_fusion_describe_ref(ref_panel, ref_plot, ref_id, dir, arg_name,
    tgt_is_parallel_or_cont = tgt_is_par_collinear || tgt_is_cont_ggplot)

  pb_idx <- if (dir == "rows") 3:4 else 1:2
  axis_ch <- if (dir == "rows") "y" else "x"
  tol_mm <- 0.15

  # --------------------------------------------------------------------------
  # Branch 1: Full-Interval Domain Alignment (Matrix <-> Collinear, Collinear <-> Collinear/ggplot)
  # --------------------------------------------------------------------------
  if (identical(ref_desc$mode, "interval_domain")) {
    span_mm <- ref_desc$span_mm
    if (tgt_is_ggchord) {
      if (!isTRUE(tgt_panel$layout$collinear) || isTRUE(tgt_panel$layout$curved_backbone) ||
          !is.null(tgt_panel$layout$facet_layout) || length(tgt_panel$layout$seqs) != 1L) {
        ggchord_stop(caller, ": interval-domain target '", target_id,
          "' must be an un-faceted single-sequence straight coord_collinear() panel")
      }
      t_axis <- tgt_panel$layout$seq_axis %||% tgt_plot$coordinates$collinear_seq_axis %||% "horizontal"
      if ((dir == "cols" && !identical(t_axis, "horizontal")) ||
          (dir == "rows" && !identical(t_axis, "vertical"))) {
        ggchord_stop(caller, ": target '", target_id, "' collinear axis ('", t_axis,
          "') does not match ", arg_name, " direction")
      }
      if (!is.null(tgt_plot$coordinates$ratio)) {
        ggchord_stop(caller, ": target '", target_id, "' has a fixed aspect ratio that cannot be safely rescaled")
      }
      if ((dir == "cols" && !is.null(tgt_plot$coordinates$user_xlim)) ||
          (dir == "rows" && !is.null(tgt_plot$coordinates$user_ylim))) {
        ggchord_stop(caller, ": target '", target_id, "' already declares explicit ", axis_ch, " limits")
      }
      tgt_l3 <- ggchord_fusion_extract_collinear_l3(tgt_panel, tgt_plot, tgt_panel$layout$seqs[1L])
      ggchord_fusion_check_l3_compat(ref_desc$l3, tgt_l3, ref_id, target_id, arg_name)

      for (attempt in 1:2) {
        cur_panel <- state$panels[[target_id]]
        arc <- cur_panel$layout$seq_arcs[[1L]]
        b_span <- range(arc[[axis_ch]], na.rm = TRUE)
        mp <- cur_panel$context$panel_bounds_mm[pb_idx]
        u1 <- (span_mm[1L] - mp[1L]) / diff(mp)
        u2 <- (span_mm[2L] - mp[1L]) / diff(mp)
        if (!all(is.finite(c(u1, u2, b_span))) || diff(b_span) <= 0 ||
            u1 < -0.02 || u2 > 1.02 || (u2 - u1) <= 0.02) {
          ggchord_stop(caller, ": reference interval [", round(span_mm[1L], 2), ", ",
            round(span_mm[2L], 2), "] mm does not fit inside target panel bounds [",
            round(mp[1L], 2), ", ", round(mp[2L], 2), "] mm")
        }
        data_per_u <- diff(b_span) / (u2 - u1)
        new_lim <- unname(c(b_span[1L] - u1 * data_per_u, b_span[1L] + (1 - u1) * data_per_u))

        aligned_plot <- ggchord_render_plot_copy(state$working_plots[[target_id]])
        orig_coord <- aligned_plot$coordinates
        other_x <- if (dir == "cols") new_lim else (orig_coord$user_xlim %||% cur_panel$context$x_range)
        other_y <- if (dir == "rows") new_lim else (orig_coord$user_ylim %||% cur_panel$context$y_range)
        aligned_coord <- new_ggchord_coord(
          CoordCollinear,
          rotation = orig_coord$rotation %||% 0,
          ratio = orig_coord$ratio,
          xlim = other_x, ylim = other_y,
          expand = FALSE, clip = "off", fit = orig_coord$fit %||% "geometry",
          user_xlim = if (dir == "cols") new_lim else orig_coord$user_xlim,
          user_ylim = if (dir == "rows") new_lim else orig_coord$user_ylim
        )
        aligned_coord$ggchord_collinear <- TRUE
        for (field in c("collinear_align", "collinear_anchor", "collinear_segments",
            "collinear_segment_gap_mm", "collinear_seq_axis", "geometry_options"))
          aligned_coord[[field]] <- orig_coord[[field]]
        aligned_plot$coordinates <- aligned_coord
        ggchord_fusion_rebuild_child(state, target_id, new_plot = aligned_plot)

        post <- state$panels[[target_id]]
        post_arc <- post$layout$seq_arcs[[1L]]
        post_b <- range(post_arc[[axis_ch]], na.rm = TRUE)
        post_rng <- if (dir == "rows") post$context$y_range else post$context$x_range
        post_pb <- post$context$panel_bounds_mm[pb_idx]
        act_span <- sort(post_pb[1L] + (post_b - post_rng[1L]) / diff(post_rng) * diff(post_pb))
        err_mm <- max(abs(act_span - span_mm))
        if (err_mm <= tol_mm) {
          state$working_plots[[target_id]] <- aligned_plot
          return(list(ref = ref_id, target = target_id, axis = dir, mode = "interval_domain",
            residual_mm = err_mm, entities = ref_desc$l3$source_seq_id))
        }
        if (attempt == 2L) {
          ggchord_stop(caller, ": final measured interval boundaries do not align (residual ",
            round(err_mm, 3), " mm > ", tol_mm, " mm)")
        }
      }
    }

    # Ordinary continuous ggplot2 target for interval_domain
    if (length(tgt_panel$context$facet_contexts) || length(tgt_panel$built$layout$panel_params) != 1L) {
      ggchord_stop(caller, ": target '", target_id, "' must be a single un-faceted panel")
    }
    coord <- tgt_plot$coordinates
    if (!identical(class(coord)[1L], "CoordCartesian") || !is.null(coord$ratio) ||
        !is.null(coord$limits[[axis_ch]])) {
      ggchord_stop(caller, ": target '", target_id,
        "' coordinate or fixed aspect ratio cannot be safely aligned")
    }
    if (!ggchord_fusion_piecewise_equal(ref_desc$l3$piecewise, NULL)) {
      ggchord_stop(caller, ": ordinary ggplot2 linear axis in '", target_id,
        "' cannot align to piecewise-scaled reference '", ref_id, "'")
    }
    rev_mode <- coord$reverse %||% "none"
    tgt_rev <- (dir == "cols" && rev_mode %in% c("x", "xy")) || (dir == "rows" && rev_mode %in% c("y", "xy"))
    if ((ref_desc$l3$orientation == -1 && !tgt_rev) || (ref_desc$l3$orientation == 1 && tgt_rev)) {
      ggchord_stop(caller, ": incompatible reference direction between '", ref_id,
        "' (orientation ", ref_desc$l3$orientation, ") and target '", target_id, "'")
    }
    sc <- if (dir == "rows") tgt_panel$built$layout$panel_scales_y[[1L]] else tgt_panel$built$layout$panel_scales_x[[1L]]
    if (is.null(sc) || !inherits(sc, "ScaleContinuousPosition")) {
      ggchord_stop(caller, ": target '", target_id, "' must have a continuous ", axis_ch, " scale for interval alignment")
    }
    if (!identical(sc$get_transformation()$name, "identity")) {
      ggchord_stop(caller, ": target '", target_id, "' uses non-identity ", axis_ch,
        " transform ('", sc$get_transformation()$name, "'), incompatible with linear reference '", ref_id, "'")
    }
    is_pt <- ggchord_is_point_domain(ref_desc$l3$domain_type)
    d_bounds <- c(ref_desc$l3$window_start - if (is_pt) 0 else 1, ref_desc$l3$window_end)
    for (attempt in 1:2) {
      cur_panel <- state$panels[[target_id]]
      mp <- cur_panel$context$panel_bounds_mm[pb_idx]
      u1 <- (span_mm[1L] - mp[1L]) / diff(mp)
      u2 <- (span_mm[2L] - mp[1L]) / diff(mp)
      if (!all(is.finite(c(u1, u2))) || u1 < -0.02 || u2 > 1.02 || (u2 - u1) <= 0.02) {
        ggchord_stop(caller, ": reference interval falls outside target inner plot region")
      }
      data_per_u <- diff(d_bounds) / (u2 - u1)
      new_lim <- unname(c(d_bounds[1L] - u1 * data_per_u, d_bounds[1L] + (1 - u1) * data_per_u))
      aligned_plot <- ggchord_fusion_clone_layers(state$working_plots[[target_id]])
      aligned_plot$scales <- aligned_plot$scales$clone()
      new_sc <- if (aligned_plot$scales$has_scale(axis_ch)) {
        s0 <- aligned_plot$scales$get_scales(axis_ch)$clone()
        s0$expand <- c(0, 0)
        s0
      } else {
        if (dir == "rows") ggplot2::scale_y_continuous(expand = c(0, 0)) else ggplot2::scale_x_continuous(expand = c(0, 0))
      }
      aligned_plot$scales$add(new_sc)
      oc <- aligned_plot$coordinates
      aligned_plot$coordinates <- ggplot2::coord_cartesian(
        xlim = if (dir == "cols") new_lim else oc$limits$x,
        ylim = if (dir == "rows") new_lim else oc$limits$y,
        expand = oc$expand %||% TRUE, clip = oc$clip %||% "on", reverse = oc$reverse %||% "none"
      )
      ggchord_fusion_rebuild_child(state, target_id, new_plot = aligned_plot)
      post <- state$panels[[target_id]]
      proj <- post$built$plot$coordinates$transform(
        if (dir == "cols") data.frame(x = d_bounds, y = rep(mean(post$context$y_range), 2L)) else
          data.frame(x = rep(mean(post$context$x_range), 2L), y = d_bounds),
        post$built$layout$panel_params[[1L]]
      )
      post_pb <- post$context$panel_bounds_mm[pb_idx]
      act_span <- sort(post_pb[1L] + proj[[axis_ch]] * diff(post_pb))
      err_mm <- max(abs(act_span - span_mm))
      if (err_mm <= tol_mm) {
        state$working_plots[[target_id]] <- aligned_plot
        return(list(ref = ref_id, target = target_id, axis = dir, mode = "interval_domain",
          residual_mm = err_mm, entities = ref_desc$l3$source_seq_id))
      }
      if (attempt == 2L) {
        ggchord_stop(caller, ": final measured interval boundaries do not align (residual ",
          round(err_mm, 3), " mm > ", tol_mm, " mm)")
      }
    }
  }

  # --------------------------------------------------------------------------
  # Branch 2: Entity Center-Anchor Alignment (uniform & non-uniform)
  # --------------------------------------------------------------------------
  ref_entities <- ref_desc$entities
  ref_mm <- ref_desc$pos_mm
  n_ent <- length(ref_entities)

  # Sub-branch 2A: Target is a ggchord collinear panel (supports uniform AND non-uniform!)
  if (tgt_is_ggchord) {
    if (!isTRUE(tgt_panel$layout$collinear) || isTRUE(tgt_panel$layout$curved_backbone) ||
        !is.null(tgt_panel$layout$facet_layout)) {
      ggchord_stop(caller, ": ggchord target '", target_id,
        "' must use un-faceted straight coord_collinear()")
    }
    t_axis <- tgt_panel$layout$seq_axis %||% tgt_plot$coordinates$collinear_seq_axis %||% "horizontal"
    if ((dir == "rows" && !identical(t_axis, "horizontal")) ||
        (dir == "cols" && !identical(t_axis, "vertical"))) {
      ggchord_stop(caller, ": ggchord target '", target_id, "' collinear axis ('", t_axis,
        "') must be ", if (dir == "rows") "'horizontal'" else "'vertical'", " for ", arg_name)
    }
    if (!is.null(tgt_plot$coordinates$ratio)) {
      ggchord_stop(caller, ": target '", target_id, "' has fixed aspect ratio that cannot be safely overridden")
    }
    if ((dir == "rows" && !is.null(tgt_plot$coordinates$user_ylim)) ||
        (dir == "cols" && !is.null(tgt_plot$coordinates$user_xlim))) {
      ggchord_stop(caller, ": target '", target_id, "' already declares explicit ", axis_ch, " limits")
    }
    tgt_entities <- tgt_panel$layout$seqs
    tgt_pos_data <- vapply(tgt_entities, function(s) tgt_panel$layout$seq_arcs[[s]][[axis_ch]][1L], numeric(1L))
    if (anyDuplicated(round(tgt_pos_data, 8L))) {
      ggchord_stop(caller, ": target '", target_id,
        "' places multiple entities on one ", if (dir == "rows") "row" else "column")
    }
    # Check entity set & order strictly (do not silently reorder target!)
    extra_t <- setdiff(tgt_entities, ref_entities)
    missing_t <- setdiff(ref_entities, tgt_entities)
    if (length(extra_t) || length(missing_t)) {
      ggchord_stop(caller, ": entity set mismatch between '", ref_id, "' and '", target_id, "'",
        if (length(missing_t)) paste0("; missing from target: ", paste(missing_t, collapse = ", ")) else "",
        if (length(extra_t)) paste0("; unexpected in target: ", paste(extra_t, collapse = ", ")) else "")
    }
    # Compare visual order (top-to-bottom for rows, left-to-right for cols)
    tgt_rng <- if (dir == "rows") tgt_panel$context$y_range else tgt_panel$context$x_range
    tgt_pb0 <- tgt_panel$context$panel_bounds_mm[pb_idx]
    tgt_mm0 <- tgt_pb0[1L] + (tgt_pos_data - tgt_rng[1L]) / diff(tgt_rng) * diff(tgt_pb0)
    tgt_ord <- if (dir == "rows") order(tgt_mm0, decreasing = TRUE) else order(tgt_mm0, decreasing = FALSE)
    tgt_vis_order <- tgt_entities[tgt_ord]
    if (!identical(ref_entities, tgt_vis_order)) {
      ggchord_stop(caller, ": entity order mismatch between '", ref_id, "' (",
        paste(ref_entities, collapse = ", "), ") and target '", target_id, "' (",
        paste(tgt_vis_order, collapse = ", "),
        "); align layout_sequences(order = ...) explicitly rather than silently overriding target order")
    }
    # Check non-collision of target tracks/features under reference spacing
    ext <- ggchord_fusion_collinear_extents_mm(tgt_panel, dir)
    gaps_mm <- if (dir == "rows") ref_mm[-n_ent] - ref_mm[-1L] else ref_mm[-1L] - ref_mm[-n_ent]
    for (k in seq_len(n_ent - 1L)) {
      e1 <- ref_entities[k]; e2 <- ref_entities[k + 1L]
      req_sep <- if (dir == "rows") ext$neg_mm[[e1]] + ext$pos_mm[[e2]] else ext$pos_mm[[e1]] + ext$neg_mm[[e2]]
      if (gaps_mm[k] < req_sep - 0.15) {
        ggchord_stop(caller, ": reference spacing (", round(gaps_mm[k], 2),
          " mm) between '", e1, "' and '", e2,
          "' is smaller than target track/feature clearance (", round(req_sep, 2),
          " mm) in '", target_id, "'; cannot align without colliding target geometry")
      }
    }

    for (attempt in 1:2) {
      cur_panel <- state$panels[[target_id]]
      tgt_pb <- cur_panel$context$panel_bounds_mm[pb_idx]
      if (dir == "rows") {
        if (min(ref_mm) < tgt_pb[1L] - 0.15 || max(ref_mm) > tgt_pb[2L] + 0.15) {
          ggchord_stop(caller, ": reference row positions [", round(min(ref_mm), 2), ", ",
            round(max(ref_mm), 2), "] mm fall outside target inner panel bounds [",
            round(tgt_pb[1L], 2), ", ", round(tgt_pb[2L], 2), "] mm")
        }
      } else {
        if (min(ref_mm) < tgt_pb[1L] - 0.15 || max(ref_mm) > tgt_pb[2L] + 0.15) {
          ggchord_stop(caller, ": reference column positions [", round(min(ref_mm), 2), ", ",
            round(max(ref_mm), 2), "] mm fall outside target inner panel bounds [",
            round(tgt_pb[1L], 2), ", ", round(tgt_pb[2L], 2), "] mm")
        }
      }
      u_axis <- unname(cur_panel$context$units_per_mm[axis_ch])
      gap_vec <- setNames(c(gaps_mm, 0), ref_entities)
      new_lim <- unname(c(-(ref_mm[1L] - tgt_pb[1L]) * u_axis, (tgt_pb[2L] - ref_mm[1L]) * u_axis))

      aligned_plot <- ggchord_render_plot_copy(state$working_plots[[target_id]])
      aligned_plot$ggchord$fusion_aligned_row_gaps_mm <- gap_vec
      aligned_plot$ggchord$fusion_aligned_units_per_mm <- u_axis
      orig_coord <- aligned_plot$coordinates
      aligned_coord <- new_ggchord_coord(
        CoordCollinear,
        rotation = orig_coord$rotation %||% 0,
        ratio = orig_coord$ratio,
        xlim = if (dir == "cols") new_lim else (orig_coord$user_xlim %||% cur_panel$context$x_range),
        ylim = if (dir == "rows") new_lim else (orig_coord$user_ylim %||% cur_panel$context$y_range),
        expand = FALSE, clip = "off",
        fit = orig_coord$fit %||% "geometry",
        user_xlim = if (dir == "cols") new_lim else orig_coord$user_xlim,
        user_ylim = if (dir == "rows") new_lim else orig_coord$user_ylim
      )
      aligned_coord$ggchord_collinear <- TRUE
      for (field in c("collinear_align", "collinear_anchor", "collinear_segments",
          "collinear_segment_gap_mm", "collinear_seq_axis", "geometry_options"))
        aligned_coord[[field]] <- orig_coord[[field]]
      aligned_plot$coordinates <- aligned_coord
      ggchord_fusion_rebuild_child(state, target_id, new_plot = aligned_plot)

      post <- state$panels[[target_id]]
      post_pos <- vapply(ref_entities, function(s) post$layout$seq_arcs[[s]][[axis_ch]][1L], numeric(1L))
      post_rng <- if (dir == "rows") post$context$y_range else post$context$x_range
      post_pb <- post$context$panel_bounds_mm[pb_idx]
      actual_mm <- unname(post_pb[1L] + (post_pos - post_rng[1L]) / diff(post_rng) * diff(post_pb))
      err_mm <- max(abs(actual_mm - ref_mm))
      if (err_mm <= tol_mm) {
        state$working_plots[[target_id]] <- aligned_plot
        return(list(ref = ref_id, target = target_id, axis = dir, mode = "entity_center",
          residual_mm = err_mm, entities = ref_entities))
      }
      if (attempt == 2L) {
        ggchord_stop(caller, ": final measured entity centres in ggchord target '", target_id,
          "' do not align (residual ", round(err_mm, 3), " mm > ", tol_mm, " mm)")
      }
    }
  }

  # Sub-branch 2B: Target is an ordinary external ggplot2 panel
  if (length(tgt_panel$context$facet_contexts) || length(tgt_panel$built$layout$panel_params) != 1L) {
    ggchord_stop(caller, ": target '", target_id, "' must be a single un-faceted ggplot2 panel")
  }
  coord <- tgt_plot$coordinates
  rev_mode <- coord$reverse %||% "none"
  axis_reversed <- (dir == "rows" && rev_mode %in% c("y", "xy")) ||
    (dir == "cols" && rev_mode %in% c("x", "xy"))
  if (!identical(class(coord)[1L], "CoordCartesian") || !is.null(coord$ratio) ||
      axis_reversed || !is.null(coord$limits[[axis_ch]])) {
    ggchord_stop(caller, ": target '", target_id, "' ", axis_ch,
      " coordinate, reversal, explicit limits, or fixed aspect ratio cannot be changed safely")
  }
  # External ggplot2 linear axis requires uniform entity spacing
  lin_mm <- seq(ref_mm[1L], ref_mm[n_ent], length.out = n_ent)
  nonunif_dev <- max(abs(ref_mm - lin_mm))
  if (nonunif_dev > 0.25) {
    ggchord_stop(caller, ": reference entities in '", ref_id,
      "' are non-uniformly spaced (max deviation ", round(nonunif_dev, 2),
      " mm); an external ggplot2 linear ", axis_ch,
      " axis cannot align to non-uniform spacing via a single affine transform")
  }
  sc <- if (dir == "rows") tgt_panel$built$layout$panel_scales_y[[1L]] else tgt_panel$built$layout$panel_scales_x[[1L]]
  if (is.null(sc)) ggchord_stop(caller, ": target '", target_id, "' has no ", axis_ch, " scale")
  is_disc <- inherits(sc, "ScaleDiscretePosition")
  if (is_disc) {
    tgt_levels <- as.character(sc$get_limits())
    if (isTRUE(ref_desc$has_dup_source) && any(tgt_levels %in% ref_desc$source_ids) &&
        !all(tgt_levels %in% ref_entities)) {
      ggchord_stop(caller, ": reference '", ref_id,
        "' contains duplicate display instances of source seq_id; target '", target_id,
        "' must key entities by unique instance_id (", paste(ref_entities, collapse = ", "), ")")
    }
    extra_t <- setdiff(tgt_levels, ref_entities)
    missing_t <- setdiff(ref_entities, tgt_levels)
    if (length(extra_t) || length(missing_t)) {
      ggchord_stop(caller, ": entity set mismatch between '", ref_id, "' and target '", target_id, "'",
        if (length(extra_t)) paste0("; absent from reference: ", paste(extra_t, collapse = ", ")) else "",
        if (length(missing_t)) paste0("; missing from target: ", paste(missing_t, collapse = ", ")) else "")
    }
  } else {
    if (!identical(sc$get_transformation()$name, "identity")) {
      ggchord_stop(caller, ": target '", target_id, "' uses non-identity ", axis_ch,
        " scale transform ('", sc$get_transformation()$name, "')")
    }
    centres <- unlist(lapply(tgt_panel$built$data, function(d) {
      c(d[[axis_ch]], d[[paste0(axis_ch, "end")]])
    }), use.names = FALSE)
    centres <- centres[is.finite(centres)]
    if (!all(vapply(seq_len(n_ent), function(v) any(abs(centres - v) < 1e-8), logical(1L)))) {
      ggchord_stop(caller, ": numeric target '", target_id, "' must contain entity centres 1..",
        n_ent, " matching the ", n_ent, " entities in '", ref_id, "'")
    }
  }

  for (attempt in 1:2) {
    cur_panel <- state$panels[[target_id]]
    tgt_pb <- cur_panel$context$panel_bounds_mm[pb_idx]
    if (!all(is.finite(tgt_pb)) || diff(tgt_pb) <= 0) {
      ggchord_stop(caller, ": target '", target_id, "' panel bounds are unavailable")
    }
    if (dir == "rows") {
      u_hi <- (ref_mm[1L] - tgt_pb[1L]) / diff(tgt_pb)
      u_lo <- (ref_mm[n_ent] - tgt_pb[1L]) / diff(tgt_pb)
      if (!all(is.finite(c(u_hi, u_lo))) || abs(u_hi - u_lo) < 1e-4 ||
          u_lo < -0.02 || u_hi > 1.02) {
        ggchord_stop(caller, ": reference rows [", round(min(ref_mm), 2), ", ",
          round(max(ref_mm), 2), "] mm fall outside target '", target_id,
          "' inner plot region [", round(tgt_pb[1L], 2), ", ", round(tgt_pb[2L], 2), "] mm")
      }
      slope <- (n_ent - 1) / (u_hi - u_lo)
      lim_new <- unname(c(1 - u_lo * slope, 1 + (1 - u_lo) * slope))
    } else {
      u_lo <- (ref_mm[1L] - tgt_pb[1L]) / diff(tgt_pb)
      u_hi <- (ref_mm[n_ent] - tgt_pb[1L]) / diff(tgt_pb)
      if (!all(is.finite(c(u_hi, u_lo))) || abs(u_hi - u_lo) < 1e-4 ||
          u_lo < -0.02 || u_hi > 1.02) {
        ggchord_stop(caller, ": reference columns [", round(min(ref_mm), 2), ", ",
          round(max(ref_mm), 2), "] mm fall outside target '", target_id,
          "' inner plot region [", round(tgt_pb[1L], 2), ", ", round(tgt_pb[2L], 2), "] mm")
      }
      slope <- (n_ent - 1) / (u_hi - u_lo)
      lim_new <- unname(c(1 - u_lo * slope, 1 + (1 - u_lo) * slope))
    }

    aligned_plot <- ggchord_fusion_clone_layers(state$working_plots[[target_id]])
    aligned_plot$scales <- aligned_plot$scales$clone()
    if (is_disc) {
      desired_limits <- if (dir == "rows") rev(ref_entities) else ref_entities
      new_sc <- if (aligned_plot$scales$has_scale(axis_ch)) {
        sc0 <- aligned_plot$scales$get_scales(axis_ch)$clone()
        sc0$limits <- desired_limits
        sc0$expand <- c(0, 0)
        sc0
      } else if (dir == "rows") {
        ggplot2::scale_y_discrete(limits = desired_limits, expand = c(0, 0))
      } else {
        ggplot2::scale_x_discrete(limits = desired_limits, expand = c(0, 0))
      }
      aligned_plot$scales$add(new_sc)
    } else {
      new_sc <- if (aligned_plot$scales$has_scale(axis_ch)) {
        sc0 <- aligned_plot$scales$get_scales(axis_ch)$clone()
        sc0$expand <- c(0, 0)
        sc0
      } else if (dir == "rows") {
        ggplot2::scale_y_continuous(expand = c(0, 0))
      } else {
        ggplot2::scale_x_continuous(expand = c(0, 0))
      }
      aligned_plot$scales$add(new_sc)
    }
    orig_coord <- aligned_plot$coordinates
    aligned_plot$coordinates <- ggplot2::coord_cartesian(
      xlim = if (dir == "cols") lim_new else orig_coord$limits$x,
      ylim = if (dir == "rows") lim_new else orig_coord$limits$y,
      expand = orig_coord$expand %||% TRUE, clip = orig_coord$clip %||% "on",
      reverse = orig_coord$reverse %||% "none"
    )
    ggchord_fusion_rebuild_child(state, target_id, new_plot = aligned_plot)

    post <- state$panels[[target_id]]
    post_sc <- if (dir == "rows") post$built$layout$panel_scales_y[[1L]] else post$built$layout$panel_scales_x[[1L]]
    ent_coord <- if (is_disc) {
      post_sc$map(ref_entities)
    } else if (dir == "rows") {
      rev(seq_len(n_ent))
    } else {
      seq_len(n_ent)
    }
    proj <- post$built$plot$coordinates$transform(
      if (dir == "rows") data.frame(x = rep(mean(post$context$x_range), n_ent), y = ent_coord) else
        data.frame(x = ent_coord, y = rep(mean(post$context$y_range), n_ent)),
      post$built$layout$panel_params[[1L]]
    )
    post_pb <- post$context$panel_bounds_mm[pb_idx]
    actual_mm <- post_pb[1L] + proj[[axis_ch]] * diff(post_pb)
    err_mm <- max(abs(actual_mm - ref_mm))
    if (all(is.finite(actual_mm)) && err_mm <= tol_mm) {
      state$working_plots[[target_id]] <- aligned_plot
      return(list(ref = ref_id, target = target_id, axis = dir, mode = "entity_center",
        residual_mm = err_mm, entities = ref_entities))
    }
    if (attempt == 2L) {
      ggchord_stop(caller, ": final measured entity centres in '", target_id,
        "' do not align (residual ", round(err_mm, 3), " mm > ", tol_mm, " mm)")
    }
  }
}

ggchord_fusion_align_entities <- function(state, align_rows, align_cols, cells, align_panels) {
  results <- list()
  known_ids <- vapply(names(state$x$panels), function(k) ggchord_fusion_path_ids(k)[1L], character(1L))
  map_edges <- function(edges) {
    if (is.null(edges) || !nrow(edges)) return(edges)
    edges$ref <- vapply(edges$ref, ggchord_fusion_path_key, character(1L))
    edges$target <- vapply(edges$target, ggchord_fusion_path_key, character(1L))
    edges
  }
  if (!is.null(align_rows) && nrow(align_rows)) {
    ggchord_check_fusion_align_spec(align_rows, known_ids, "align_rows")
    er <- map_edges(align_rows)
    ggchord_fusion_l5_harmonize_ref(state, er, "rows", cells, align_panels)
    for (i in seq_len(nrow(er))) {
      r <- ggchord_fusion_align_one_target(state, er$ref[i], er$target[i], "rows", "align_rows")
      results[[length(results) + 1L]] <- r
      state$diagnostics[[r$target]]$aligned_to <- r$ref
      state$diagnostics[[r$target]]$alignment_status <- "aligned"
      state$diagnostics[[r$target]]$row_alignment <- r
    }
  }
  if (!is.null(align_cols) && nrow(align_cols)) {
    ggchord_check_fusion_align_spec(align_cols, known_ids, "align_cols")
    ec <- map_edges(align_cols)
    ggchord_fusion_l5_harmonize_ref(state, ec, "cols", cells, align_panels)
    for (i in seq_len(nrow(ec))) {
      r <- ggchord_fusion_align_one_target(state, ec$ref[i], ec$target[i], "cols", "align_cols")
      results[[length(results) + 1L]] <- r
      state$diagnostics[[r$target]]$aligned_to <- r$ref
      state$diagnostics[[r$target]]$alignment_status <- "aligned"
      state$diagnostics[[r$target]]$col_alignment <- r
    }
  }
  results
}
