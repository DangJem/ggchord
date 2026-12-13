ggchord_grid_ribbon_interval <- function(observed, displayed, domain, bounds, space, caller) {
  if (bounds[1L] > bounds[2L]) ggchord_stop(caller, ": start must not exceed end")
  column_bounds <- bounds
  if (space == "source") {
    positions <- observed$pos
    inside <- which(positions >= bounds[1L] & positions <= bounds[2L])
    if (length(inside) != diff(bounds) + 1)
      ggchord_stop(caller, ": source interval is incomplete on its grid row")
    column_bounds <- range(observed$column[inside])
    between <- which(!observed$is_gap & observed$column >= column_bounds[1L] &
      observed$column <= column_bounds[2L])
    if (!identical(between, inside))
      ggchord_stop(caller, ": source interval cannot be displayed as one continuous grid interval")
  }
  columns <- sort(observed$column[observed$column >= column_bounds[1L] &
    observed$column <= column_bounds[2L]])
  if (length(columns) != diff(column_bounds) + 1 || !all(columns %in% displayed))
    ggchord_stop(caller, ": interval is not fully visible on its grid row")
  address <- ggchord_grid_addresses(domain, "", columns)
  if (anyNA(address$block))
    ggchord_stop(caller, ": interval is not fully visible on its grid row")
  if (any(address$block != address$block[1L]))
    ggchord_stop(caller, ": interval spans different wrapped blocks")
  steps <- diff(address$x)
  if (!(all(steps == 1L) || all(steps == -1L)))
    ggchord_stop(caller, ": interval requires consecutive grid columns in forward or reverse order")
  list(block = address$block[1L], left = min(address$x) - .5, right = max(address$x) + .5,
    reversed = any(steps < 0L) != (observed$strand[1L] == "-"))
}

ggchord_prepare_grid_ribbon <- function(layer, input, domain, observed, displayed, space, caller, cells) {
  params <- layer$ggchord_params
  if (params$link_avoid != "none" || "avoid_strength" %in% params$fusion_controls ||
      params$tip != "none")
    ggchord_stop(caller, ": use a straight or curved route without bulge, obstacle avoidance or tips")
  required <- ggchord_schema$interval_link$required
  ggchord_require_columns(input, required, caller)
  for (field in required[c(2L, 3L, 5L, 6L)])
    ggchord_project_integer(input[[field]], field, caller)
  q_ids <- ggchord_grid_target_rows(cells, input$seq_id, input[["row_id"]], caller)
  s_ids <- ggchord_grid_target_rows(cells, input$seq_id2, input[["row_id2"]], caller)
  if (any(!q_ids %in% domain$rows | !s_ids %in% domain$rows))
    ggchord_stop(caller, ": both interval rows must be visible in the grid")
  if (any(q_ids == s_ids)) ggchord_stop(caller, ": use two distinct grid rows")
  gaps <- ggchord_ribbon_gap_mm(params, domain$rows, layer)
  ends <- function(ids, start, end, side) {
    rows <- lapply(seq_along(ids), function(j) {
      id <- ids[j]
      label <- paste0(caller, " (", side, " interval on ", id, ", record ", j, ")")
      extent <- ggchord_grid_ribbon_interval(observed[[id]], displayed[[id]], domain,
        c(start[j], end[j]), space, label)
      data.frame(as.list(extent), row = match(id, domain$rows), gap = unname(gaps[id]))
    })
    ggchord_rbind_fill(rows) %||% data.frame(block = integer(), left = numeric(),
      right = numeric(), reversed = logical(), row = integer(), gap = numeric())
  }
  q <- ends(q_ids, input$start, input$end, "query")
  s <- ends(s_ids, input$start2, input$end2, "subject")
  if (any(q$block != s$block))
    ggchord_stop(caller, ": the query and subject intervals are in different wrapped blocks",
      ggchord_input_rows(q$block != s$block))
  orientation <- ggchord_link_orientation(input, caller)
  turn <- orientation != "unknown" & xor(orientation == "opposite", q$reversed != s$reversed)
  layer$ggchord_params$grid_ribbon <- list(input = input, q = q, s = s, turn = turn)
  layer
}

ggchord_project_grid_ribbon <- function(layer, plot, frame, metric) {
  ribbon <- layer$ggchord_params$grid_ribbon
  q <- ribbon$q
  s <- ribbon$s
  q_y <- ggchord_grid_connection_centres(q, frame)
  s_y <- ggchord_grid_connection_centres(s, frame)
  facing <- sign(s_y - q_y)
  q_y <- q_y + facing * (.5 + q$gap * metric[2L])
  s_y <- s_y - facing * (.5 + s$gap * metric[2L])
  if (any(facing * (s_y - q_y) <= 0))
    ggchord_stop("geom_link_ribbon() in coord_grid(): gap leaves no space between the interval fronts")
  route <- layer$ggchord_params$route
  pieces <- lapply(seq_len(nrow(q)), function(i) {
    query <- cbind(c(q$left[i], q$right[i]), q_y[i])
    subject <- cbind(c(s$left[i], s$right[i]), s_y[i])
    if (ribbon$turn[i]) subject <- subject[2:1, , drop = FALSE]
    xy <- rbind(query, ggchord_grid_connection_path(query[2L, ], subject[2L, ], route),
                subject[2:1, ], ggchord_grid_connection_path(subject[1L, ], query[1L, ], route))
    data.frame(x = xy[, 1L], y = xy[, 2L], group = i, source_row = i, .q_n = 2L, .s_n = 2L)
  })
  geometry <- ggchord_rbind_fill(pieces)
  input <- ribbon$input
  if (is.null(geometry)) {
    geometry <- input
    geometry$x <- geometry$y <- numeric()
    geometry$group <- integer()
  }
  flow <- ggchord_ribbon_flow(layer, geometry, NULL, plot)
  ggchord_draw_layer(flow$layer, ggchord_attach_input_columns(flow$data, input), input)
}

ggchord_check_grid_ribbon_limits <- function(plot, frame) {
  limits <- plot$coordinates$limits
  for (layer in plot$layers) {
    ribbon <- layer$ggchord_params$grid_ribbon
    if (is.null(ribbon)) next
    for (ends in list(ribbon$q, ribbon$s)) {
      centre <- ggchord_grid_connection_centres(ends, frame)
      if (ggchord_grid_outside_limits(ends$left, ends$right, limits$x) ||
          ggchord_grid_outside_limits(centre - .5, centre + .5, limits$y))
        ggchord_stop("geom_link_ribbon() in coord_grid(): coordinate limits hide part of an interval")
    }
  }
}
