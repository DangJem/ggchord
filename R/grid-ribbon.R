# Native Grid ribbons and registered Fusion endpoints must cover exactly the
# same cells. Check original columns (including gaps) separately from their
# display slots: consecutive source positions alone cannot prove either.
ggchord_grid_source_span <- function(observed, bounds) {
  limits <- range(bounds)
  inside <- which(observed$pos >= limits[1L] & observed$pos <= limits[2L])
  if (length(inside) != diff(limits) + 1) return(NULL)
  cols <- range(observed$column[inside])
  span <- which(observed$column >= cols[1L] & observed$column <= cols[2L])
  if (length(span) != diff(cols) + 1) return(NULL)
  span <- span[order(observed$column[span])]
  bases <- span[!observed$is_gap[span]]
  step <- if (observed$strand[1L] == "-") -1 else 1
  if (length(bases) != length(inside) || any(diff(observed$pos[bases]) != step)) return(NULL)
  span
}

ggchord_grid_consecutive_slots <- function(slots) {
  steps <- diff(slots)
  !anyNA(slots) && (all(steps == 1L) || all(steps == -1L))
}

# Encode strictly increasing integer addresses by their consecutive runs.
# Queries need only identify the containing run and its two endpoint rows.
ggchord_grid_address_runs <- function(value, rows) {
  first <- which(c(TRUE, diff(as.double(value)) != 1))
  if (!length(value)) first <- integer()
  last <- c(tail(first, -1L) - 1L, length(value))[seq_along(first)]
  list(lower = value[first], upper = value[last], first = first, rows = rows)
}

ggchord_grid_span_index <- function(row) {
  if (!nrow(row) || anyNA(row$column) || anyDuplicated(row$column) ||
      is.unsorted(row$column) || anyNA(row$is_gap) ||
      any(is.na(row$pos) != row$is_gap) || length(unique(row$strand)) != 1L ||
      !row$strand[1L] %in% c("+", "-")) return(NULL)
  bases <- which(!row$is_gap)
  if (row$strand[1L] == "-") bases <- rev(bases)
  positions <- row$pos[bases]
  if (is.unsorted(positions, strictly = TRUE)) return(NULL)
  list(column = ggchord_grid_address_runs(row$column, seq_len(nrow(row))),
    source = ggchord_grid_address_runs(positions, bases), columns = row$column)
}

ggchord_grid_indexed_span <- function(index, start, end, space) {
  runs <- index[[space]]
  run <- findInterval(start, runs$lower)
  result <- matrix(NA_integer_, nrow = length(start), ncol = 2L)
  at <- which(run > 0L & end >= start)
  at <- at[end[at] <= runs$upper[run[at]]]
  if (!length(at)) return(result)
  offset <- runs$first[run[at]] - runs$lower[run[at]]
  first <- runs$rows[start[at] + offset]
  last <- runs$rows[end[at] + offset]
  lower <- pmin(first, last)
  upper <- pmax(first, last)
  # All intervening cells, including gaps, must occupy consecutive original
  # columns. Strictly increasing unique columns make this endpoint test exact.
  valid <- index$columns[upper] - index$columns[lower] == upper - lower
  result[at[valid], ] <- cbind(lower[valid], upper[valid])
  result
}

ggchord_grid_slot_runs <- function(slots) {
  steps <- diff(slots)
  list(forward = c(0, cumsum(is.na(steps) | steps != 1)),
    reverse = c(0, cumsum(is.na(steps) | steps != -1)))
}

ggchord_grid_indexed_slots <- function(runs, first, last) {
  runs$forward[first] == runs$forward[last] |
    runs$reverse[first] == runs$reverse[last]
}

ggchord_grid_indexed_ribbon <- function(row, visible, addresses, spans, start, end, space) {
  n <- length(start)
  first <- spans[, 1L]
  last <- spans[, 2L]
  reason <- rep(NA_character_, n)
  reason[start > end] <- ": start must not exceed end"
  reason[is.na(reason) & is.na(first)] <- if (space == "source")
    ": source interval is incomplete or inconsistent with the grid row's strand and columns" else
    ": interval is not fully visible on its grid row"
  at <- which(is.na(reason))
  # Prefix counts record missing/display-hidden cells and changes of block.
  # They remain valid for differently sized overlapping requests.
  hidden <- c(0, cumsum(!visible | is.na(addresses$block)))
  missing <- hidden[last[at] + 1L] != hidden[first[at]]
  reason[at[missing]] <- ": interval is not fully visible on its grid row"
  at <- at[!missing]
  steps <- diff(addresses$block)
  blocks <- c(0, cumsum(is.na(steps) | steps != 0))
  wrapped <- blocks[last[at]] != blocks[first[at]]
  reason[at[wrapped]] <- ": interval spans different wrapped blocks"
  at <- at[!wrapped]
  consecutive <- ggchord_grid_indexed_slots(ggchord_grid_slot_runs(addresses$x),
    first[at], last[at])
  reason[at[!consecutive]] <- ": interval requires consecutive grid columns in forward or reverse order"
  a <- addresses$x[first]
  b <- addresses$x[last]
  list(reason = reason, block = addresses$block[first], left = pmin(a, b) - .5,
    right = pmax(a, b) + .5, reversed = (a > b) != (row$strand[1L] == "-"))
}

ggchord_grid_ribbon_interval <- function(observed, visible, addresses, bounds, space, caller) {
  if (bounds[1L] > bounds[2L]) ggchord_stop(caller, ": start must not exceed end")
  if (space == "source") {
    span <- ggchord_grid_source_span(observed, bounds)
    if (is.null(span)) ggchord_stop(caller,
      ": source interval is incomplete or inconsistent with the grid row's strand and columns")
  } else {
    span <- which(observed$column >= bounds[1L] & observed$column <= bounds[2L])
    span <- span[order(observed$column[span])]
    if (length(span) != diff(bounds) + 1)
      ggchord_stop(caller, ": interval is not fully visible on its grid row")
  }
  if (!all(visible[span]))
    ggchord_stop(caller, ": interval is not fully visible on its grid row")
  address <- addresses[span, , drop = FALSE]
  if (anyNA(address$block))
    ggchord_stop(caller, ": interval is not fully visible on its grid row")
  if (any(address$block != address$block[1L]))
    ggchord_stop(caller, ": interval spans different wrapped blocks")
  if (!ggchord_grid_consecutive_slots(address$x))
    ggchord_stop(caller, ": interval requires consecutive grid columns in forward or reverse order")
  col_rev <- if (nrow(address) > 1L) address$x[1L] > tail(address$x, 1L) else FALSE
  strand_rev <- (space == "source") && identical(observed$strand[1L], "-")
  list(block = address$block[1L], left = min(address$x) - .5, right = max(address$x) + .5,
    reversed = xor(col_rev, strand_rev))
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
    # Each registered row has one continuity and visibility index. Complete
    # overlapping intervals are checked without copying their interior cells.
    indexed <- list()
    local <- integer(length(ids))
    for (at in split(seq_along(ids), ids)) {
      id <- ids[at[1L]]
      row <- observed[[id]][c("column", "pos", "is_gap", "strand")]
      row <- row[order(row$column), , drop = FALSE]
      visible <- row$column %in% displayed[[id]]
      addresses <- ggchord_grid_addresses(domain, rep("", nrow(row)), row$column)
      index <- ggchord_grid_span_index(row)
      indexed[[id]] <- if (is.null(index))
        list(cells = row, visible = visible, addresses = addresses) else
        ggchord_grid_indexed_ribbon(row, visible, addresses,
          ggchord_grid_indexed_span(index, start[at], end[at], space),
          start[at], end[at], space)
      local[at] <- seq_along(at)
    }
    rows <- lapply(seq_along(ids), function(j) {
      id <- ids[j]
      label <- paste0(caller, " (", side, " interval on ", id, ", record ", j, ")")
      row <- indexed[[id]]
      extent <- if (!is.null(row$cells)) {
        ggchord_grid_ribbon_interval(row$cells, row$visible, row$addresses,
          c(start[j], end[j]), space, label)
      } else {
        k <- local[j]
        if (!is.na(row$reason[k])) ggchord_stop(label, row$reason[k])
        list(block = row$block[k], left = row$left[k], right = row$right[k],
          reversed = row$reversed[k])
      }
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
