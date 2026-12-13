ggchord_prepare_grid_connections <- function(plot, domain) {
  connections <- which(vapply(plot$layers, function(layer) {
    isTRUE(layer$ggchord_type %in% c("link", "ribbon")) &&
      is.null(layer$ggchord_params$grid_arc_space)
  }, logical(1)))
  if (!length(connections)) return(plot)
  if (!inherits(plot$facet, "FacetNull"))
    ggchord_stop("Grid point links and ribbons require a single coord_grid() panel")

  # A character layer may draw only some of the registered cells. Resolve
  # it once so both the visibility check and the drawing use the same data.
  characters <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_character_space, "alignment") && !isTRUE(layer$grid_consensus), logical(1)))
  shown <- lapply(characters, function(i) {
    layer <- plot$layers[[i]]
    data <- layer$layer_data(plot$data)
    plot$layers[[i]] <<- ggproto(NULL, layer, data = data)
    data[c("row_id", "column")]
  })
  displayed <- if (length(shown)) do.call(rbind, shown) else plot$ggchord_alignment
  displayed <- split(displayed$column, displayed$row_id, drop = TRUE)
  observed <- split(plot$ggchord_alignment, plot$ggchord_alignment$row_id, drop = TRUE)

  for (i in connections) {
    layer <- plot$layers[[i]]
    params <- layer$ggchord_params
    ribbon <- identical(layer$ggchord_type, "ribbon")
    caller <- if (ribbon) "geom_link_ribbon() in coord_grid()" else "geom_link_line() in coord_grid()"
    space <- if (ribbon) params$grid_ribbon_space else params$grid_link_space
    if (is.null(space)) space <- "source"
    if (!is.null(params$source_stat) || !is.null(params$link_stat) ||
        !ggchord_is_data_identity(params$feature_position))
      ggchord_stop(caller, ": use identity Stat and Position")
    if (params$route$route == "shared" || isTRUE(params$route$explicit_bulge))
      ggchord_stop(caller, ": use a straight or curved route without bulge")

    layer$ggchord_params$reference <- NULL
    layer$ggchord_params$visual_source <- new.env(parent = emptyenv())
    layer$ggchord_input_mapping[c("x", "y", "group")] <- NULL
    layer$aes_params[c("x", "y", "group")] <- NULL
    input <- ggchord_resolve_layer_input(layer, plot$data)
    prepare <- if (ribbon) ggchord_prepare_grid_ribbon else ggchord_prepare_grid_link
    plot$layers[[i]] <- prepare(layer, input, domain, observed, displayed, space, caller, plot$ggchord_alignment)
  }
  plot
}

ggchord_prepare_grid_link <- function(layer, input, domain, observed, displayed, space, caller, cells) {
  ggchord_require_columns(input, ggchord_schema$point_link$required, caller)
  ggchord_project_integer(input$pos, "pos", caller)
  ggchord_project_integer(input$pos2, "pos2", caller)
  q_ids <- ggchord_grid_target_rows(cells, input$seq_id, input[["row_id"]], caller)
  s_ids <- ggchord_grid_target_rows(cells, input$seq_id2, input[["row_id2"]], caller)
  if (any(!q_ids %in% domain$rows | !s_ids %in% domain$rows))
    ggchord_stop(caller, ": both endpoint rows must be visible in the grid")
  if (any(q_ids == s_ids))
    ggchord_stop(caller, ": use two distinct rows, or route = 'arc' for pairs in one row")
  field <- if (space == "source") "pos" else "column"
  ends <- function(ids, positions, side) {
    if (!length(ids)) return(data.frame(row = integer(), x = numeric(), block = integer()))
    columns <- vapply(seq_along(ids), function(i) {
      id <- ids[i]
      cells <- observed[[id]]
      column <- cells$column[match(positions[i], cells[[field]])]
      if (!column %in% displayed[[id]])
        ggchord_stop(caller, ": ", side, " endpoint is not visible on row '", id, "' (record ", i, ")")
      column
    }, numeric(1))
    address <- ggchord_grid_addresses(domain, ids, columns)
    if (anyNA(address$block))
      ggchord_stop(caller, ": ", side, " endpoint is outside the displayed columns",
        ggchord_input_rows(is.na(address$block)))
    data.frame(row = match(ids, domain$rows), x = address$x, block = address$block)
  }
  q <- ends(q_ids, input$pos, "query")
  s <- ends(s_ids, input$pos2, "subject")
  if (any(q$block != s$block))
    ggchord_stop(caller, ": endpoints are in different wrapped blocks", ggchord_input_rows(q$block != s$block))
  layer$ggchord_params$grid_link <- list(input = input, q = q, s = s)
  layer
}

ggchord_grid_connection_centres <- function(ends, frame) {
  n <- nrow(frame$labels) / length(frame$content_top)
  frame$labels$y[ends$row + (ends$block - 1L) * n]
}

ggchord_grid_connection_path <- function(from, to, route) {
  if (route$route == "straight") return(rbind(from, to))
  bend <- ggchord_connection_bend(route) * (to[2L] - from[2L])
  bezier_pts(from, to, from + c(0, bend), to - c(0, bend), n = 50L)
}

ggchord_grid_link_fronts <- function(link, frame) {
  query <- ggchord_grid_connection_centres(link$q, frame)
  subject <- ggchord_grid_connection_centres(link$s, frame)
  half <- sign(subject - query) * .5
  list(query = query + half, subject = subject - half)
}

ggchord_project_grid_link <- function(layer, plot, frame) {
  link <- layer$ggchord_params$grid_link
  fronts <- ggchord_grid_link_fronts(link, frame)
  route <- layer$ggchord_params$route
  pieces <- lapply(seq_len(nrow(link$q)), function(i) {
    xy <- ggchord_grid_connection_path(
      c(link$q$x[i], fronts$query[i]), c(link$s$x[i], fronts$subject[i]), route)
    data.frame(x = xy[, 1L], y = xy[, 2L], group = i, source_row = i)
  })
  geometry <- ggchord_rbind_fill(pieces)
  if (is.null(geometry)) {
    geometry <- link$input
    geometry$x <- geometry$y <- numeric()
    geometry$group <- integer()
  }
  layer <- ggchord_bind_visual_mapping(layer, plot)
  ggchord_draw_layer(layer, ggchord_attach_input_columns(geometry, link$input), link$input)
}

ggchord_grid_outside_limits <- function(lower, upper, limit) {
  if (is.null(limit)) return(FALSE)
  if (!anyNA(limit)) limit <- sort(limit)
  any(lower < limit[1L] | upper > limit[2L], na.rm = TRUE)
}

ggchord_check_grid_link_limits <- function(plot, frame) {
  limits <- plot$coordinates$limits
  for (layer in plot$layers) {
    link <- layer$ggchord_params$grid_link
    if (is.null(link)) next
    fronts <- ggchord_grid_link_fronts(link, frame)
    ends_list <- list(query = link$q, subject = link$s)
    for (side in names(ends_list)) {
      ends <- ends_list[[side]]
      centre <- ggchord_grid_connection_centres(ends, frame)
      if (ggchord_grid_outside_limits(ends$x, ends$x, limits$x) ||
          ggchord_grid_outside_limits(pmin(centre, fronts[[side]]),
            pmax(centre, fronts[[side]]), limits$y))
        ggchord_stop("geom_link_line() in coord_grid(): coordinate limits hide a point endpoint")
    }
  }
}
