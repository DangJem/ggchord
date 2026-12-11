ggchord_prepare_grid_tracks <- function(plot, columns, rows) {
  tracks <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_type, "track"), logical(1)))
  prepared <- lapply(plot$layers[tracks], function(layer) {
    params <- layer$ggchord_params
    if (identical(params$native_stat, "coverage") || isTRUE(params$closed))
      ggchord_stop("Grid tracks require a native geom with a column or row mapping")
    source <- ggchord_layer_input_data(layer, plot$data)
    if (is.null(params$native_geom) && identical(params$track_kind, "tile")) {
      input <- ggchord_resolve_layer_input(layer, plot$data, data = source)
      ggchord_require_columns(input, c("start", "end"), "Grid interval track")
      ggchord_project_integer(input$start, "start", "Grid interval track")
      ggchord_project_integer(input$end, "end", "Grid interval track")
      if (any(input$start > input$end)) ggchord_stop("Grid interval track requires start <= end")
      copy <- ggproto(NULL, layer, ggchord_input_data = input)
      return(list(layer = copy, by_row = FALSE, interval = TRUE))
    }
    if (is.null(params$native_geom)) ggchord_stop("Grid tracks require a native geom")
    mapping <- params$native_mapping
    address <- mapping$x %||% (if (isTRUE(params$native_inherit)) plot$mapping$x)
    if (is.null(address)) ggchord_stop("Grid tracks require a column or row x mapping")
    x <- ggchord_eval_input_mapping("x", ggchord_start_mapping(address), source, "Grid track")
    if (!length(x) %in% c(1L, nrow(source))) ggchord_stop("Grid track x must be scalar or per observation")
    x <- rep_len(x, nrow(source))
    by_row <- is.character(x) || is.factor(x)
    if (by_row && any(!x %in% plot$ggchord_alignment$accver))
      ggchord_stop("Grid track x contains an unknown row ID")
    if (!by_row) ggchord_project_integer(x, "x", "Grid track")
    index <- match(x, if (by_row) rows else columns)
    layer$ggchord_params$native_mapping$accver <- NULL
    retained <- which(!is.na(index))
    data <- source[retained, , drop = FALSE]
    index_name <- tail(make.unique(c(names(data), ".ggchord_grid_index")), 1L)
    data[[index_name]] <- index[retained]
    layer$ggchord_params$native_mapping$x <- new_quosure(sym(index_name), emptyenv())
    reference <- make.unique(c(rows, "Grid"))[length(rows) + 1L]
    mapping_accver <- make.unique(c(names(data), ".ggchord_grid_reference"))[ncol(data) + 1L]
    data[[mapping_accver]] <- rep(reference, nrow(data))
    layer$ggchord_params$native_mapping$accver <- new_quosure(sym(mapping_accver), emptyenv())
    list(layer = layer, source = data, original = source, retained = retained, by_row = by_row,
      reference = data.frame(accver = reference, length = if (by_row) length(rows) else length(columns)))
  })
  plot$ggchord$grid_track_side <- setNames(lapply(prepared, function(item)
    if (item$by_row) "right" else "top"),
    vapply(prepared, function(item) item$layer$ggchord_layer_id, character(1)))
  plot <- ggchord_prepare_position_scales(plot)
  values <- list()
  for (index in seq_along(tracks)) {
    item <- prepared[[index]]
    layer <- item$layer
    id <- layer$ggchord_params$track_id
    band <- plot$ggchord$track_bands[[id]]
    if (item$by_row != (band$side %in% c("left", "right")))
      ggchord_stop("Track '", id, "': side must match the column or row mapping")
    if (item$by_row && !is.null(band$rows))
      ggchord_stop("layout_track(): rows applies to column tracks")
    if (length(setdiff(band$rows, unique(plot$ggchord_alignment$accver))))
      ggchord_stop("layout_track(): unknown row ID")
    copy <- if (isTRUE(item$interval)) layer else
      ggchord_compute_track_input(layer, plot, item$source, item$reference, FALSE)
    if (!isTRUE(item$interval)) {
      source_members <- function(rows) if (!is.null(rows)) item$retained[rows]
      copy$ggchord_input_data$source_rows <- I(lapply(copy$ggchord_input_data$source_rows, source_members))
      capture <- copy$ggchord_params$stage_capture
      if (!is.null(capture$statistic)) capture$statistic$source_rows <- copy$ggchord_input_data$source_rows
      copy$ggchord_params$track_sources <- item$original
    }
    plot$layers[[tracks[index]]] <- copy
    values[[id]] <- if (isTRUE(item$interval)) values[[id]] %||% numeric() else
      c(values[[id]], ggchord_track_domain_values(copy$ggchord_input_data, copy$ggchord_params))
  }
  plot <- ggchord_track_quantities(plot)
  domains <- ggchord_train_track_domains(plot, values)
  plot$ggchord$grid_track_domains <- domains
  placements <- list()
  totals <- list(top = 0, bottom = 0, left = 0, right = 0,
    row_top = setNames(numeric(length(rows)), rows),
    row_bottom = setNames(numeric(length(rows)), rows))
  bands <- plot$ggchord$track_bands
  for (id in names(bands)[order(vapply(bands, `[[`, numeric(1), "track_order"))]) {
    band <- bands[[id]]
    targets <- if (is.null(band$rows)) "" else intersect(rows, band$rows)
    for (target in targets) {
      key <- if (nzchar(target)) paste0("row_", band$side) else band$side
      resolve <- function(value, field) {
        if (!nzchar(target) && length(unlist(value)) != 1L)
          ggchord_stop("Global grid track ", field, " must be one distance")
        ids <- if (nzchar(target)) unique(plot$ggchord_alignment$accver) else ""
        as.numeric(process_sequence_param(value, ids, field, 0)[match(target, ids)])
      }
      width <- resolve(band$width, "thickness")
      gap <- resolve(band$gap, "gap")
      near <- (if (nzchar(target)) totals[[key]][[target]] else totals[[key]]) + gap
      if (nzchar(target)) totals[[key]][[target]] <- near + width else totals[[key]] <- near + width
      placements[[id]] <- rbind(placements[[id]], data.frame(row = target,
        side = band$side, near = near, width = width))
    }
  }
  plot$ggchord$grid_track_space <- totals
  plot$ggchord$grid_track_placements <- placements
  plot
}

ggchord_grid_track_space <- function(plot) plot$ggchord$grid_track_space

ggchord_project_grid_tracks <- function(plot, frame, metric, space) {
  domain <- plot$ggchord$grid_domain
  axes <- list()
  limits <- list()
  tracks <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_type, "track"), logical(1)))
  rows <- unique(plot$ggchord_alignment$accver)
  block_starts <- seq.int(1L, length(domain$columns), by = domain$width)
  instances <- expand.grid(accver = rows, col = domain$columns[block_starts],
    stringsAsFactors = FALSE)
  instances$instance_id <- instances$key <-
    ggchord_grid_addresses(domain, instances$accver, instances$col)$instance
  for (index in tracks) {
    layer <- ggchord_bind_visual_mapping(plot$layers[[index]], plot)
    params <- layer$ggchord_params
    id <- params$track_id
    band <- plot$ggchord$track_bands[[id]]
    placements <- plot$ggchord$grid_track_placements[[id]]
    trained <- plot$ggchord$grid_track_domains[[id]]
    scale <- trained$scale
    data <- layer$ggchord_input_data
    interval <- is.null(params$native_geom) && identical(params$track_kind, "tile")
    parts <- list()
    rulers <- list()
    chosen <- if (is.null(band$axis_sequences)) head(placements$row, 1L) else
      ggchord_axis_selection(band$axis_sequences, rows, instances)
    if (NROW(placements) && (interval || isTRUE(trained$has_domain))) {
      style <- ggchord_track_axis_style(plot, id)
      for (block in seq_len(domain$count)) for (target in seq_len(nrow(placements))) {
        placement <- placements[target, , drop = FALSE]
        horizontal <- placement$side %in% c("top", "bottom")
        positive <- placement$side %in% c("top", "right")
        row_labels <- frame$labels[frame$labels$block == block, , drop = FALSE]
        first <- (block - 1L) * domain$width + 1L
        count <- min(domain$width, length(domain$columns) - first + 1L)
        if (horizontal) {
          edge <- if (nzchar(placement$row)) {
            row_labels$y[match(placement$row, row_labels$accver)] +
              if (positive) .5 + space$pair * metric[2L] else -.5
          } else if (positive) {
            frame$content_top[block] - space$logo * metric[2L] - space$top * metric[2L]
          } else frame$content_bottom[block]
          length_along <- count
          offset <- first - 1L
          along <- function(pos) pos + .5
        } else {
          edge <- if (positive) count + .5 else .5
          length_along <- length(domain$rows)
          offset <- 0
          positions <- row_labels$y[match(domain$rows, row_labels$accver)]
          along <- function(pos) {
            stats::approx(c(0, seq_along(positions) - .5, length(positions)),
              c(positions[1L] + .5, positions, tail(positions, 1L) - .5), pos)$y
          }
        }
        normal <- if (horizontal) 2L else 1L
        at_value <- function(pos, reference, value) {
          distance <- edge + (if (positive) 1 else -1) *
            (placement$near + value * placement$width) * metric[normal]
          if (horizontal) cbind(along(pos), distance) else cbind(distance, along(pos))
        }
        if (interval) {
          columns <- domain$columns[seq.int(first, length.out = count)]
          for (row in seq_len(nrow(data))) {
            cells <- which(columns >= data$start[row] & columns <= data$end[row])
            if (!length(cells)) next
            for (run in split(cells, cumsum(c(TRUE, diff(cells) != 1)))) {
              ends <- range(run) - c(1, 0)
              xy <- at_value(c(ends, rev(ends)), NULL, c(0, 0, 1, 1))
              parts[[length(parts) + 1L]] <- data.frame(x = xy[, 1L], y = xy[, 2L],
                group = length(parts) + 1L, source_row = row, track_id = id,
                label = NA_character_, .component = "track_poly")
            }
          }
        } else {
          lower <- offset + .5
          upper <- lower + length_along
          split_bars <- horizontal && domain$count > 1L && params$native_geom %in% c("bar", "col", "tile")
          keep <- if (split_bars) which(data$start < upper & data$end > lower) else
            which(data$pos >= lower & (data$pos < upper |
              data$pos == upper & (!horizontal || block == domain$count)))
          local <- data[keep, , drop = FALSE]
          if (split_bars) {
            local$start <- pmax(local$start, lower)
            local$end <- pmin(local$end, upper)
          }
          for (field in intersect(c("pos", "start", "end", "xend"), names(local)))
            local[[field]] <- local[[field]] - offset - .5
        }
        if (!interval && nrow(local)) {
          reference <- local$accver[1L]
          layout <- list(collinear = TRUE,
            sequence_reference = list(lens = setNames(length_along, reference)))
          geometry_params <- params
          if (domain$count > 1L) geometry_params$bounds <- "clip"
          geometry <- if (params$native_geom == "point") {
            fraction <- ggchord_track_fraction(scale, scale$transform(local$track_value))
            ggchord_track_points(local, geometry_params, layout, at_value, fraction)
          } else ggchord_track_native_geometry(local, geometry_params, layout, scale, at_value, seq_len(nrow(local)))
          if (nrow(geometry)) {
            geometry$source_row <- keep[geometry$source_row]
            geometry$group <- paste(block, target, geometry$group, sep = "/")
            parts[[length(parts) + 1L]] <- geometry
          }
        }
        instance <- unique(frame$blocks$instance[frame$blocks$accver == placement$row &
          frame$blocks$block == block])
        if (!interval && isTRUE(scale$ggchord_track_axis) && any(c(placement$row, instance) %in% chosen)) {
          axis_scale <- scale
          if (is_waiver(scale$breaks) && is.null(scale$n.breaks)) {
            axis_scale <- scale$clone()
            axis_scale$n.breaks <- max(2, floor(placement$width / 4))
          }
          for (start in ggchord_track_ends(band$axis_position)) {
            anchor <- if (start) 0 else length_along
            point <- function(fraction) at_value(rep(anchor, length(fraction)), NULL, fraction)
            tangent <- if (horizontal) c(if (start) -1 else 1, 0) else c(0, if (start) 1 else -1)
            ruler <- ggchord_track_axis_geometry(axis_scale, id, placement$row, style, point,
              tangent * metric, tangent)
            ruler$group <- length(rulers) + 1L
            rulers[[length(rulers) + 1L]] <- ruler
            for (kind in c("text", "title")) {
              labels <- ruler[ruler$.component == paste0("track_axis_", kind) &
                !ruler$.axis_hidden, , drop = FALSE]
              axis_style <- style[[paste0("axis_", kind, "_params")]]
              if (!nrow(labels)) next
              wide <- ggchord_track_axis_extent(labels$label, axis_style, c(1, 0)) * metric[1L]
              high <- ggchord_track_axis_extent(labels$label, axis_style, c(0, 1)) * metric[2L]
              limits[[length(limits) + 1L]] <- data.frame(
                x = c(labels$x - wide, labels$x + wide), y = c(labels$y - high, labels$y + high))
            }
          }
        }
      }
    }
    geometry <- ggchord_rbind_fill(parts) %||% ggchord_empty_track_geometry()
    plot$layers[[index]] <- ggchord_draw_layer(layer, ggchord_attach_input_columns(geometry, data), data)
    if (length(rulers) && is.null(axes[[id]])) {
      owner <- plot$layers[[index]]
      fields <- c("axis_line_params", "axis_tick_params", "axis_text_params",
        "axis_title_params", "axis_check_overlap")
      owner$geom_params[fields] <- style[fields]
      axes[[id]] <- ggchord_track_axis_layer(owner, ggchord_rbind_fill(rulers))
    }
  }
  plot$layers <- c(plot$layers, unname(axes))
  if (length(limits)) plot$layers <- c(plot$layers, list(ggplot2::geom_blank(
    aes(x, y), data = ggchord_rbind_fill(limits), inherit.aes = FALSE)))
  plot
}
