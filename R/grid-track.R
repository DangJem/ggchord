ggchord_prepare_grid_tracks <- function(plot, columns, rows) {
  tracks <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_type, "track"), logical(1)))
  prepared <- lapply(plot$layers[tracks], function(layer) {
    params <- layer$ggchord_params
    if (identical(params$native_stat, "coverage") || isTRUE(params$closed))
      ggchord_stop("Grid tracks require a native geom with a column or row mapping")
    source <- ggchord_layer_input_data(layer, plot$data)
    capture <- params$stage_capture
    if (!is.null(capture)) capture$source <- source
    if (is.null(params$native_geom) && identical(params$track_kind, "tile")) {
      input <- ggchord_resolve_layer_input(layer, plot$data, data = source)
      ggchord_require_columns(input, c("start", "end"), "Grid interval track")
      ggchord_project_integer(input$start, "start", "Grid interval track")
      ggchord_project_integer(input$end, "end", "Grid interval track")
      if (any(input$start > input$end)) ggchord_stop("Grid interval track requires start <= end")
      if (!is.null(capture)) {
        if ("mapped" %in% capture$requested) capture$mapped <- input
        if ("statistic" %in% capture$requested) capture$statistic <- input
      }
      copy <- ggproto(NULL, layer, ggchord_input_data = input)
      return(list(layer = copy, by_row = FALSE, interval = TRUE))
    }
    if (is.null(params$native_geom)) ggchord_stop("Grid tracks require a native geom")
    mapping <- params$native_mapping %||% aes()
    bad_axes <- intersect(names(mapping), c("x", "column", "row_id"))
    if (length(bad_axes))
      ggchord_stop("Grid track: use pos for column tracks, seq_id for row tracks, or seq_id and pos for cell tracks; unsupported role ", bad_axes[1L])
    ggchord_require_columns(source, character(), "Grid track")
    if (inherits(source, "ggchord_signal_df"))
      mapping <- ggchord_apply_canonical_mapping(mapping, source, "track_numeric", params)
    has_pos <- "pos" %in% names(mapping)
    has_seq <- "seq_id" %in% names(mapping)
    has_source_pos <- "source_pos" %in% names(mapping)
    if (!has_pos && !has_seq && isTRUE(params$native_inherit)) {
      if ("pos" %in% names(plot$mapping)) {
        mapping$pos <- plot$mapping$pos
        has_pos <- TRUE
      }
      if ("seq_id" %in% names(plot$mapping)) {
        mapping$seq_id <- plot$mapping$seq_id
        has_seq <- TRUE
      }
    }
    if (!has_pos && !has_seq)
      ggchord_stop("Grid track: map pos (column track), seq_id (row track), or seq_id and pos (cell track)")
    cells <- plot$ggchord_alignment
    if (has_seq && has_pos) {
      mapped <- ggchord_map_roles(source, mapping,
        intersect(c("seq_id", "pos", "instance_id", "source_pos"), names(mapping)), "Grid cell track")
      if (!identical(params$native_geom, "point") || !identical(params$native_stat, "identity"))
        ggchord_stop("Grid cell tracks mapping both seq_id and pos require point Geom and identity Stat")
      coord_val <- if (has_source_pos) mapped$source_pos else mapped$pos
      ggchord_project_integer(coord_val, if (has_source_pos) "source_pos" else "pos", "Grid cell track")
      target <- ggchord_grid_target_rows(cells, mapped$seq_id, mapped[["instance_id"]], "Grid cell track")
      use_source <- has_source_pos || inherits(source, "ggchord_signal_df")
      observed <- if (use_source) !cells$is_gap else rep(TRUE, nrow(cells))
      cell_pos <- if (use_source) cells$pos[observed] else cells$column[observed]
      key <- function(row, pos) paste(nchar(row, type = "bytes"), row, sprintf("%.0f", pos), sep = ":")
      at <- match(key(target, coord_val), key(cells$row_id[observed], cell_pos))
      if (anyNA(at)) ggchord_stop("Grid cell track: an observation is not registered in its grid row")
      x <- cells$column[observed][at]
      by_row <- FALSE
    } else if (has_seq) {
      mapped <- ggchord_map_roles(source, mapping,
        intersect(c("seq_id", "instance_id"), names(mapping)), "Grid row track")
      x <- ggchord_grid_target_rows(cells, mapped$seq_id, mapped[["instance_id"]], "Grid row track")
      by_row <- TRUE
    } else {
      x <- ggchord_eval_input_mapping("pos", ggchord_start_mapping(mapping$pos), source, "Grid column track")
      if (!length(x) %in% c(1L, nrow(source))) ggchord_stop("Grid track pos must be scalar or per observation")
      x <- rep_len(x, nrow(source))
      ggchord_project_integer(x, "pos", "Grid column track")
      by_row <- FALSE
    }
    index <- match(x, if (by_row) rows else columns)
    layer$ggchord_params$native_mapping[intersect(c("seq_id", "pos", "instance_id", "source_pos"),
      names(layer$ggchord_params$native_mapping))] <- NULL
    retained <- which(!is.na(index))
    data <- source[retained, , drop = FALSE]
    index_name <- tail(make.unique(c(names(data), ".ggchord_grid_index")), 1L)
    data[[index_name]] <- index[retained]
    layer$ggchord_params$native_mapping$x <- new_quosure(sym(index_name), emptyenv())
    reference <- make.unique(c(rows, "Grid"))[length(rows) + 1L]
    mapping_reference <- make.unique(c(names(data), ".ggchord_grid_reference"))[ncol(data) + 1L]
    data[[mapping_reference]] <- rep(reference, nrow(data))
    layer$ggchord_params$native_mapping$seq_id <- new_quosure(sym(mapping_reference), emptyenv())
    list(layer = layer, source = data, original = source, retained = retained, by_row = by_row,
      reference = data.frame(seq_id = reference, length = if (by_row) length(rows) else length(columns)))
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
    if (length(setdiff(band$rows, unique(plot$ggchord_alignment$row_id))))
      ggchord_stop("layout_track(): unknown row ID")
    copy <- if (isTRUE(item$interval)) layer else
      ggchord_compute_track_input(layer, plot, item$source, item$reference, FALSE,
        grid_rows = item$retained)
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
        ids <- if (nzchar(target)) unique(plot$ggchord_alignment$row_id) else ""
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

ggchord_grid_track_runs <- function(columns, start, end) {
  index <- ggchord_grid_range_index(columns)
  first <- findInterval(start, index$values, left.open = TRUE) + 1L
  last <- findInterval(end, index$values)
  rows <- which(first <= last)
  # Monotone display columns (including reversed or filtered domains) give
  # a single contiguous run. An arbitrary user order can yield many runs.
  if (!is.unsorted(columns) || !is.unsorted(rev(columns))) {
    a <- index$rows[first[rows]]
    b <- index$rows[last[rows]]
    return(data.frame(row = rows, left = pmin(a, b) - 1, right = pmax(a, b)))
  }
  runs <- lapply(rows, function(row) {
    cells <- sort(index$rows[seq.int(first[row], last[row])])
    breaks <- which(c(TRUE, diff(cells) != 1))
    ends <- c(tail(breaks, -1L) - 1L, length(cells))
    data.frame(row = row, left = cells[breaks] - 1, right = cells[ends])
  })
  ggchord_rbind_fill(runs) %||% data.frame(row = integer(), left = numeric(), right = numeric())
}

ggchord_project_grid_tracks <- function(plot, frame, metric, space) {
  domain <- plot$ggchord$grid_domain
  axes <- list()
  limits <- list()
  tracks <- which(vapply(plot$layers, function(layer)
    identical(layer$ggchord_type, "track"), logical(1)))
  rows <- unique(plot$ggchord_alignment$row_id)
  block_starts <- seq.int(1L, length(domain$columns), by = domain$width)
  instances <- expand.grid(seq_id = rows, column = domain$columns[block_starts],
    stringsAsFactors = FALSE)
  instances$instance_id <- instances$key <-
    ggchord_grid_addresses(domain, instances$seq_id, instances$column)$instance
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
    interval_group <- 0L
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
            row_labels$y[match(placement$row, row_labels$row_id)] +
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
          positions <- row_labels$y[match(domain$rows, row_labels$row_id)]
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
          runs <- ggchord_grid_track_runs(columns, data$start, data$end)
          if (nrow(runs)) {
            pos <- as.vector(rbind(runs$left, runs$right, runs$right, runs$left))
            xy <- at_value(pos, NULL, rep(c(0, 0, 1, 1), nrow(runs)))
            parts[[length(parts) + 1L]] <- data.frame(x = xy[, 1L], y = xy[, 2L],
              group = rep(interval_group + seq_len(nrow(runs)), each = 4L),
              source_row = rep(runs$row, each = 4L), track_id = id,
              label = NA_character_, .component = "track_poly")
            interval_group <- interval_group + nrow(runs)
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
          reference <- local$seq_id[1L]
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
        instance <- unique(frame$blocks$instance[frame$blocks$row_id == placement$row &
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
