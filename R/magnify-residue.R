# Auto detail consumes observations, never raw reference metadata. A callback
# is intentionally not executed here: its lifetime belongs to a render.
ggchord_magnify_residue_reference <- function(plot, seqs, windows) {
  candidates <- Filter(function(x) identical(x$ggchord_character_space, "backbone") &&
    is.data.frame(x$data), plot$layers)
  if (length(candidates) != 1L) return(list(reason = "need_one_prepared_residue_layer"))
  data <- candidates[[1L]]$data
  ggchord_require_columns(data, c("seq_id", "pos", "letter"), "Auto Magnify")
  if (!"alphabet" %in% names(data)) {
    layer_alpha <- candidates[[1L]]$ggchord_alphabet
    if (is.null(layer_alpha)) ggchord_require_columns(data, "alphabet", "Auto Magnify")
    data$alphabet <- rep(layer_alpha, nrow(data))
  }
  rows_by_source <- split(seq_len(nrow(data)), data$seq_id)
  positions <- lapply(rows_by_source, function(rows) ggchord_grid_range_index(data$pos[rows]))
  source_lengths <- ggchord_focus_source(seqs)$length
  match_rows <- lapply(seq_len(nrow(windows)), function(i) {
    w <- windows[i, , drop = FALSE]
    low <- w$source_origin + w$start - 1
    high <- w$source_origin + w$end - 1
    id <- as.character(w$source_seq_id)
    candidates <- rows_by_source[[id]]
    at <- if (length(candidates)) candidates[ggchord_grid_range_rows(positions[[id]], low, high)] else integer()
    if (!is.null(data[["instance_id"]])) at <- at[which(is.na(data$instance_id[at]) | data$instance_id[at] == w$pred)]
    d <- data[at, , drop = FALSE]
    if (nrow(d) != high - low + 1 || anyDuplicated(d$pos)) return(NULL)
    # Display reversal does not change the observed letters or biological strand.
    d <- d[order(d$pos, decreasing = isTRUE(w$orientation == -1)), , drop = FALSE]
    d$row_id <- w$instance_id
    d$column <- seq_len(nrow(d))
    if (!"strand" %in% names(d)) d$strand <- "+"
    else d$strand[is.na(d$strand) | !nzchar(as.character(d$strand))] <- "+"
    d$source_scope <- "source"
    d$domain_type <- w$domain_type %||% "cell"
    d$source_length <- source_lengths[match(w$seq_id, seqs$seq_id)]
    d
  })
  if (any(vapply(match_rows, is.null, logical(1)))) return(list(reason = "incomplete_residue_window"))
  cells <- ggchord_rbind_fill(match_rows)
  alphabet <- unique(cells$alphabet)
  if (length(alphabet) != 1L) return(list(reason = "mixed_residue_alphabets"))
  list(cells = cells, windows = windows, alphabet = alphabet, width = max(cells$column))
}

ggchord_magnify_residue_alignment <- function(source, spec, caller) {
  built <- ggplot_build(source)
  cells <- built$plot$ggchord_alignment
  layout <- ggchord_alignment_layout(built, cells)
  data <- layout$character_data
  index <- ggchord_alignment_interval_index(list(layout = layout))
  window_rows <- new.env(parent = emptyenv())
  ids <- ggchord_magnify_window_ids(spec$region, caller)
  windows <- vector("list", nrow(spec$region))
  parts <- lapply(seq_len(nrow(spec$region)), function(i) {
    region <- spec$region[i, , drop = FALSE]
    instance <- ggchord_fusion_selector(region, "from_instance")
    matches <- ggchord_alignment_interval(list(layout = layout), spec$from_key,
      region$seq_id, region$start, region$end, instance, index = index)
    matches <- Filter(function(match) !isTRUE(match$fragment), matches)
    if (length(matches) != 1L)
      ggchord_stop(caller, ": residue interval must match one source-backed character row; candidates: ",
        paste(unique(data$display_row[data$seq_id == region$seq_id]), collapse = ", "))
    endpoint <- matches[[1L]]
    ggchord_check_interval_domain(region, endpoint$domain_type %||% "cell", caller)
    key <- as.character(endpoint$instance)
    prepared <- window_rows[[key]]
    if (is.null(prepared)) {
      row <- data[index$rows[[key]], , drop = FALSE]
      observed <- sort(row$pos[!row$is_gap])
      block <- split(observed, cumsum(c(TRUE, diff(observed) != 1)))
      prepared <- list(row = row, lower = vapply(block, min, numeric(1)),
        upper = vapply(block, max, numeric(1)), column = ggchord_grid_range_index(row$column))
      window_rows[[key]] <- prepared
    }
    row <- prepared$row
    chosen <- which(prepared$lower <= region$start & prepared$upper >= region$end)[1L]
    lo <- max(region$start - spec$expand, prepared$lower[chosen])
    hi <- min(region$end + spec$expand, prepared$upper[chosen])
    boundaries <- range(row$column[!row$is_gap & row$pos %in% c(lo, hi)])
    row <- row[ggchord_grid_range_rows(prepared$column, boundaries[1L], boundaries[2L]), , drop = FALSE]
    row$parent_alignment_row <- as.character(row$row_id)
    row$row_id <- ids[i]
    windows[[i]] <<- data.frame(instance_id = ids[i], seq_id = row$seq_id[1L],
      start = lo, end = hi, pred = endpoint$instance, source_origin = 1,
      source_seq_id = region$seq_id, domain_type = endpoint$domain_type %||% "cell",
      orientation = if (row$strand[1L] == "+") 1 else -1,
      expand_clipped = lo > region$start - spec$expand || hi < region$end + spec$expand)
    row[c("display_column", "display_col", "display_y", "display_row")] <- NULL
    row
  })
  detail <- ggchord_rbind_fill(parts)
  alphabet <- unique(detail$alphabet)
  if (length(alphabet) != 1L) ggchord_stop(caller, ": split mixed alphabets across residue views")
  attr(detail, "ggchord_conversion") <- attr(cells, "ggchord_conversion")
  list(cells = detail, windows = do.call(rbind, windows), alphabet = alphabet,
    width = diff(range(detail$column)) + 1)
}

ggchord_magnify_residue_plot <- function(recipe) {
  cells <- recipe$cells
  labels <- with(recipe$windows, setNames(paste0(source_seq_id, " ",
    start + source_origin - 1, "-", end + source_origin - 1), instance_id))
  columns <- sort(unique(cells$column))
  positions <- if (nrow(recipe$windows) == 1L)
    cells$pos[match(columns, cells$column)]
  x_scale <- if (is.null(positions)) scale_seq_discrete(breaks = NULL) else {
    occupied <- columns[!is.na(positions)]
    scale_seq_discrete(breaks = ggchord_alignment_breaks(occupied),
      labels = function(column) positions[match(column, columns)])
  }
  grid_map <- ggplot2::aes(seq_id = seq_id, pos = column, letter = letter,
    instance_id = row_id, source_pos = pos)
  plot <- ggchord(data = cells, mapping = grid_map) + layout_grid(order = recipe$windows$instance_id) + x_scale +
    ggplot2::scale_y_discrete(labels = labels) +
    geom_grid(alphabet = recipe$alphabet,
      aligned = if ("alignment_id" %in% names(cells)) TRUE else NULL,
      id = "residues") +
    coord_grid() +
    ggplot2::labs(x = if (!is.null(positions)) "Source position")
  plot$coordinates$ggchord_max_cell_mm <- 10
  plot
}

ggchord_magnify_compact_cells <- function(table, built, context, limit = NULL) {
  detail_limit <- built$layout$coord$ggchord_max_cell_mm
  if (!is.null(detail_limit)) limit <- min(c(limit, detail_limit))
  if (is.null(limit) || !identical(context$status, "measured") ||
      !is.null(built$plot$theme$panel.widths) || !is.null(built$plot$theme$panel.heights))
    return(NULL)
  residues <- Filter(function(layer) inherits(layer, "LayerResidue"), built$plot$layers)
  if (!length(residues) || any(!vapply(residues,
      function(layer) isTRUE(layer$geom_params$auto_size), logical(1)))) return(NULL)
  # Keep all ranges, scales and annotations. Only the single panel's physical
  # grid allocation changes, so its axes and the measured Fusion fronts agree.
  cell_mm <- context$panel_mm / c(diff(context$x_range), diff(context$y_range))
  shrink <- limit / max(abs(cell_mm))
  if (!is.finite(shrink) || shrink >= 1) return(NULL)
  entry <- table$layout[table$layout$name == "panel", ]
  if (nrow(entry) != 1L) return(NULL)
  table$widths[entry$l] <- unit(context$panel_mm[1L] * shrink, "mm")
  table$heights[entry$t] <- unit(context$panel_mm[2L] * shrink, "mm")
  table
}

ggchord_magnify_residue_fit <- function(recipe, dimensions) {
  # Rule out impossible widths before materialising a long reference window.
  defaults <- GeomResidue$default_aes
  symbols <- strsplit(switch(recipe$alphabet, DNA = "ACGTRYSWKMBDHVN",
    RNA = "ACGURYSWKMBDHVN", AA = "ACDEFGHIKLMNPQRSTVWYBXZJUO*"), "")[[1L]]
  glyphs <- data.frame(label = symbols, size = as.numeric(get_expr(defaults$size)),
    family = as.character(get_expr(defaults$family)), fontface = as.numeric(get_expr(defaults$fontface)),
    lineheight = as.numeric(get_expr(defaults$lineheight)))
  metrics <- ggchord_residue_glyph_metrics(glyphs) * 1.15
  if (recipe$width * min(metrics[, "width"]) > dimensions[1L] ||
      nrow(recipe$windows) * min(metrics[, "height"]) > dimensions[2L])
    return(NULL)
  plot <- ggchord_magnify_residue_plot(recipe)
  built <- ggplot_build(plot)
  table <- ggplot_gtable(built)
  context <- ggchord_panel_context(table, built)
  if (!identical(context$status, "measured")) return(NULL)
  data <- built$data[[1L]]
  coord <- built$layout$coord
  coord_params <- built$layout$panel_params[[1L]]
  lower <- coord$transform(data.frame(x = data$xmin, y = data$ymin), coord_params)
  upper <- coord$transform(data.frame(x = data$xmax, y = data$ymax), coord_params)
  fits <- ggchord_residue_glyph_fit(data, abs(upper$x - lower$x) * context$panel_mm[1L],
    abs(upper$y - lower$y) * context$panel_mm[2L])
  if (all(fits)) plot
}

ggchord_fusion_residue_levels <- function(plot, rectangles, area, shift) {
  changed <- FALSE
  for (id in names(plot$zooms)) {
    spec <- plot$zooms[[id]]
    child <- plot$panels[[spec$to_key]]
    recipe <- child$residue_recipe
    if (is.null(recipe)) next
    key <- spec$to_key
    rect <- rectangles[[key]]
    size <- c(diff(rect[1:2]), diff(rect[3:4])) * area
    center <- c(mean(rect[1:2]), mean(rect[3:4])) * area + shift
    alternative <- if (!isTRUE(child$plot$ggchord_fusion_level_lock)) local({
      vp <- grid::viewport(x = center[1L], y = center[2L],
        width = size[1L], height = size[2L], default.units = "mm")
      pushViewport(vp)
      on.exit(popViewport())
      ggchord_magnify_residue_fit(recipe, size)
    })
    plot$panels[[key]]$residue_recipe <- NULL
    if (is.null(alternative)) {
      spec$level_reason <- if (isTRUE(child$plot$ggchord_fusion_level_lock))
        "explicit_visual_scope" else "glyphs_do_not_fit"
    } else {
      plot$panels[[key]]$plot <- alternative
      spec$effective_level <- "residue"
      spec$level_reason <- "glyphs_fit"
      changed <- TRUE
    }
    plot$zooms[[id]] <- spec
  }
  list(plot = plot, changed = changed)
}
