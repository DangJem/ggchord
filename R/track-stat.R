ggchord_track_reference_index <- function(input, sequences, caller) {
  ggchord_require_columns(input, "seq_id", caller)
  ids <- as.character(input$seq_id)
  index <- match(ids, sequences$seq_id)
  bad <- is.na(index) | is.na(ids) | !nzchar(ids)
  if (any(bad)) ggchord_stop(caller, ": unknown reference accession in seq_id ",
    paste(head(unique(ids[bad]), 5L), collapse = ", "), ggchord_input_rows(bad),
    ". For a focused reference, use its window IDs.")
  index
}

# Evaluate user start stages against the source rows once, including on
# empty input. Pass the values to ggplot2 in columns so they travel with
# their rows through faceting. Stat and scale expressions keep their masks.
ggchord_track_start_aesthetics <- function(mapping, roles, source, data, caller) {
  native_mapping <- mapping
  integer_weight <- FALSE
  for (key in intersect(roles, names(mapping))) {
    start <- ggchord_start_mapping(mapping[[key]])
    if (is.null(start)) next
    value <- ggchord_eval_input_mapping(key, start, source, caller)
    if (!is.null(value) && !NROW(value) %in% c(1L, nrow(source)))
      ggchord_stop(caller, ": mapped ", key, " must be scalar or supply one value per input row")
    # Direct positional mappings to the standard coordinate columns keep
    # their numeric-label conversion. Other expressions see the source type.
    if ((is.character(value) || is.factor(value)) &&
        key %in% c("x", "xmin", "xmax", "xend") &&
        as_label(start) %in% c("pos", "start", "end"))
      value <- as.numeric(as.character(value))
    if (key == "weight") integer_weight <- is.integer(value)
    column <- paste0(".ggchord_start_", key)
    replacement <- NULL
    if (!is.null(value)) {
      data[[column]] <- if (!nrow(data)) head(value, 0L) else value
      replacement <- sym(column)
    }
    expr <- get_expr(mapping[[key]])
    if (is_call(expr, "stage")) {
      expr <- match.call(stage, expr)
      expr["start"] <- list(replacement)
      native_mapping[[key]] <- quo_set_expr(mapping[[key]], expr)
    } else native_mapping[[key]] <- new_quosure(replacement, emptyenv())
  }
  list(data = data, mapping = native_mapping, integer_weight = integer_weight)
}

ggchord_track_native_input <- function(layer, plot, sequences) {
  coverage <- identical(layer$ggchord_params$native_stat, "coverage")
  fallback <- ggchord_layer_fallback(layer, plot$ggchord$data)
  raw <- ggchord_layer_source(layer, fallback)
  tryCatch(ggchord_compute_track_input(layer, plot, raw, sequences, coverage),
    error = function(e) ggchord_abort(ggchord_layer_input_context(layer), parent = e, call = NULL))
}

# Only an unmodified computed column identifies the units of a height.
ggchord_coverage_measure <- function(height) {
  if (is.null(height)) return("coverage")
  measures <- c("coverage", "mean_depth")
  if (is_symbol(height)) {
    legacy <- paste0("..", measures, "..")
    key <- as_string(height)
    if (key %in% legacy) return(measures[match(key, legacy)])
    return(NULL)
  }
  column <- if (is_call(height, "stage")) match.call(stage, height)$after_stat else
    if (is_call(height, c("after_stat", "stat"), n = 1L)) height[[2L]]
  while (is_call(column, "(", n = 1L)) column <- column[[2L]]
  if (is_call(column, c("$", "[["), n = 2L) && identical(column[[2L]], quote(.data))) {
    if (is_call(column, "[[") && !is_string(column[[3L]])) return(NULL)
    key <- column[[3L]]
  } else {
    if (!is_symbol(column)) return(NULL)
    key <- column
  }
  if (is_symbol(key)) key <- as_string(key)
  if (is_string(key) && key %in% measures) key
}

ggchord_compute_track_input <- function(layer, plot, raw, sequences, coverage, grid_rows = NULL) {
  p <- layer$ggchord_params
  facet_keys <- ggchord_facet_vars(plot)
  if (!isTRUE(plot$coordinates$ggchord_coord) && !isTRUE(plot$coordinates$ggchord_grid) &&
      !isTRUE(plot$coordinates$ggchord_matrix))
    ggchord_stop("geom_track(): use a ggchord sequence-path, grid, or matrix coordinate")
  if (coverage && is.null(raw)) ggchord_stop("Coverage needs interval data or a plot feature table")
  ggchord_require_columns(raw, character(), "geom_track()")
  value_scale <- ggchord_track_y_scale(plot, p$track_id)
  value_transform <- if (!is.null(value_scale) && !isTRUE(p$interval))
    value_scale$get_transformation()
  transformed_height <- !is.null(value_transform) &&
    value_transform$name != "identity"
  if (is.function(value_scale$limits) &&
      (p$native_stat != "identity" || !ggchord_is_data_identity(p$native_position)))
    ggchord_stop("Track '", p$track_id, "' requires numeric limits for statistics or adjusted positions")
  if (transformed_height) {
    stacked <- identical(p$native_position, "stack") || inherits(p$native_position, "PositionStack")
    if (p$native_geom %in% c("bar", "col", "area") &&
        !is.finite(suppressWarnings(value_transform$transform(p$baseline))))
      ggchord_stop("Track '", p$track_id, "' has a baseline incompatible with its scale transform")
    if (stacked && value_transform$name != "reverse")
      ggchord_stop("Track '", p$track_id, "' cannot stack values on a nonlinear scale")
  }
  original_source <- raw
  facet_rows <- ggchord_facet_stat_input(raw, plot, layer)
  original_index <- if (is.null(facet_rows)) seq_len(nrow(raw)) else facet_rows$.ggchord_input_index
  raw <- raw[original_index, , drop = FALSE]
  if (!is.null(facet_rows)) raw$.ggchord_stat_panel <- as.integer(facet_rows$PANEL)
  source_data <- raw
  layer$ggchord_params$measure <- p$measure <- ggchord_measure_name(p$measure %||%
    attr(raw, "measure", exact = TRUE))
  row_units <- original_source[["value_unit"]]
  if (!is.null(row_units) && (!is.character(row_units) || !is.null(dim(row_units)) ||
      any(!is.na(row_units) & !nzchar(trimws(row_units)))))
    ggchord_stop("Track '", p$track_id, "': value_unit must contain nonempty strings or NA")
  units <- unique(c(row_units[!is.na(row_units)],
    ggchord_measure_name(attr(original_source, "value_unit", exact = TRUE) %||%
      attr(original_source, "unit", exact = TRUE))))
  if (length(units) > 1L)
    ggchord_stop("Track '", p$track_id, "' mixes incompatible value units")
  layer$ggchord_params$value_unit <- if (length(units)) units
  capture <- p$stage_capture
  caller <- if (coverage) "Coverage intervals" else "Track input"
  if (!isTRUE(plot$coordinates$ggchord_grid))
    ggchord_check_interval_domain(raw, ggchord_domain_types(sequences), caller)
  mapping <- p$native_mapping
  fixed <- p$fixed_aesthetics
  fixed <- fixed %||% character()
  if (isTRUE(p$native_inherit)) {
    inherited <- plot$mapping
    keep_roles <- if (isTRUE(plot$coordinates$ggchord_grid)) character() else
      c("seq_id", if (coverage) c("start", "end") else "pos")
    ignored <- setdiff(ggchord_source_roles, keep_roles)
    inherited[intersect(names(inherited), ignored)] <- NULL
    if (isTRUE(p$interval) && any(c("y", "ymin", "ymax") %in% names(inherited))) {
      warning("geom_track_interval(): ignored inherited y aesthetics", call. = FALSE)
      inherited[intersect(c("y", "ymin", "ymax"), names(inherited))] <- NULL
    }
    for (key in setdiff(names(inherited), c(names(mapping), fixed)))
      mapping[[key]] <- inherited[[key]]
  }
  mapping <- ggchord_apply_canonical_mapping(mapping, raw, "track_numeric", p)
  anchor_roles <- if (isTRUE(p$anchor_roles_needed))
    intersect(ggchord_anchor_identifier_roles, names(mapping))
  for (key in intersect(c("seq_id", "group", anchor_roles), names(mapping))) {
    if (ggchord_has_stage(mapping[[key]]))
      ggchord_stop("geom_track(): ", key, " must be available before the source statistic")
  }
  is_rect <- identical(p$native_geom, "rect")
  is_segment <- identical(p$native_geom, "segment")
  is_range_geom <- p$native_geom %in% c("ribbon", "linerange", "errorbar")
  if (!isTRUE(plot$coordinates$ggchord_grid)) {
    req_pos <- if (coverage) ggchord_slots$stat_coverage else
      if (is_rect) c("seq_id", "start", "end") else
      if (is_segment) c("seq_id", if ("pos" %in% names(mapping)) "pos" else "start") else
      c("seq_id", "pos")
    ggchord_required_mapping(mapping, req_pos, caller)
  }
  segment_interval_x <- FALSE
  if (!coverage && is_rect) {
    if (any(c("xmin", "xmax") %in% names(mapping)))
      ggchord_stop("geom_track_rect(): map start and end rather than xmin and xmax")
    mapping$xmin <- mapping$start
    mapping$xmax <- mapping$end
    mapping$start <- mapping$end <- NULL
  } else if (!coverage && is_segment) {
    if ("start" %in% names(mapping)) {
      if ("pos" %in% names(mapping) || "x" %in% names(mapping))
        ggchord_stop("geom_track_segment(): use either start/end or pos/xend")
      ggchord_required_mapping(mapping, "end", caller)
      mapping$x <- mapping$start
      mapping$xend <- mapping$end
      mapping$start <- mapping$end <- NULL
      segment_interval_x <- TRUE
    } else if ("pos" %in% names(mapping)) {
      if ("x" %in% names(mapping)) ggchord_stop("geom_track_segment(): map pos rather than x")
      mapping$x <- mapping$pos
      mapping$pos <- NULL
      if (!"xend" %in% names(mapping)) mapping$xend <- mapping$x
    }
    if ("y" %in% names(mapping) && !"yend" %in% names(mapping)) {
      mapping$yend <- mapping$y
    }
  } else if (!coverage && "pos" %in% names(mapping)) {
    if ("x" %in% names(mapping)) ggchord_stop("geom_track(): map pos rather than x")
    mapping$x <- mapping$pos
    mapping$pos <- NULL
  }
  layer$ggchord_params$segment_interval_x <- segment_interval_x
  native_roles <- setdiff(names(mapping), c("seq_id", "group", if (coverage) c("start", "end")))
  raw_orig <- raw
  reference_data <- raw
  if ("seq_id" %in% names(mapping)) {
    ids <- ggchord_eval_input_mapping("seq_id", mapping$seq_id, raw_orig, caller)
    if (!length(ids) %in% c(1L, nrow(raw)))
      ggchord_stop("geom_track(): mapped seq_id must be scalar or supply one accession per input row")
    reference_data$seq_id <- rep_len(ids, nrow(raw))
    if ("seq_id" %in% facet_keys && !identical(as.character(reference_data$seq_id), as.character(raw$seq_id)))
      ggchord_stop("Facet seq_id conflicts with the mapped reference. Copy the source facet to a sample column.")
    mapping$seq_id <- NULL
  }
  reference_index <- ggchord_track_reference_index(reference_data, sequences, caller)
  if (coverage) {
    height <- get_expr(mapping$y)
    known <- ggchord_coverage_measure(height)
    if (isTRUE(p$interval) && (!is.null(height) || "height" %in% c(names(mapping), names(p$native_params))))
      ggchord_stop("Coverage tiles fill the whole band; map fill to after_stat(coverage) or after_stat(mean_depth)")
    if (!is.null(known) && !is.null(p$measure) && !identical(known, p$measure))
      ggchord_stop("The mapped height represents ", known, "; the declared measure is ", p$measure)
    layer$ggchord_params$measure <- p$measure %||% known
    forbidden <- intersect(names(mapping), c("pos", "x", "xmin", "xmax", "ymin", "ymax", "width", "weight"))
    if (length(forbidden) || ("y" %in% names(mapping) &&
        (!is.null(ggchord_start_mapping(mapping$y)) || ggchord_has_stage(mapping$y, "after_scale"))))
      ggchord_stop("Coverage maps start and end; map y with after_stat() and set window size with binwidth")
    raw <- ggchord_coverage_input(raw, mapping, sequences, p$bounds, reference_index)
    raw$.track_reference <- reference_index
    mapping$start <- mapping$end <- NULL
    mapping$xmin <- quo(.coverage_start)
    mapping$xmax <- quo(.coverage_end)
  }
  if (!coverage && !is_rect) ggchord_required_mapping(mapping, "x", caller)
  if (!p$native_stat %in% c("coverage", "count", "bin", "density", "ecdf", "custom")) {
    if (is_range_geom || is_rect) {
      ggchord_required_mapping(mapping, c("ymin", "ymax"), caller)
    } else if (identical(p$native_geom, "text")) {
      ggchord_required_mapping(mapping, c("y", "label"), caller)
    } else {
      ggchord_required_mapping(mapping, "y", caller)
    }
  }
  if (p$native_stat == "count" && "y" %in% names(mapping) &&
      !is.null(ggchord_start_mapping(mapping$y))) ggchord_stop(
    "geom_track_bar(): count does not accept supplied heights; use geom_track_col() or explicit stat='identity'")
  layer$ggchord_params$value_label <- if (!is.null(mapping$y)) as_label(mapping$y) else
    if (!is.null(mapping$ymax)) as_label(mapping$ymax) else
    if (p$native_stat == "count") "count"
  late <- names(mapping)[vapply(mapping, ggchord_has_stage, logical(1), stages = "after_scale")]
  late_mapping <- mapping[late]
  for (key in late) {
    expr <- get_expr(mapping[[key]])
    if (is_call(expr, "stage")) {
      expr <- match.call(stage, expr)
      expr$after_scale <- NULL
      if (!is.null(expr$after_stat) || !is.null(expr$start)) {
        mapping[[key]] <- quo_set_expr(mapping[[key]], expr)
        next
      }
    }
    mapping[[key]] <- NULL
  }
  params <- p$native_params
  fixed_group <- params[["group"]]
  implicit_group <- !"group" %in% names(mapping) && is.null(fixed_group)
  if (!implicit_group) {
    source_group <- fixed_group %||% ggchord_eval_input_mapping("group", mapping$group, source_data, caller)
    if (!length(source_group) %in% c(1L, nrow(raw)))
      ggchord_stop("geom_track(): group must be scalar or supply one value per input row")
    if (anyNA(source_group)) ggchord_stop("geom_track(): group values must be non-missing")
    raw$.track_group <- rep_len(source_group, nrow(raw))
    mapping$group <- quo(.track_group)
    params$group <- NULL
  }
  if (!coverage && !is.null(raw[[".track_width"]]) && is.null(params$width) &&
      is.null(mapping$width) && p$native_geom %in% c("bar", "col", "tile")) {
    mapping$width <- quo(.track_width)
  }
  # Partition source statistics by accession and facet values in ONE native
  # layer. ggplot2 evaluates after_stat() after all panels have been combined.
  domain_keys <- c("seq_id", if (!is.null(facet_rows)) ".ggchord_stat_panel")
  if (!is.null(facet_rows)) reference_data$.ggchord_stat_panel <- raw$.ggchord_stat_panel
  domain_id <- do.call(interaction, c(unname(lapply(reference_data[domain_keys], function(x)
    match(x, unique(x)))), list(drop = TRUE, lex.order = TRUE)))
  raw$.track_domain <- as.integer(domain_id)
  input_domain <- raw$.track_domain
  # Layer source, not a displayed Grid subset or facet-expanded working table.
  # Built-in statistics retain their existing local membership convention.
  source_keys <- if (is.null(grid_rows)) original_index else grid_rows[original_index]
  raw$.track_input_index <- if (is.null(p$custom_stat)) seq_len(nrow(raw)) else source_keys
  domains <- reference_data[domain_keys]
  domains$.track_domain <- raw$.track_domain
  domains <- domains[!duplicated(domains$.track_domain), , drop = FALSE]
  stat <- p$custom_stat %||% p$native_stat
  if (!is.null(p$custom_stat) && any(c("source_row", "source_rows") %in% names(mapping)))
    ggchord_stop("Custom track statistics reserve source_row and source_rows for provenance")
  if (coverage) {
    # ggproto resolves its parent lazily; referring to 'stat' here would
    # make the interval variant its own parent. The tile's temporary centre
    # supplies no quantitative height to the full-band projection.
    stat <- if (isTRUE(p$interval)) {
      ggproto(NULL, StatGgchordCoverage, default_aes = ggplot2::aes(y = after_stat(0.5)))
    } else StatGgchordCoverage
    params$window_grid <- ggchord_coverage_grid(sequences, params$binwidth, params$windows,
      seq_len(nrow(sequences)))
    params$empty_domain <- ggchord_match_arg(params$empty_domain %||% "zero", c("zero", "na", "drop"))
    params$binwidth <- params$windows <- NULL
    mapping$.ggchord_reference <- quo(.track_reference)
  }
  source <- source_data
  start_aes <- ggchord_track_start_aesthetics(mapping, native_roles, source, raw, caller)
  if (!coverage) {
    cell <- ggchord_cell_width(reference_data$seq_id, sequences) == 1
    dom_lo <- ggchord_domain_start(reference_data$seq_id, sequences)
    dom_hi <- ggchord_domain_end(reference_data$seq_id, sequences)
    fields <- intersect(paste0(".ggchord_start_", c("x", "xmin", "xmax", "xend")),
      names(start_aes$data))
    for (field in fields) {
      values <- start_aes$data[[field]]
      if (!is.numeric(values) || !is.null(dim(values)) || any(is.infinite(values)))
        ggchord_stop("geom_track(): source positions must be finite numeric values or NA")
      if (any(cell & (values != floor(values) | abs(values) > 2^53 - 1), na.rm = TRUE))
        ggchord_stop("geom_track(): cell source positions must be exact integers")
      if (identical(p$bounds, "error") && any(values < dom_lo | values > dom_hi, na.rm = TRUE))
        ggchord_stop("geom_track(): source positions must be within their reference domain")
    }
  }
  if (transformed_height) {
    fields <- intersect(paste0(".ggchord_start_", value_scale$aesthetics), names(start_aes$data))
    for (field in fields) {
      values <- start_aes$data[[field]]
      if (!is.numeric(values) ||
          any(!is.finite(suppressWarnings(value_transform$transform(values[!is.na(values)])))))
        ggchord_stop("Track '", p$track_id, "' has values incompatible with its scale transform")
    }
  }
  if (!is.null(capture) && "mapped" %in% capture$requested) {
    mapped <- source
    mapped$seq_id <- reference_data$seq_id
    for (key in native_roles) {
      value <- start_aes$data[[paste0(".ggchord_start_", key)]]
      if (!is.null(value)) {
        mapped[[key]] <- value
        if (!coverage && identical(key, "x")) mapped[["pos"]] <- value
      }
    }
    if (coverage) {
      mapped$start <- raw$.coverage_start
      mapped$end <- raw$.coverage_end
    }
    mapped$source_row <- source_keys
    capture$mapped <- mapped
  }
  if (coverage && nrow(raw) && !is.null(raw$segments)) {
    seg_check <- data.frame(
      seq_id = as.character(reference_data$seq_id),
      start = raw$.coverage_start,
      end = raw$.coverage_end,
      stringsAsFactors = FALSE
    )
    seg_check$segments <- raw$segments
    ref_dom <- if ("domain_type" %in% names(sequences)) as.character(sequences$domain_type[reference_index]) else NULL
    if ("domain_type" %in% names(raw)) {
      seg_check$domain_type <- if (!is.null(ref_dom)) {
        ifelse(is.na(raw$domain_type), ref_dom, as.character(raw$domain_type))
      } else as.character(raw$domain_type)
    } else if (!is.null(ref_dom)) {
      seg_check$domain_type <- ref_dom
    }
    if ("strand" %in% names(raw)) seg_check$strand <- raw$strand
    ggchord_validate_feature_segments(seg_check, "stat_coverage()")
    segments <- lapply(seq_len(nrow(raw)), function(i) {
      parts <- raw$segments[[i]]
      if (is.null(parts) || !nrow(parts))
        return(list(start = raw$.coverage_start[i], end = raw$.coverage_end[i]))
      ggchord_require_columns(parts, c("start", "end"), "Coverage segments")
      if ("segment_type" %in% names(parts))
        parts <- parts[is.na(parts$segment_type) | parts$segment_type != "gap", , drop = FALSE]
      start <- pmax(parts$start, raw$.coverage_start[i]); end <- pmin(parts$end, raw$.coverage_end[i])
      keep <- start <= end
      list(start = start[keep], end = end[keep])
    })
    input <- rep.int(seq_len(nrow(raw)), lengths(lapply(segments, `[[`, "start")))
    start_aes$data <- start_aes$data[input, , drop = FALSE]
    start_aes$data$.coverage_start <- as.double(unlist(lapply(segments, `[[`, "start"), use.names = FALSE))
    start_aes$data$.coverage_end <- as.double(unlist(lapply(segments, `[[`, "end"), use.names = FALSE))
    present_domains <- if (is.data.frame(start_aes$data) && nrow(start_aes$data)) {
      unique(start_aes$data$.track_domain)
    } else integer()
    domains <- domains[domains$.track_domain %in% present_domains, , drop = FALSE]
  }
  if (coverage && implicit_group && !identical(params$empty_domain, "drop")) {
    reference_members <- ggchord_facet_stat_input(sequences, plot, layer)
    if (is.null(reference_members)) {
      missing <- data.frame(seq_id = sequences$seq_id)
    } else {
      missing <- data.frame(seq_id = sequences$seq_id[reference_members$.ggchord_input_index],
        .ggchord_stat_panel = as.integer(reference_members$PANEL))
    }
    missing <- missing[!duplicated(missing), , drop = FALSE]
    domain_key <- function(x) paste(x$seq_id, x$.ggchord_stat_panel %||% 1L, sep = "\r")
    missing <- missing[!domain_key(missing) %in% domain_key(domains), , drop = FALSE]
    if (nrow(missing)) {
      missing$.track_domain <- nrow(domains) + seq_len(nrow(missing))
      domains <- rbind(domains, missing)
      # An empty reference/panel contributes one series with no source group
      # or mapped input style. Its sentinel is outside every source window.
      empty <- start_aes$data[rep(NA_integer_, nrow(missing)), , drop = FALSE]
      empty$.track_domain <- missing$.track_domain
      empty$.track_reference <- match(missing$seq_id, sequences$seq_id)
      empty$.coverage_start <- empty$.coverage_end <- rep(0, nrow(missing))
      empty$.track_input_index <- rep(0L, nrow(missing))
      start_aes$data <- rbind(start_aes$data, empty)
    }
  }
  native_key <- NULL
  cov_fast <- coverage && p$native_geom %in% c("col", "area", "line", "point") &&
    is.null(p$custom_stat) && !transformed_height &&
    isTRUE(implicit_group) && identical(p$native_position, "identity") &&
    !any(c("y", "fill", "colour", "color", "alpha", "size", "linewidth", "linetype", "shape", "group") %in% names(mapping)) &&
    !any(c("y", "fill", "colour", "color", "alpha", "size", "linewidth", "linetype", "shape", "group") %in% names(params)) &&
    nrow(start_aes$data)
  if (cov_fast) {
    # Direct vectorized coverage fast path: bypasses constructing a temporary
    # N-panel ggplot() + facet_wrap() + ggplot_build() for every track.
    cov_d <- start_aes$data
    cov_d$xmin <- cov_d$.coverage_start
    cov_d$xmax <- cov_d$.coverage_end
    cov_d$.ggchord_source_index <- cov_d$.track_input_index
    cov_d$.ggchord_reference <- cov_d$.track_reference
    cov_split <- split(seq_len(nrow(cov_d)), cov_d$.track_domain)
    cov_parts <- vector("list", length(cov_split))
    dom_keys <- as.integer(names(cov_split))
    for (ki in seq_along(cov_split)) {
      rows_k <- cov_split[[ki]]
      sub_k <- cov_d[rows_k, , drop = FALSE]
      ref_k <- sub_k$.ggchord_reference[1L]
      res_k <- ggchord_coverage_windows(sub_k, params$window_grid[[ref_k]],
        empty_domain = params$empty_domain)
      if (!nrow(res_k)) next
      # Preserve default coverage aesthetic (y = coverage for area/line/bar, 0.5 for interval tile)
      res_k$y <- if (isTRUE(p$interval)) rep(0.5, nrow(res_k)) else res_k$coverage
      res_k$PANEL <- rep.int(dom_keys[ki], nrow(res_k))
      res_k$group <- rep.int(1L, nrow(res_k))
      # Preserve constant/mapped visual columns if unique per domain
      for (vc in intersect(c("fill", "colour", "alpha", "size", "linewidth", "linetype", "shape"), names(sub_k))) {
        vvals <- sub_k[[vc]]
        if (length(vvals) && !all(is.na(vvals)) && length(unique(vvals[!is.na(vvals)])) == 1L) {
          res_k[[vc]] <- rep(vvals[!is.na(vvals)][1L], nrow(res_k))
        }
      }
      cov_parts[[ki]] <- res_k
    }
    computed <- ggchord_rbind_fill(cov_parts)
    if (is.null(computed)) computed <- data.frame()
    if (nrow(computed)) {
      at <- match(computed$PANEL, domains$.track_domain)
      computed$seq_id <- domains$seq_id[at]
      computed$PANEL <- NULL
      computed$pos <- computed$x %||% ((computed$xmin + computed$xmax) / 2)
      computed$track_value <- computed$y
      w_cov <- if ("cell_width" %in% names(computed)) computed$cell_width else
        ggchord_cell_width(computed$seq_id, sequences)
      computed$start <- computed$window_start - if (isTRUE(p$interval)) 0 else w_cov
      computed$end <- computed$window_end
      computed$width <- computed$denominator
      if (identical(p$native_geom, "col") || identical(p$native_geom, "area")) {
        computed$ymin <- rep(0, nrow(computed))
        computed$ymax <- computed$track_value
      }
      computed$track_ymin <- if (p$baseline != 0 && identical(p$native_geom, "area")) rep(p$baseline, nrow(computed)) else if (p$baseline != 0) pmin(p$baseline, computed$track_value) else (computed$ymin %||% computed$track_value)
      computed$track_ymax <- if (p$baseline != 0 && identical(p$native_geom, "area")) computed$track_value else if (p$baseline != 0) pmax(p$baseline, computed$track_value) else (computed$ymax %||% computed$track_value)
      members <- lapply(computed$.ggchord_group_rows, function(rows) {
        if (is.null(rows)) return(NULL)
        original_index[as.integer(rows)]
      })
      computed$source_rows <- I(members)
      computed$source_members <- I(members)
      computed$.ggchord_group_rows <- NULL
    }
    native_key <- switch(p$native_geom,
      col = ggplot2::GeomCol$draw_key, area = ggplot2::GeomArea$draw_key,
      line = ggplot2::GeomLine$draw_key, point = ggplot2::GeomPoint$draw_key)
    output <- computed
  } else if (nrow(start_aes$data)) {
    # Identity scales retain source aesthetic values; final role scales train
    # only after projection. No device geometry enters these statistics.
    native_mapping <- start_aes$mapping
    identifiers <- intersect(ggchord_anchor_identifier_roles, names(native_mapping))
    native_mapping[identifiers] <- NULL
    # Handle named per-domain bins vector for stat = "bin" cleanly
    domain_bins_col <- FALSE
    if (identical(p$native_stat, "bin") && !is.null(params$bins) && !is.null(names(params$bins))) {
      unknown_bins <- setdiff(names(params$bins), sequences$seq_id)
      if (length(unknown_bins))
        ggchord_stop("geom_track(stat='bin'): unknown seq_id in named bins: ", paste(unknown_bins, collapse = ", "))
      dom_seq_ids <- domains$seq_id[match(start_aes$data$.track_domain, domains$.track_domain)]
      missing_bins <- setdiff(unique(dom_seq_ids), names(params$bins))
      if (length(missing_bins))
        ggchord_stop("geom_track(stat='bin'): named bins must cover every displayed seq_id (missing: ",
          paste(missing_bins, collapse = ", "), ")")
      start_aes$data$.ggchord_bin_n <- as.integer(unname(params$bins[dom_seq_ids]))
      params$bins <- as.integer(unname(params$bins[1L]))
      domain_bins_col <- TRUE
    }
    native <- do.call(getExportedValue("ggplot2", paste0("geom_", p$native_geom)),
      c(list(mapping = native_mapping, data = start_aes$data, stat = stat,
        position = p$native_position, inherit.aes = FALSE), params))
    # Identifiers are source roles of ggchord, rather than visual channels
    # of the temporary native geom. Retain their values through the Stat.
    for (key in identifiers) native$mapping[[key]] <- start_aes$mapping[[key]]
    if (domain_bins_col) native$mapping$.ggchord_bin_n <- quo(.ggchord_bin_n)
    native_key <- native$geom$draw_key
    if (p$native_stat != "identity") {
      # Preserve Stat coordinates before a data Position moves the display
      # centre/edges. Source membership must not follow a dodge displacement.
      source_geom <- native$geom
      native$geom <- ggproto(NULL,source_geom)
      native$geom$default_aes$.ggchord_stat_x <- NA_real_
      native$mapping$.ggchord_stat_x <- aes(value = after_stat(x))$value
    }
    lineage_key <- if (is.null(p$custom_stat)) ".ggchord_source_index" else "source_row"
    native$mapping[[lineage_key]] <- quo(.track_input_index)
    source_stat <- native$stat
    extra_req <- c(lineage_key, if (domain_bins_col) ".ggchord_bin_n")
    native$stat <- ggproto(NULL, source_stat,
      required_aes = unique(c(source_stat$required_aes, extra_req)),
      dropped_aes = unique(c(source_stat$dropped_aes, extra_req)))
    if (p$native_stat == "bin") native$stat <- ggchord_track_bin_stat(native$stat)
    if (p$native_stat %in% c("smooth", "density", "ecdf"))
      native$stat <- ggchord_track_group_stat(native$stat)
    if (p$native_stat %in% c("count", "summary"))
      native$stat <- ggchord_track_x_stat(native$stat)
    failures <- capture %||% new.env(parent = emptyenv())
    native <- ggchord_track_source_layer(native, failures, implicit_group)
    # Preserve source types through the temporary ggplot build. Only the
    # final plot trains these data-driven visual scales.
    visual <- ggplot2::scale_discrete_identity(
      aesthetics = c("fill", "colour", "linetype", "shape"))
    visual$map <- identity
    # This temporary Stat plot must not become the default for ggsave().
    previous_plot <- last_plot()
    on.exit(set_last_plot(previous_plot), add = TRUE)
    q <- ggplot() + native + visual +
      ggplot2::scale_continuous_identity(
        aesthetics = c("alpha", "size", "linewidth", "stroke", ".ggchord_stat_x"))
    if (!is.null(value_transform)) {
      # Preserve native transform and OOB order in the source build.
      native_y <- value_scale$clone()
      native_y$guide <- "none"
      # Function limits use the jointly trained domain during projection.
      if (is.function(native_y$limits)) native_y$limits <- NULL
      q <- q + native_y
    }
    if (nrow(domains) > 1L)
      q <- q + ggplot2::facet_wrap(ggplot2::vars(.track_domain), scales = "free")
    built <- ggplot_build(q)
    if (is.null(capture) && length(failures$statistic_errors))
      ggchord_stop("Statistic failed: ", paste(failures$statistic_errors, collapse = "\n"))
    computed <- built$data[[1L]]
    if (transformed_height) for (field in intersect(c("y", "ymin", "ymax", "yend"), names(computed)))
      computed[[field]] <- value_transform$inverse(computed[[field]])
    panel <- built$layout$layout
    domain <- if (nrow(domains) > 1L) panel$.track_domain[match(computed$PANEL, panel$PANEL)] else
      rep(domains$.track_domain[1L], nrow(computed))
    at <- match(domain, domains$.track_domain)
    computed$seq_id <- domains$seq_id[at]
    computed$PANEL <- NULL
    computed$pos <- computed$x %||% ((computed$xmin + computed$xmax) / 2)
    computed$track_value <- computed$y %||% computed$ymax %||% computed$ymin
    computed$start <- computed$xmin %||% computed$pos
    computed$end <- computed$xmax %||% computed$xend %||% computed$pos
    if (identical(p$native_geom, "errorbar") && nrow(computed) &&
        !"width" %in% c(names(params), names(mapping))) {
      # ggplot2::GeomErrorbar defaults width to resolution(x) * 0.9, which can
      # span a large fraction of a sequence for sparse points and exceed [0, L].
      seq_len <- unname(sequences$length[match(computed$seq_id, sequences$seq_id)])
      center <- ggchord_project_pos(computed$pos, computed$seq_id, sequences,
        p$location_type %||% "center")
      raw_half <- (computed$end - computed$start) / 2
      cap_half <- 0.01 * seq_len
      half_w <- pmax(0, pmin(raw_half, cap_half,
        center, seq_len - center))
      cap_center <- ggchord_inverse_pos(center, computed$seq_id, sequences, "center")
      computed$start <- cap_center - half_w
      computed$end <- cap_center + half_w
    }
    computed$track_ymin <- computed$ymin %||% if (!is.null(computed$yend)) pmin(computed$track_value, computed$yend, na.rm = TRUE) else computed$track_value
    computed$track_ymax <- computed$ymax %||% if (!is.null(computed$yend)) pmax(computed$track_value, computed$yend, na.rm = TRUE) else computed$track_value
    if (p$baseline != 0) {
      if (identical(p$native_geom, "area")) {
        computed$track_ymin <- rep(p$baseline, nrow(computed))
        computed$track_ymax <- computed$track_value
      } else {
        computed$track_ymin <- pmin(p$baseline, computed$track_value)
        computed$track_ymax <- pmax(p$baseline, computed$track_value)
      }
    }
    # Positions move display coordinates; memberships index the full layer input.
    members <- switch(p$native_stat,
      identity = as.list(computed$.ggchord_source_index),
      bin = computed$.ggchord_bin_rows,
      custom = ggchord_track_custom_members(computed$source_rows, domain, input_domain, source_keys),
      computed$.ggchord_group_rows)
    members <- lapply(members, function(rows) {
      if (is.null(rows)) return(NULL)
      original_index[as.integer(rows)]
    })
    computed$source_rows <- I(members)
    if (coverage) computed$source_members <- I(members)
    if (!is.null(p$custom_stat)) {
      computed$source_row <- NULL
      computed$source_status <- ifelse(vapply(members, is.null, logical(1)), "unknown", "reported")
    }
    if (coverage && nrow(computed)) {
      w_cov <- if ("cell_width" %in% names(computed)) computed$cell_width else
        ggchord_cell_width(computed$seq_id, sequences)
      computed$start <- computed$window_start - if (isTRUE(p$interval)) 0 else w_cov
      computed$end <- computed$window_end
      computed$width <- computed$denominator
    }
    if (p$native_stat %in% c("count", "summary", "coverage")) computed$.ggchord_source_index <- NULL
    computed$.ggchord_bin_rows <- NULL
    computed$.ggchord_group_rows <- NULL
    output <- computed
  } else output <- NULL
  if (is.null(output) || !nrow(output)) {
    if (is.null(output)) output <- domains[FALSE, "seq_id", drop = FALSE]
    # ggplot2 skips a Stat with no input. Supply its documented variables
    # without invoking an estimator or guessing extension-specific columns.
    numeric_fields <- switch(p$native_stat,
      count = c("x", "y", "count", "prop", "width"),
      bin = c("x", "y", "xmin", "xmax", "width", "count", "density", "ncount", "ndensity"),
      density = c("x", "y", "density", "scaled", "ndensity", "count", "wdensity"),
      ecdf = c("x", "y", "ecdf"),
      smooth = c("x", "y", if (!identical(params$se, FALSE)) c("ymin", "ymax", "se")),
      summary = c("x", "y", if (is.null(params$fun.data)) c("ymin", "ymax")),
      identity = intersect(names(mapping), c("x", "y", "xmin", "xmax", "ymin", "ymax", "xend", "yend")),
      coverage = c("x", "y", "xmin", "xmax"))
    if (p$native_stat == "count" && !"count" %in% names(output) && start_aes$integer_weight)
      output$count <- integer()
    for (key in setdiff(numeric_fields, names(output))) output[[key]] <- numeric()
    if (p$native_stat == "density" && !"n" %in% names(output)) output$n <- integer()
    output$pos <- output$start <- output$end <- numeric()
    output$track_value <- output$track_ymin <- output$track_ymax <- numeric()
    output$group <- integer()
    if (coverage) {
      grid <- params$window_grid[[1L]][FALSE, , drop = FALSE]
      for (key in names(grid)) output[[key]] <- grid[[key]]
      output$width <- output$covered <- output$depth_sum <- numeric()
      output$coverage <- output$mean_depth <- numeric()
      output$n_interval <- integer()
      output$domain_status <- character()
    }
    output$source_rows <- I(list())
    if (!is.null(p$custom_stat)) output$source_status <- character()
    # A scope targets the declared mapping even if no rows survive. Do not
    # evaluate it again or train an artificial value on the empty layer.
    layer$ggchord_params$empty_track_mapping <- mapping
    mapping <- late_mapping <- aes()
  }
  if (!is.null(facet_rows)) {
    panel <- if (nrow(output)) domains$.ggchord_stat_panel[at] else integer()
    output$.ggchord_stat_panel <- panel
    panels <- plot$ggchord$source_facet_setup$panels
    for (key in setdiff(facet_keys, "seq_id")) output[[key]] <- panels[[key]][panel]
  }
  if (!is.null(capture) && "statistic" %in% capture$requested) {
    statistic <- output
    # Coverage positions here are closed source windows. The preceding
    # boundary retained by the renderer belongs only to the displayed bar.
    if (coverage) statistic$start <- statistic$window_start
    capture$statistic <- statistic
  }
  visual <- aes()
  for (key in intersect(c("fill", "colour", "alpha", "linewidth", "linetype", "size", "shape", "label", "angle", "hjust", "vjust", "family", "fontface", "lineheight", "stroke"), names(mapping))) {
    column <- paste0(".track_", key)
    output[[column]] <- output[[key]]
    target <- key
    source_expr <- get_expr(ggchord_start_mapping(mapping[[key]]))
    visual[[target]] <- if (is_call(source_expr, "I"))
      new_quosure(call("I", sym(column)), baseenv()) else new_quosure(sym(column), emptyenv())
  }
  for (key in names(late_mapping)) {
    target <- key
    q <- ggchord_track_stage_mapping(late_mapping[key], p$track_id)[[key]]
    expr <- get_expr(q)
    if (is_call(expr, "stage")) {
      expr$after_stat <- NULL
      expr$start <- if (key %in% names(mapping)) sym(paste0(".track_", key)) else NULL
      q <- quo_set_expr(q, expr)
    }
    visual[[target]] <- q
  }
  # Fixed styles have already been interpreted by the native geom.
  for (key in intersect(c("fill", "colour", "alpha", "linewidth", "linetype", "size", "shape", "angle", "hjust", "vjust", "family", "fontface", "lineheight", "stroke"), names(params))) {
    target <- key
    layer$aes_params[[target]] <- params[[key]]
  }
  layer$ggchord_input_mapping <- visual
  mapping_label <- function(q) {
    expr <- get_expr(q)
    if (is_call(expr, "stage")) {
      stages <- match.call(stage, expr)
      expr <- stages$after_stat %||% stages$start
    } else if (is_call(expr, c("after_stat", "stat"))) expr <- expr[[2L]]
    as_label(expr)
  }
  layer$ggchord_params$track_mapping_labels <- setNames(
    vapply(mapping, mapping_label, character(1)),
    names(mapping))
  layer$ggchord_input_data <- output
  layer$ggchord_params$track_kind <- if (coverage && isTRUE(p$interval)) "tile" else
    if (p$native_geom %in% c("bar", "col")) "bar" else "line"
  layer$ggchord_params$source_edges <- TRUE
  layer$ggchord_params$track_sources <- original_source
  if (length(anchor_roles))
    layer$ggchord_params$resolved_anchor_roles <- intersect(anchor_roles, names(output))
  layer$ggchord_params$native_prepared <- TRUE
  drawing <- c("arrow", "arrow.fill", "lineend", "linejoin", "linemitre", "parse", "check_overlap", "rule")
  layer$geom_params$native_draw_params <- params[intersect(names(params), drawing)]
  layer$geom_params$native_key <- native_key
  layer$geom_params$track_kind <- p$native_geom
  layer
}

# Inspect the native mapping result before scales and statistics. Catch Stat
# errors at their source, including failures ggplot2 turns into panel warnings.
ggchord_track_source_layer <- function(layer, capture, implicit_group) {
  record <- function(error) {
    capture$statistic_errors <- union(capture$statistic_errors, conditionMessage(error))
  }
  panel_error <- NULL
  stat <- layer$stat
  layer$stat <- ggproto(NULL, stat,
    parameters = function(extra = FALSE) stat$parameters(extra),
    compute_panel = function(self, data, scales, ...) {
      panel_error <<- NULL
      withCallingHandlers(ggproto_parent(stat, self)$compute_panel(data, scales, ...),
        error = function(e) panel_error <<- e)
    })
  # ggplot2 attaches the escaping panel error as its warning's parent. An
  # extension may instead recover in compute_layer() and return valid data.
  ggproto(NULL, layer,
    compute_aesthetics = function(self, data, plot) {
      mapped <- ggproto_parent(layer, self)$compute_aesthetics(data, plot)
      if (implicit_group) {
        styles <- mapped[intersect(c("fill", "colour", "linetype", "shape"), names(mapped))]
        discrete <- Filter(function(value) !is.numeric(value), styles)
        # Missing style values form an implicit group. Leave the aesthetic
        # itself untouched so the final scale controls its missing category.
        codes <- lapply(discrete, function(value) as.integer(addNA(value, ifany = TRUE)))
        mapped$group <- if (length(codes)) as.integer(do.call(interaction,
          c(unname(codes), list(drop = TRUE, lex.order = TRUE)))) else rep(1L, nrow(mapped))
      }
      mapped
    },
    compute_statistic = function(self, data, layout) {
      tryCatch(withCallingHandlers(
        ggproto_parent(layer, self)$compute_statistic(data, layout),
        warning = function(w) {
          if (!is.null(panel_error) && identical(w$parent, panel_error)) record(panel_error)
        }),
        error = function(e) {
          record(e)
          data.frame()
        })
    })
}

ggchord_track_custom_members <- function(members, domain, input_domain,
    source_keys = seq_along(input_domain)) {
  if (is.null(members)) return(vector("list", length(domain)))
  if (!is.list(members) || length(members) != length(domain))
    ggchord_stop("Custom track Stat source_rows must be a list with one entry per output row")
  invalid <- function(i) ggchord_stop("Custom track Stat reported invalid source_rows at output row ", i,
    "; use the source_row indices supplied for this reference and facet")
  counts <- lengths(members)
  for (i in seq_along(members)) {
    rows <- members[[i]]
    if (is.null(rows)) next
    if (!is.numeric(rows) || !is.null(dim(rows)) || any(!is.finite(rows) |
        rows != floor(rows) | rows < 1 | rows > .Machine$integer.max) || anyDuplicated(rows))
      invalid(i)
  }
  if (!any(counts)) return(lapply(members, function(rows)
    if (!is.null(rows)) integer()))

  # A row may participate in multiple facets. Both key components are integer
  # IDs; use one exact composite lookup over the full, flattened membership.
  input_keys <- paste(input_domain, source_keys, sep = ":")
  if (anyDuplicated(input_keys))
    ggchord_stop("Custom track Stat requires unambiguous source rows within each reference and facet")
  owner <- rep.int(seq_along(members), counts)
  keys <- as.integer(unlist(members, use.names = FALSE))
  local <- match(paste(domain[owner], keys, sep = ":"), input_keys, nomatch = 0L)
  bad <- which(local == 0L)
  if (length(bad)) invalid(owner[bad[1L]])

  offsets <- cumsum(as.double(counts)) - counts
  lapply(seq_along(members), function(i) {
    if (!is.null(members[[i]])) local[offsets[i] + seq_len(counts[i])]
  })
}

# Count and summary aggregate the eligible rows at a particular x and group.
# Capture native input after Stat's missing-value policy, before dodge or nudge.
ggchord_track_x_stat <- function(stat) {
  ggproto(NULL, stat,
    dropped_aes = unique(c(stat$dropped_aes, ".ggchord_source_index")),
    parameters = function(self, extra = FALSE) stat$parameters(extra = extra),
    compute_panel = function(data, scales, ...) {
      inputs <- data
      inputs$.ggchord_source_index <- NULL
      out <- stat$compute_panel(inputs, scales, ...)
      positions <- unique(data$x)
      key <- function(group, x) paste(group, match(x, positions), sep = "/")
      # Native weighted counts ignore missing weights inside rowsum().
      if (inherits(stat, "StatCount") && !is.null(data$weight))
        data <- data[!is.na(data$weight), , drop = FALSE]
      members <- split(data$.ggchord_source_index, key(data$group, data$x))
      out$.ggchord_group_rows <- I(unname(members[key(out$group, out$x)]))
      out
    })
}

ggchord_track_group_stat <- function(stat) {
  # Preserve native parameter discovery while wrapping the actual eligible
  # compute_group input, after native missing-value removal and before Position.
  # Model/density estimates depend on this group, not just the output x value.
  ggproto(NULL, stat,
    dropped_aes = unique(c(stat$dropped_aes, ".ggchord_source_index")),
    parameters = function(self, extra = FALSE) stat$parameters(extra = extra),
    compute_group = function(data, scales, ...) {
      result <- stat$compute_group(data, scales, ...)
      result$.ggchord_group_rows <- I(rep(list(data$.ggchord_source_index), nrow(result)))
      result
    })
}

ggchord_track_bin_stat <- function(stat) {
  # Keep the dependency on native bin internals in this adapter. Their fuzzy
  # edges/outer inclusion must be shared with StatBin, not approximated here.
  # Verified against ggplot2 >= 4.0.0's R/bin.R and R/stat-bin.R:
  # https://github.com/tidyverse/ggplot2/tree/v4.0.0/R
  compute_bins <- ggchord_ggplot2_private("compute_bins")
  bin_cut <- ggchord_ggplot2_private("bin_cut")
  ggproto(NULL, stat,
    dropped_aes = unique(c(stat$dropped_aes, ".ggchord_source_index", ".ggchord_bin_n")),
    compute_group = function(data, scales, binwidth = NULL, bins = NULL,
        center = NULL, boundary = NULL, closed = c("right", "left"),
        pad = FALSE, breaks = NULL, flipped_aes = FALSE, drop = "none") {
      local_bins <- if (!is.null(data$.ggchord_bin_n) && length(data$.ggchord_bin_n)) {
        as.integer(data$.ggchord_bin_n[1L])
      } else bins
      local_boundary <- boundary
      # When binning purely by count (`bins`) without explicit boundary/center/breaks/binwidth,
      # partition the observed data range [min(x), max(x)] cleanly into exact `bins` intervals
      # anchored at min(x) (avoiding half-bin overhang past reference bounds). Full reference-domain
      # binning uses explicit `breaks` or `binwidth` + `boundary`.
      x_fin <- data$x[is.finite(data$x)]
      if (is.null(breaks) && is.null(binwidth) && is.null(local_boundary) &&
          is.null(center) && !is.null(local_bins) && length(unique(x_fin)) > 1L) {
        local_boundary <- min(x_fin)
      }
      resolved <- compute_bins(data$x, scales$x, breaks = breaks,
        binwidth = binwidth, bins = local_bins, center = center, boundary = local_boundary,
        closed = closed)
      membership <- as.integer(bin_cut(data$x, resolved))
      # Resolve user callbacks only once. Track's native x scale is identity.
      result <- stat$compute_group(data, scales, breaks = resolved$breaks,
        closed = closed, pad = pad, flipped_aes = flipped_aes, drop = drop)
      centers <- (head(resolved$breaks, -1L) + tail(resolved$breaks, -1L)) / 2
      at <- match(result$x, centers)
      result$.ggchord_bin_rows <- I(lapply(at, function(i) {
        if (is.na(i)) integer() else data$.ggchord_source_index[which(membership == i)]
      }))
      result
    })
}
