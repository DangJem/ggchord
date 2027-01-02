# R partially matches named arguments before the function sees its dots.
# Inspect the original call without evaluating mappings or data callbacks.
ggchord_check_argument_names <- function(call, fn, forwarded = NULL, dots = character()) {
  # A dots-only signature expands a caller's ... without matching or forcing it.
  supplied <- names(match.call(function(...) NULL, call, envir = parent.frame(2L))[-1L])
  formal <- setdiff(c(names(formals(fn)), if (!is.null(forwarded)) names(formals(forwarded))), "...")
  unknown <- setdiff(supplied[nzchar(supplied)], c(formal, dots))
  for (key in unknown) {
    matches <- formal[startsWith(formal, key)]
    if (length(matches)) ggchord_stop("Spell out argument '", key,
      "'. Matching names: ", paste(matches, collapse = ", "))
  }
}

# Validate the names before a discarded parameter can become a silent no-op.
ggchord_check_param_names <- function(dots, allowed, caller) {
  if (!length(dots)) return(invisible(NULL))
  keys <- names(dots)
  if (is.null(keys) || any(!nzchar(keys)))
    ggchord_stop(caller, " needs named parameters in `...`")
  canonical <- ggplot2::standardise_aes_names(keys)
  if (anyDuplicated(canonical))
    ggchord_stop(caller, " received duplicate parameter '", keys[anyDuplicated(canonical)], "'")
  bad <- which(!canonical %in% allowed)
  if (length(bad)) {
    hints <- vapply(keys[bad], function(key) {
      distance <- utils::adist(key, allowed)
      closest <- which(distance == min(distance))
      if (length(closest) == 1L && distance[closest] <= 2L)
        paste0("'", key, "' (did you mean '", allowed[closest], "'?)")
      else paste0("'", key, "'")
    }, character(1))
    ggchord_stop(caller, " received unknown parameter(s): ", paste(hints, collapse = ", "))
  }
  invisible(NULL)
}

ggchord_check_geom_params <- function(dots, geom, caller, position = "identity",
    stat = ggplot2::StatIdentity, extra = character()) {
  if (!length(dots)) return(invisible(NULL))
  if (identical(position, "identity")) position <- ggplot2::PositionIdentity
  if (!inherits(geom, "Geom") || !inherits(stat, "Stat") || !inherits(position, "Position")) {
    # Let ggplot2 resolve named extensions before asking what they consume.
    receiver <- layer(geom = geom, stat = stat, position = position)
    geom <- receiver$geom
    stat <- receiver$stat
    position <- receiver$position
  }
  geom_names <- union(geom$aesthetics(), geom$parameters(TRUE))
  stat_names <- stat$parameters(TRUE)
  allowed <- unique(c(geom_names, stat_names, position$aesthetics(),
    if (isTRUE(geom$rename_size)) "size", "layout", "key_glyph", "name", extra))
  ggchord_check_param_names(dots, allowed, caller)
  shared <- intersect(ggplot2::standardise_aes_names(names(dots)), intersect(geom_names, stat_names))
  if (length(shared) && !identical(stat, StatGgchordCoverage) &&
      !identical(stat, get0(class(stat)[1L], asNamespace("ggplot2"), inherits = FALSE))) {
    ggchord_stop(caller, ": ambiguous parameter '", shared[1L], "' is accepted by both ",
      class(stat)[1L], " (Stat) and ", class(geom)[1L], " (Geom). ",
      "Give the Stat parameter a distinct name.")
  }
  invisible(geom$aesthetics())
}

#' Capture user data and mappings separately from the computed placeholder
#' @noRd
ggchord_capture_layer_input <- function(lyr, data, mapping, roles) {
  # Input grouping belongs to source statistics, never to projected vertices.
  if ("group" %in% names(lyr$mapping) || !is.null(lyr$ggchord_params$source_stat))
    roles <- union(roles, "group")
  if (ggchord_local_position(lyr$position) && is.null(lyr$ggchord_params$feature_position))
    ggchord_stop("Layer '", lyr$ggchord_type, "' cannot use a feature position")
  slots <- switch(lyr$ggchord_type,
    link = ggchord_slots$geom_link_line, ribbon = ggchord_slots$geom_link_ribbon,
    alignment = if (lyr$ggchord_params$dotplot_mark == "point")
      ggchord_slots$geom_dotplot_point else if (identical(lyr$ggchord_params$dotplot_mark, "rect"))
      ggchord_slots$geom_dotplot_rect else ggchord_slots$geom_dotplot_segment,
    domain_label = "label", seq_break = "seq_id", character())
  mapping <- ggchord_local_mapping(mapping, slots, lyr$ggchord_type,
    axes = lyr$ggchord_type %in% c("track", "seq_scale"))
  defaults <- lyr$ggchord_params$style_defaults
  fixed <- setdiff(names(lyr$aes_params), names(defaults)[defaults])
  ggchord_fixed_conflict(mapping, fixed, lyr$ggchord_type)
  if (!is.null(lyr$ggchord_type) && is.null(lyr$ggchord_params$native_geom) &&
      is.null(lyr$ggchord_params$custom_stat) &&
      identical(class(lyr$stat)[1L], "StatIdentity") && length(mapping)) {
    known_aes <- unique(c(
      roles, lyr$geom$aesthetics(), lyr$geom$optional_aes, lyr$position$aesthetics(),
      ggchord_position_controls, "group", "weight", "label", "panel", "key", "order",
      "colour", "color", "fill", "alpha", "linetype", "linewidth", "size", "shape",
      "angle", "hjust", "vjust", "family", "fontface", "lineheight", "stroke",
      "feature_fill", "feature_colour", "feature_color", "feature_linetype",
      "feature_linewidth", "feature_alpha", "feature_shape",
      "ribbon_fill", "ribbon_colour", "ribbon_color", "ribbon_linetype",
      "ribbon_linewidth", "ribbon_alpha",
      "link_colour", "link_color", "link_linetype", "link_linewidth", "link_alpha",
      "seq_colour", "seq_color", "seq_fill", "seq_linetype", "seq_linewidth", "seq_alpha"
    ))
    unknown_aes <- setdiff(names(mapping), known_aes)
    if (length(unknown_aes)) {
      warning("ggchord layer (", lyr$ggchord_type,
        "): ignoring unknown aesthetic(s): ", paste(unknown_aes, collapse = ", "),
        call. = FALSE)
    }
  }
  if (rlang::is_formula(data)) data <- rlang::as_function(data)
  lyr$ggchord_input_data <- data
  lyr$ggchord_input_mapping <- mapping
  lyr$ggchord_role_aes <- roles
  lyr
}

# Capture the first source result on the render-owned layer. Input projection
# and display-instance expansion still run in their respective contexts.
ggchord_render_data_once <- function(callback) {
  force(callback)
  resolved <- FALSE
  value <- NULL
  failure <- NULL
  reader <- function(input) {
    if (!resolved) {
      value <<- tryCatch(callback(input), error = function(error) {
        failure <<- error
        NULL
      })
      resolved <<- TRUE
    }
    if (!is.null(failure)) ggchord_rethrow(failure)
    value
  }
  attr(reader, "ggchord_render_source") <- TRUE
  reader
}

ggchord_native_render_input <- function(layer) {
  copy <- ggproto(NULL, layer)
  # Snapshot the subclass's result lazily, not just its data function. Facet
  # selection, repeated physical fits and stage export must see the same rows.
  read <- ggchord_render_data_once(copy$layer_data)
  copy$layer_data <- function(plot_data) read(plot_data)
  copy$ggchord_native_input_cached <- TRUE
  copy
}

ggchord_render_inputs <- function(plot) {
  # Check explicit dependencies before invoking any data provider.
  ggchord_build_plan(plot$layers)
  plot <- ggchord_resolve_reference(plot)
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (identical(layer$ggchord_type, "annotation"))
      plot$layers[[i]] <- ggchord_materialize_annotation(layer, plot)
  }
  plot <- ggchord_materialize_labels(plot)
  ggchord_cache_render_inputs(ggchord_configure_layout(plot), prepare_residues = TRUE)
}

ggchord_cache_render_inputs <- function(plot, prepare_residues = FALSE) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (identical(layer$ggchord_character_space, "backbone") && !isTRUE(layer$ggchord_backbone_residue)) {
      # Stage capture first visits a plot before its references and windows
      # are resolved. Materialize letters only once those inputs are ready.
      if (!prepare_residues) next
      layer <- ggchord_backbone_residues(layer, plot)
      plot$layers[[i]] <- layer
    }
    if (is.null(layer$ggchord_type)) {
      if (!isTRUE(layer$ggchord_native_input_cached))
        plot$layers[[i]] <- ggchord_native_render_input(layer)
      next
    }
    reader <- layer$ggchord_input_data
    cache_reader <- is.function(reader) && is.null(layer$ggchord_params$render_source_reader)
    # This source plot survives device refinement, unlike the geometry copies.
    cache_stat <- !is.null(layer$ggchord_params$source_stat) &&
      is.null(layer$ggchord_params$source_stat_cache)
    cache_link <- !is.null(layer$ggchord_params$link_stat) &&
      is.null(layer$ggchord_params$link_stat_cache)
    cache_roles <- is.null(layer$ggchord_params$role_map_cache)
    cache_visual <- is.null(layer$ggchord_params$visual_start_cache)
    if (!cache_reader && !cache_stat && !cache_link && !cache_roles && !cache_visual) next
    copy <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
    if (cache_reader) {
      once <- ggchord_render_data_once(reader)
      copy$ggchord_params$render_source_reader <- once
      copy$ggchord_input_data <- once
    }
    if (cache_stat) copy$ggchord_params$source_stat_cache <- new.env(parent = emptyenv())
    if (cache_link) copy$ggchord_params$link_stat_cache <- new.env(parent = emptyenv())
    if (cache_roles) copy$ggchord_params$role_map_cache <- new.env(parent = emptyenv())
    if (cache_visual) copy$ggchord_params$visual_start_cache <- new.env(parent = emptyenv())
    plot$layers[[i]] <- copy
  }
  plot
}

#' Normalise public US spelling aliases before geometry or scale inference
#' @noRd
ggchord_normalize_mapping <- function(mapping) {
  if (is.null(mapping)) return(mapping)
  if (anyDuplicated(names(mapping))) {
    duplicated_names <- unique(names(mapping)[duplicated(names(mapping))])
    ggchord_stop(
      "Duplicated aesthetic after colour/color normalisation: ",
      paste(duplicated_names, collapse = ", ")
    )
  }
  aliases <- c(seq_color = "seq_colour", ribbon_color = "ribbon_colour", link_color = "link_colour")
  for (alias in names(aliases)) {
    canonical <- aliases[[alias]]
    if (alias %in% names(mapping) && canonical %in% names(mapping)) {
      ggchord_stop("Use only one of `", canonical, "` and `", alias, "`")
    }
    if (alias %in% names(mapping)) names(mapping)[names(mapping) == alias] <- canonical
  }
  mapping
}

#' Resolve a fixed colour/color alias without ambiguous precedence
#' @noRd
ggchord_colour_alias <- function(colour, dots, caller, call = sys.call(-1L)) {
  raw <- names(as.list(call)[-1L]) %||% character()
  has_color <- "color" %in% names(dots)
  has_colour <- "colour" %in% raw || "colour" %in% names(dots)
  if (has_color && has_colour) {
    ggchord_stop(caller, ": use only one of colour and color")
  }
  if (has_color) {
    colour <- dots$color
    dots$color <- NULL
  }
  if ("color" %in% names(dots)) names(dots)[names(dots) == "color"] <- "colour"
  list(colour = colour, dots = dots)
}

#' Normalise colour/color inside variadic fixed aesthetics
#' @noRd
ggchord_colour_dots <- function(dots, caller) {
  if ("color" %in% names(dots) && "colour" %in% names(dots))
    ggchord_stop(caller, ": use only one of colour and color")
  if ("color" %in% names(dots)) names(dots)[names(dots) == "color"] <- "colour"
  dots
}

ggchord_reference_layer <- function(type, label_kind = NULL) {
  identical(label_kind, "sequence") || type %in% c("seq", "seq_label", "seq_break", "seq_center_label", "seq_scale", "axis")
}

ggchord_layer_input_data <- function(layer, fallback) {
  params <- layer$ggchord_params
  reference <- ggchord_reference_layer(params$type %||% "", params$label_kind)
  if (!is.null(params$plot_data)) {
    fallback <- params$anchor_data %||% if (reference) params$reference else params$plot_data[[1L]]
  }
  input <- layer$ggchord_input_data %||% fallback
  if (is.function(input)) {
    input <- tryCatch(input(fallback), error = function(e) ggchord_abort(
      paste0("Data callback for layer '", layer$ggchord_layer_id, "' failed."),
      class = "ggchord_data_callback_error", parent = e, call = NULL))
  }
  if (is.null(input) && !reference && is.null(params$anchor_layer)) {
    ggchord_stop("Layer '", layer$ggchord_layer_id, "' needs explicit observation data")
  }
  input
}

ggchord_layer_fallback <- function(layer, data) {
  if (ggchord_reference_layer(layer$ggchord_params$type %||% "", layer$ggchord_params$label_kind)) data$seq_data else NULL
}

ggchord_layer_input_context <- function(layer) {
  paste0("Layer '", layer$ggchord_layer_id, "', ", layer$ggchord_params$input_description)
}

ggchord_eval_input_mapping <- function(role, mapping, data, caller) {
  tryCatch(eval_tidy(mapping, data = data),
    error = function(e) ggchord_abort(paste0(caller, ": cannot evaluate `", role, " = ",
      as_label(mapping), "`."), parent = e, call = NULL))
}

# Row numbers refer to the supplied table, before panels and display instances.
ggchord_input_rows <- function(bad) {
  rows <- which(bad)
  if (!length(rows)) return("")
  paste0(" (input rows: ", paste(head(rows, 8L), collapse = ", "),
    if (length(rows) > 8L) paste0(", +", length(rows) - 8L, " more"), ")")
}

ggchord_check_reference_ids <- function(data, fields, ids, caller) {
  ggchord_require_columns(data, fields, caller)
  for (field in fields) {
    values <- as.character(data[[field]])
    bad <- is.na(values) | !values %in% ids
    if (any(bad)) ggchord_stop(caller, ": unknown reference accession in ", field, " ",
      paste(unique(values[bad]), collapse = ", "), ggchord_input_rows(bad))
  }
}

ggchord_validate_layer_link <- function(data, type, reference, caller, allow_missing = FALSE) {
  if (is.null(reference) || !type %in% c("link", "ribbon")) return(invisible(NULL))
  domain_map <- ggchord_domain_types(reference)
  ggchord_check_interval_domain(data, domain_map, caller)
  if (type == "ribbon") for (side in c("q", "s")) {
    a <- ggchord_endpoint_field(side, "start")
    b <- ggchord_endpoint_field(side, "end")
    ggchord_require_columns(data, c(a, b), caller)
    bad <- !is.na(data[[a]]) & !is.na(data[[b]]) & data[[a]] > data[[b]]
    if (any(bad)) ggchord_stop(caller, ": ", a, " must not exceed ", b, ggchord_input_rows(bad))
  }
  for (side in c("q", "s")) {
    id <- ggchord_endpoint_field(side, "seq_id")
    fields <- ggchord_endpoint_field(side, if (type == "link") "pos" else c("start", "end"))
    ggchord_require_columns(data, c(id, fields), caller)
    at <- match(data[[id]], reference$seq_id)
    if (anyNA(at)) ggchord_stop(caller, ": unknown reference in ", id)
    limit <- reference$length[at]
    dom_lo <- ggchord_domain_start(data[[id]], reference)
    dom_hi <- ggchord_domain_end(data[[id]], reference)
    is_pt <- ggchord_cell_width(data[[id]], reference) == 0
    for (field in fields) {
      value <- data[[field]]
      if (allow_missing && is.logical(value) && all(is.na(value))) next
      if (!is.numeric(value)) ggchord_stop(caller, ": ", field, " must be numeric")
      invalid <- ifelse(
        is_pt,
        !is.finite(value) | value < dom_lo | value > dom_hi,
        !is.finite(value) | value != trunc(value) | value < 1 | value > limit
      )
      if (allow_missing) invalid[is.na(value) & !is.nan(value)] <- FALSE
      if (any(invalid)) ggchord_stop(caller, ": ", field,
        if (any(is_pt[invalid])) " must be a finite number within its reference" else
          " must be an integer within its reference", ggchord_input_rows(invalid))
    }
  }
  invisible(NULL)
}

ggchord_validate_layer_table <- function(data, role, reference, caller) {
  enabled <- function(check) check %in% c("schema", "coordinates", "units", "references")
  add <- function(code, message, row = NA_integer_, column = NA_character_) {
    if (length(row)) ggchord_stop(caller, ": ", message,
      if (!is.na(column)) paste0(" [", column, "]"),
      ggchord_input_rows(seq_len(nrow(data)) %in% row))
  }
  ggchord_data_validate_table(data, role, reference, enabled, add)
}

ggchord_validate_layer_point <- function(data, location, reference, caller) {
  attr(data, "ggchord_annotation_location") <- location
  ggchord_validate_layer_table(data, location, reference, caller)
  if (identical(location, "cut") && is.null(data$cut_status))
    data$cut_status <- ggchord_annotation_cut_status(data)
  data
}

#' Read and adapt a layer's input before evaluating mappings
#' @noRd
ggchord_layer_source <- function(lyr, fallback) {
  data <- ggchord_layer_input_data(lyr, fallback)
  if (is.null(data)) return(NULL)
  type <- lyr$ggchord_params$type %||% ""
  caller <- ggchord_layer_input_context(lyr)
  ggchord_require_columns(data, character(), caller)
  data <- ggchord_preserve_table_class(as.data.frame(data, stringsAsFactors = FALSE), data)
  if (identical(type, "seq") && is.function(lyr$ggchord_input_data)) {
    caller <- ggchord_layer_input_context(lyr)
    if (nrow(data)) {
      data <- ggchord_reference_table(data, caller)
      # Grid can resolve a sequence-layer claim before populating layer metadata;
      # its supplied fallback is already the authoritative reference, not cells.
      reference <- lyr$ggchord_params$reference %||% fallback
      ggchord_check_reference_claim(reference, data, character(), TRUE, caller)
    }
  }
  capture <- lyr$ggchord_params$stage_capture
  if (!is.null(capture) && "source" %in% capture$requested && is.null(capture$source))
    capture$source <- data
  data
}

# Inspect calls rather than printed labels, which may contain a stage name in
# a column, a string, or an abbreviated expression. Match positional stage()
# arguments to the same formals as ggplot2.
ggchord_has_stage <- function(x, stages = c("after_stat", "after_scale")) {
  if (missing(x)) return(FALSE)
  x <- get_expr(x)
  # ggplot2 still recognises these older spellings of computed aesthetics.
  if ("after_stat" %in% stages) {
    if (is_symbol(x)) return(grepl("^\\.\\.[A-Za-z._]+\\.\\.$", as_string(x)))
    if (is_call(x, "stat")) return(TRUE)
  }
  if (!is.call(x)) return(FALSE)
  if (is_call(x, "stage")) {
    args <- as.list(match.call(stage, x))[-1L]
    if (any(!vapply(args[intersect(names(args), stages)], is.null, logical(1)))) return(TRUE)
  }
  is_call(x, stages) || any(vapply(as.list(x)[-1L], ggchord_has_stage, logical(1), stages = stages))
}

# Starting expression available for grouping and scale training.
ggchord_start_mapping <- function(q) {
  expr <- get_expr(q)
  if (is_call(expr, "stage")) {
    first <- match.call(stage, expr)$start
    if (is.null(first)) return(NULL)
    return(new_quosure(first, get_env(q)))
  }
  if (ggchord_has_stage(expr)) NULL else q
}

# A render owns one source table per layer. The row map follows segment
# expansion, instance selection and faceting independently of geometry roles.
ggchord_visual_rows <- function(visual, rows) {
  if (is.null(visual$data)) return(visual)
  local <- new.env(parent = emptyenv())
  local$data <- visual$data
  local$values <- visual$values
  local$rows <- visual$rows[rows]
  local
}

# Classify data references without running the mapping. A computed subscript
# needs the combined mask because its target column is known only at runtime.
ggchord_visual_fields <- function(expr, env) {
  if (is_symbol(expr)) return(as_string(expr))
  if (!is.call(expr)) return(character())
  if (is_call(expr, c("$", "[["))) {
    if (is_symbol(expr[[2L]], ".env")) return(character())
    if (is_symbol(expr[[2L]], ".data")) {
      key <- expr[[3L]]
      if (is_call(expr, "$")) return(as.character(key))
      if (is_symbol(key)) key <- get0(as.character(key), env, inherits = TRUE)
      return(if (is_string(key)) key else NA_character_)
    }
  }
  unique(unlist(lapply(as.list(expr)[-1L], ggchord_visual_fields, env = env), use.names = FALSE))
}

# A source expression is evaluated once per layer, before replicating its
# values across geometry. Mixed expressions need the owning source row and
# the generated vertex. A list distinguishes an evaluated NULL from deferred work.
ggchord_visual_value <- function(visual, key, start, geometry, rows, projected = TRUE,
    drawing_layer = NULL) {
  if (is.null(visual$data) || is.null(start) || !is_quosure(start)) return(NULL)
  fields <- ggchord_visual_fields(get_expr(start), get_env(start))
  source <- visual$data
  external <- setdiff(fields, names(source))
  caller <- if (is.null(drawing_layer)) "ggchord" else ggchord_layer_input_context(drawing_layer)
  # Before projection, a missing name may still be supplied by geometry.
  # At draw time the final columns are known; let the quosure resolve or raise its own error.
  if (!anyNA(external) && all(!external %in% names(geometry)) &&
      (!is.null(drawing_layer) ||
       all(vapply(external, exists, logical(1), envir = get_env(start), inherits = TRUE)))) {
    if (!exists(key, visual$values, inherits = FALSE)) {
      vcache <- if (!is.null(drawing_layer)) drawing_layer$ggchord_params$visual_start_cache else NULL
      ventry <- if (!is.null(vcache) && exists(key, vcache, inherits = FALSE)) vcache[[key]] else NULL
      if (!is.null(ventry) && identical(ventry$source, source) && identical(ventry$start, start)) {
        value <- ventry$value
      } else {
        value <- ggchord_eval_input_mapping(key, start, source, caller)
        if (!is.null(value) && !length(value) %in% c(1L, nrow(source)))
          ggchord_stop("Mapped ", key, " must be scalar or supply one value per input row")
        if (length(value) == 1L) {
          value <- if (inherits(value, "AsIs")) value[rep.int(1L, nrow(source))] else rep(value, nrow(source))
        }
        if (!is.null(vcache)) {
          vcache[[key]] <- list(source = source, start = start, value = value)
        }
      }
      visual$values[[key]] <- list(value)
    }
    return(list(visual$values[[key]][[1L]][visual$rows[rows]]))
  }
  columns <- if (anyNA(fields)) names(source) else intersect(fields, names(source))
  if (!projected || (!length(columns) && is.null(drawing_layer))) return(NULL)
  for (column in columns) geometry[[column]] <- source[[column]][visual$rows[rows]]
  list(ggchord_eval_input_mapping(key, start, geometry, caller))
}

ggchord_draw_layer <- function(layer, geometry, input = NULL) {
  mapping <- ggchord_effective_mapping(layer)
  if (!is.null(layer$ggchord_params$source_stat_cache)) {
    staged <- Filter(function(q) ggchord_has_stage(q, "after_stat"), mapping)
    fields <- unique(unlist(lapply(staged, function(q)
      ggchord_visual_fields(get_expr(q), get_env(q))), use.names = FALSE))
    fields <- setdiff(intersect(fields, names(geometry)), c("x", "y", "group", "PANEL"))
    if (length(fields)) {
      stat_columns <- tail(make.unique(c(names(mapping), paste0(".ggchord_computed_", fields))),
        length(fields))
      for (i in seq_along(fields)) {
        mapping[[stat_columns[i]]] <- new_quosure(sym(fields[i]), emptyenv())
      }
      original <- layer
      layer <- ggproto(NULL, original)
      layer$stat <- ggproto(NULL, ggplot2::StatIdentity,
        compute_layer = function(data, params, layout) {
          data[fields] <- data[stat_columns]
          data[stat_columns] <- NULL
          data
        })
    }
  }
  if (all(c("display_instance_id", "group") %in% names(geometry))) {
    geometry$group <- interaction(geometry$display_instance_id, geometry$group,
      drop = TRUE, lex.order = TRUE)
  }
  visual <- layer$ggchord_params$visual_source
  prepared <- reconstruct_layer(layer, geometry, mapping)
  if ("group" %in% names(mapping) && "group" %in% names(geometry))
    prepared$aes_params$group <- NULL
  if (!nrow(geometry) || is.null(visual$data)) return(prepared)
  rows <- geometry$source_row
  if (!is.null(rows) && !is.null(input$.pair_source_row))
    rows <- input$.pair_source_row[rows]
  if (is.null(rows)) {
    key <- intersect(c("display_instance_id", "seq_id"), intersect(names(geometry), names(input)))[1L]
    if (is.na(key)) return(prepared)
    rows <- match(geometry[[key]], input[[key]])
  }
  keys <- intersect(setdiff(names(layer$ggchord_input_mapping), layer$ggchord_role_aes), names(mapping))
  columns <- character()
  # Canonicalisation can create an optional input field such as anno as an
  # all-missing rendering column. Only the original data supplies such fields
  # to a user mapping; genuinely projected fields, including x and y, remain visible.
  visual_geometry <- geometry
  synthesized <- setdiff(names(input), names(visual$data))
  visual_geometry[intersect(synthesized, names(geometry))] <- NULL
  for (key in keys) {
    value <- ggchord_visual_value(visual, key, ggchord_start_mapping(mapping[[key]]),
      visual_geometry, rows, drawing_layer = layer)
    if (is.null(value)) next
    if (is.null(value[[1L]])) {
      columns[key] <- NA_character_
      next
    }
    column <- tail(make.unique(c(names(geometry), paste0(".ggchord_start_", key))), 1L)
    geometry[[column]] <- value[[1L]]
    columns[key] <- column
  }
  if (!length(columns)) return(prepared)
  prepared$data <- geometry
  prepared$ggchord_params$visual_columns <- columns
  # Use source values for the initial evaluation only. Keeping the declared
  # mapping on the layer preserves guide titles and later stat/scale stages.
  ggproto(NULL, prepared, compute_aesthetics = function(self, data, plot) {
    start <- self$computed_mapping
    columns <- self$ggchord_params$visual_columns
    for (key in names(columns)) {
      column <- columns[[key]]
      expr <- if (is.na(column)) NULL else sym(column)
      start[[key]] <- new_quosure(expr, emptyenv())
    }
    evaluation <- ggproto(NULL, self, computed_mapping = start)
    ggproto_parent(prepared, evaluation)$compute_aesthetics(data, plot)
  })
}

#' Resolve a layer's input table and role mappings
#' @noRd
ggchord_resolve_layer_input <- function(lyr, fallback = NULL,
                                        data = ggchord_layer_source(lyr, fallback)) {
  if (identical(lyr$ggchord_type, "seq_group_label")) return(data.frame(.row = 1L))
  if (!is.null(lyr$ggchord_params$panel_input)) return(lyr$ggchord_params$panel_input)
  if (!is.null(lyr$ggchord_params$backbone_input)) return(lyr$ggchord_params$backbone_input)
  if (is.null(data)) return(NULL)
  type <- lyr$ggchord_params$type %||% ""
  source <- lyr$ggchord_params$input_source %||%
    if (is.null(lyr$ggchord_input_data)) attr(fallback, "ggchord_source") else NULL
  # A data function may subset while retaining arbitrary data-frame attributes.
  # Only a resolver-owned row map may be used as constructor provenance.
  attr(data, "ggchord_source") <- NULL
  if (is.null(lyr$ggchord_input_data) && isTRUE(attr(fallback, "ggchord_annotation_input")) &&
      type %in% c("gene", "gene_label", "gene_label_repel") &&
      !isTRUE(lyr$ggchord_params$is_feature) && !isTRUE(lyr$ggchord_params$is_feature_label)) {
    selected <- ggchord_annotation_gene_rows(data)
    data <- data[selected, , drop = FALSE]
    source$rows <- source$rows[selected]
  }
  mapping <- ggchord_apply_canonical_mapping(
    lyr$ggchord_input_mapping,
    data,
    ggchord_layer_canonical_target(lyr$ggchord_type, lyr$ggchord_params),
    lyr$ggchord_params
  )
  required <- switch(lyr$ggchord_type %||% "",
    gene_poly = c("seq_id", "start", "end"),
    restriction_site = if (isTRUE(lyr$ggchord_params$event)) "seq_id" else
      c("seq_id", if ("boundary" %in% names(mapping)) "boundary" else "pos"),
    domain_label = "label", link = ggchord_slots$geom_link_line,
    ribbon = ggchord_slots$geom_link_ribbon,
    alignment = if (identical(lyr$ggchord_params$dotplot_mark, "point"))
      ggchord_slots$geom_dotplot_point else if (identical(lyr$ggchord_params$dotplot_mark, "rect"))
      ggchord_slots$geom_dotplot_rect else ggchord_slots$geom_dotplot_segment,
    character())
  if (length(required)) ggchord_required_mapping(mapping, required, ggchord_layer_input_context(lyr))
  fixed_group <- lyr$aes_params[["group"]]
  if (!is.null(fixed_group) && "group" %in% lyr$ggchord_role_aes &&
      (!length(fixed_group) %in% c(1L, nrow(data)) || anyNA(fixed_group)))
    ggchord_stop(ggchord_layer_input_context(lyr),
      ": group must be non-missing and scalar or supply one value per input row")
  roles <- setdiff(intersect(lyr$ggchord_role_aes %||% character(0), names(mapping)),
    ggchord_position_controls)
  anchor_roles <- if (isTRUE(lyr$ggchord_params$anchor_roles_needed))
    intersect(ggchord_anchor_identifier_roles,
      union(roles, lyr$ggchord_params$resolved_anchor_roles))
  input <- data
  pos_obj <- lyr$ggchord_params$feature_position %||% lyr$position
  role_cache <- lyr$ggchord_params$role_map_cache
  cached <- if (!is.null(role_cache)) role_cache$entry else NULL
  if (!is.null(cached) &&
      identical(cached$input, input) &&
      identical(cached$mapping, mapping) &&
      identical(cached$roles, roles) &&
      identical(cached$pos_obj, pos_obj)) {
    controls <- cached$controls
    data <- cached$data
  } else {
    controls <- ggchord_position_input_mappings(lyr, mapping, data)
    reference_roles <- if (identical(type, "seq") && !isTRUE(lyr$ggchord_params$instance_input))
      lyr$ggchord_params$reference_roles
    data <- ggchord_map_roles(input, mapping, setdiff(roles, names(reference_roles)),
      ggchord_layer_input_context(lyr))
    if (!is.null(reference_roles)) {
      data[intersect(setdiff(ggchord_reference_roles, names(reference_roles)), names(data))] <- NULL
      data[names(reference_roles)] <- reference_roles
    }
    if (!is.null(role_cache)) {
      role_cache$entry <- list(
        input = input, mapping = mapping, roles = roles,
        pos_obj = pos_obj, controls = controls, data = data
      )
    }
  }
  fields <- intersect(names(controls$data), ggchord_position_controls)
  data[intersect(names(data), ggchord_position_controls)] <- NULL
  data[fields] <- controls$data[fields]
  # Optional source columns must never silently set direction or cut geometry.
  if (!isTRUE(lyr$ggchord_params$instance_input) &&
      type %in% c("gene", "ribbon", "link", "restriction_site", "alignment")) {
    unused <- setdiff(c("strand", "strand2", "direction",
      "cut_top", "cut_bottom", "cut_status", "location_kind", "ring_id", "ring_id2"), names(mapping))
    if (!inherits(input, "ggchord_table")) {
      unused <- c(unused, setdiff(c("domain_type", "domain_type2", "alignment_id"), names(mapping)))
    }
    data[intersect(unused, names(data))] <- NULL
  }
  if (!inherits(input, "ggchord_table") && type %in% c("gene_label", "gene_label_repel", "domain_label")) {
    unused_ids <- setdiff(c("feature_id", "site_id", "entity_id"), names(mapping))
    data[intersect(unused_ids, names(data))] <- NULL
  }
  location <- lyr$ggchord_params$annotation_location
  strict_location <- !is.null(location)
  strict_point <- strict_location && location %in% c("site", "cut")
  if (isTRUE(lyr$ggchord_params$event)) {
    strict_point <- FALSE
    if (is.null(data$.member_first)) data <- ggchord_event_addresses(data, mapping,
      lyr$ggchord_params$reference, lyr$ggchord_params)
  } else if (strict_location) {
    fields <- intersect(c("seq_id", "pos", "boundary", "start", "end", "cut_top", "cut_bottom"), names(mapping))
    ggchord_annotation_location(data[fields], location, ggchord_layer_input_context(lyr))
    if (location == "site" && "boundary" %in% fields) {
      if ("pos" %in% fields || !is.null(lyr$ggchord_params$location_type))
        ggchord_stop("geom_site(): boundary excludes pos and location_type")
      strict_point <- FALSE
    }
    if (location %in% c("site", "interval") && !is.null(lyr$ggchord_params$reference)) {
      declared <- attr(input, "ggchord_location_type", exact = TRUE)
      explicit <- lyr$ggchord_params$location_type
      if (!is.null(declared) && !is.null(explicit) &&
          !identical(declared, ggchord_location_type(explicit, location == "interval")))
        ggchord_stop("Layer location_type conflicts with the prepared source declaration")
      address <- ggchord_address(data[fields], lyr$ggchord_params$reference,
        explicit %||% declared, area = location == "interval")
      if (location == "site") data$.site_edge <- address$left else {
        data$.edge_start <- address$left
        data$.edge_end <- address$right
      }
    }
  }
  val_ref <- lyr$ggchord_params$reference
  if (is.null(val_ref)) {
    val_ref <- if (is.data.frame(fallback) && "domain_type" %in% names(fallback)) fallback else
      if (is.list(fallback) && is.data.frame(fallback$seq_data)) fallback$seq_data else NULL
  }
  if (strict_point) {
    if (is.null(val_ref) && !is.null(lyr$ggchord_params$resolved_domain_type))
      attr(data, "ggchord_resolved_domain_type") <- lyr$ggchord_params$resolved_domain_type
    data <- ggchord_validate_layer_point(data, location,
      val_ref, ggchord_layer_input_context(lyr))
  }
  reference_ids <- lyr$ggchord_params$reference_ids
  if (!is.null(reference_ids)) {
    fields <- if (type %in% c("link", "ribbon")) c("seq_id", "seq_id2") else "seq_id"
    ggchord_check_reference_ids(data, fields, reference_ids, ggchord_layer_input_context(lyr))
  }
  link_stat_input <- !is.null(lyr$ggchord_params$link_stat) &&
    is.null(lyr$ggchord_params$link_stat_source)
  ggchord_validate_layer_link(data, type, lyr$ggchord_params$reference,
    ggchord_layer_input_context(lyr), allow_missing = link_stat_input)
  capture <- lyr$ggchord_params$stage_capture
  if (!is.null(capture) && "mapped" %in% capture$requested &&
      is.null(capture$mapped) && is.null(lyr$ggchord_params$native_geom))
    capture$mapped <- data
  source_stat <- lyr$ggchord_params$source_stat
  if (!is.null(source_stat)) {
    if (!is.null(lyr$aes_params$group)) data$group <- rep_len(lyr$aes_params$group, nrow(data))
    cache <- lyr$ggchord_params$source_stat_cache
    if (!is.null(cache$error)) ggchord_rethrow(cache$error)
    if (!is.null(cache$data)) {
      data <- cache$data
    } else {
      if (lyr$ggchord_type %in% c("gene_poly", "restriction_site") && nrow(data) && is.null(data$group))
        data$group <- ggchord_feature_stat_group(lyr, input, data)
      data <- withCallingHandlers({
        computed <- ggchord_run_source_stat(data, source_stat,
          intersect(roles, names(data)),
          ggchord_layer_input_context(lyr), lyr$ggchord_params$source_stat_facet, lyr)
        if (strict_point) computed <- ggchord_validate_layer_point(computed, location,
          lyr$ggchord_params$reference, ggchord_layer_input_context(lyr))
        ggchord_position_stat_controls(computed, controls, ggchord_layer_input_context(lyr))
      }, error = function(e) {
        if (!is.null(cache)) cache$error <- e
      })
      if (!is.null(cache)) cache$data <- data
    }
    ggchord_validate_layer_link(data, type, lyr$ggchord_params$reference,
      ggchord_layer_input_context(lyr))
    if (!is.null(capture) && "statistic" %in% capture$requested)
      capture$statistic <- data
    input <- data
  } else {
    data <- ggchord_position_stat_controls(data, controls,
      ggchord_layer_input_context(lyr))
  }
  if (type %in% c("gene", "gene_label", "gene_label_repel") &&
      !isTRUE(lyr$ggchord_params$is_feature) && !isTRUE(lyr$ggchord_params$is_feature_label) &&
      (is.null(data$strand) || anyNA(data$strand) || any(!data$strand %in% c("+", "-")))) ggchord_stop(
    "Directional features need '+' or '-' strand"
  )
  transform <- lyr$ggchord_input_transform
  visual <- lyr$ggchord_params$visual_source
  visual_keys <- setdiff(names(mapping), c(roles, ggchord_position_controls, names(lyr$aes_params)))
  capture_visual <- !is.null(visual) && is.null(visual$data) && length(visual_keys) > 0L
  if (capture_visual) {
    if (!nrow(input)) {
      # No drawing layer will evaluate an empty component's start mapping.
      # Keep the typed input and its projected coordinate prototypes available.
      empty <- input
      for (name in setdiff(names(lyr$data), names(empty))) empty[[name]] <- lyr$data[[name]][FALSE]
      for (key in visual_keys) {
        start <- ggchord_start_mapping(mapping[[key]])
        if (is.null(start)) next
        value <- ggchord_eval_input_mapping(key, start, empty, ggchord_layer_input_context(lyr))
        if (length(value) > 1L) ggchord_stop("Mapped ", key, " must be scalar or supply one value per input row")
      }
    }
    visual$data <- input
    visual$values <- new.env(parent = emptyenv())
    visual$rows <- seq_len(nrow(input))
    if (!is.null(transform)) {
      row_key <- tail(make.unique(c(names(data), ".ggchord_visual_row")), 1L)
      data[[row_key]] <- visual$rows
    }
  }
  if (!is.null(transform)) {
    ref_tbl <- lyr$ggchord_params$reference
    if (is.data.frame(ref_tbl) && "seq_id" %in% names(ref_tbl)) {
      dom_map <- ggchord_domain_types(ref_tbl, ggchord_layer_input_context(lyr))
      attr(data, "ggchord_domain_map") <- dom_map
      attr(data, "ggchord_continuous_domain") <- length(dom_map) > 0L && all(ggchord_is_point_domain(dom_map))
    }
    data <- transform(data)
    if (capture_visual) {
      visual$rows <- data[[row_key]]
      data[[row_key]] <- NULL
    }
  }
  if (!is.null(source)) {
    if (is.null(lyr$ggchord_params$input_source) && isTRUE(lyr$ggchord_params$is_feature) && "segments" %in% names(data) &&
        ".biological_source_row" %in% names(data))
      source$rows <- source$rows[data$.biological_source_row]
    attr(data, "ggchord_source") <- source
  }
  if (length(anchor_roles))
    attr(data, "ggchord_anchor_roles") <- intersect(anchor_roles, names(data))
  else if (!is.null(attr(data, "ggchord_anchor_roles", exact = TRUE)))
    attr(data, "ggchord_anchor_roles") <- NULL

  data
}

#' Resolve omitted fixed styles against local and inherited user mappings
#' @noRd
ggchord_resolve_style_defaults <- function(layer, mapping) {
  defaults <- layer$ggchord_params$style_defaults
  if (is.null(defaults)) return(layer)
  user <- layer$ggchord_input_mapping
  if (isTRUE(layer$inherit.aes)) {
    inherited <- ggchord_normalize_mapping(mapping)
    for (nm in setdiff(names(inherited), names(user))) user[[nm]] <- inherited[[nm]]
  }
  layer <- reconstruct_layer(layer, layer$data)
  if (identical(layer$ggchord_type, "gene_poly") && "linewidth" %in% names(user))
    layer$geom_params$adaptive_outline <- FALSE
  # Ribbon outlines and line types use role names only when that role is mapped.
  if (identical(layer$ggchord_type, "ribbon")) {
    for (nm in c("colour", "linetype")) {
      role <- paste0("ribbon_", nm)
      if (role %in% names(user) && nm %in% names(layer$aes_params)) {
        layer$aes_params[role] <- layer$aes_params[nm]
        layer$aes_params[nm] <- NULL
        names(defaults)[names(defaults) == nm] <- role
      }
    }
  }
  mapped_defaults <- intersect(names(defaults)[defaults], names(user))
  layer$aes_params[mapped_defaults] <- NULL
  layer
}

#' Combine computed and user visual mappings
#' @noRd
ggchord_effective_mapping <- function(lyr) {
  out <- lyr$mapping
  user <- lyr$ggchord_input_mapping
  input <- lyr$ggchord_resolved_input
  # Domain marks own their projected axes. A quantitative track maps its own
  # native inputs, and the scale-bar layer explicitly accepts source x/y roles.
  if (!identical(lyr$ggchord_type, "track")) {
    axes <- intersect(c("x", "y", "xend", "yend"), names(out))
    conflict <- intersect(axes, c(names(lyr$aes_params), setdiff(names(user), lyr$ggchord_role_aes)))
    if (length(conflict)) ggchord_stop(ggchord_layer_input_context(lyr), ": ",
      paste(conflict, collapse = ", "), " comes from the projected geometry")
  }
  if (identical(lyr$ggchord_type, "ribbon") && !is.null(input) &&
      !"identity_pct" %in% names(input) && !"ribbon_fill" %in% names(user)) {
    out$ribbon_fill <- NULL
  }
  if (lyr$ggchord_type %in% c("gene_poly") && !is.null(input) &&
      (!"anno" %in% names(input) || all(is.na(input$anno)))) {
    # Gene fill defaults to strand, which remains valid without optional anno.
    # Only the annotation-based feature default needs to disappear here.
    if (!"feature_fill" %in% names(user)) out$feature_fill <- NULL
  }
  if (!is.null(user)) {
    visual <- setdiff(names(user), union(lyr$ggchord_role_aes, ggchord_position_controls))
    for (nm in visual) out[[nm]] <- user[[nm]]
  }
  # Fixed aesthetics bypass scales, including automatically supplied mappings.
  # Keep primitive identity through any intermediate reconstruction. A fixed
  # input group is consumed by the Stat and removed on the final drawing copy.
  out[intersect(names(out), setdiff(names(lyr$aes_params), "group"))] <- NULL
  out
}

ggchord_core_input_columns <- c(
  "seq_id", "seq_id2", "start", "end", "start2", "end2", "pos", "pos2",
  "strand", "strand2", "direction", "label", "anno", "feature_id", "site_id",
  "entity_id", "match_id", "link_id", "record_key", "source_row", ".source_row",
  "source_start", "source_end", "source_start2", "source_end2",
  "display_instance_id", "instance_id", "instance_id2", "ring_id", "ring_id2",
  "pair_member", "cut_top", "cut_bottom", "cut_status",
  "source_cut_top", "source_cut_bottom", "source_cut_status", "cut_clipped",
  "identity_pct", "alignment_length", "n_members", "sum_weight", "is_summary",
  "density", "density_raw", "bin_weight", "bin_area", "q_bin", "s_bin",
  "normalization", "density_unit",
  "domain_type", "domain_type2", "topology", "value", "y", "group", "PANEL",
  "track_id", "type", "location_kind", "row_id", "row_id2", "column",
  ".pair_source_row", ".ggchord_relative_direction", ".ggchord_source_row",
  "qspan", "sspan"
)

ggchord_layer_needed_input_cols <- function(layer, input) {
  if (is.null(layer) || !is.data.frame(input)) return(NULL)
  mappings <- list(layer$mapping, layer$ggchord_input_mapping)
  extra <- character()
  for (m in mappings) {
    if (is.null(m)) next
    for (expr in m) {
      if (!is_quosure(expr)) next
      fields <- ggchord_visual_fields(get_expr(expr), get_env(expr))
      # Dynamic subscript (.data[[var]]) requires all source columns safely.
      if (anyNA(fields)) return(NULL)
      extra <- c(extra, fields)
    }
  }
  unique(c(ggchord_core_input_columns, extra))
}

#' Add original input columns to expanded geometry
#' @noRd
ggchord_attach_input_columns <- function(geometry, input, keep_cols = NULL) {
  if (is.null(geometry) || !is.data.frame(geometry) || nrow(geometry) == 0 ||
      is.null(input) || !is.data.frame(input)) {
    return(geometry)
  }
  protected <- c(
    "source_row",
    "x", "y", "x0", "y0", "x1", "y1", "xend", "yend", "group",
    "text_x", "text_y", "text", "label_x", "label_y", "label",
    "text_angle", "label_angle", "hjust", "vjust", "size", "alpha",
    "colour", "fill", "zfill", "zcolour", "zregionfill", "zoutline",
    "zlinetype", "outline_col", "linetype_val", "seq_colour",
    "ribbon_fill", "ribbon_alpha", "ribbon_colour",
    "ribbon_linetype", "gene_fill", "feature_fill", "feature_shape",
    "scale_length", "bp_length", "domain_type", ".ggchord_adjacent",
    "feature_label_colour", "feature_label_orientation", "region_fill", ".component",
    ".shape_spec", ".shape_part", ".shape_paint", ".block_size", "cut_side",
    ".perimeter_callout", ".label_over_feature", ".arc_units", ".leader_crosses_backbone",
    ".leader_crosses_text", "annotation_side", "annotation_class", ".ggchord_composite_label",
    ".label_renderer", ".label_glyphs", ".label_leaders", ".label_boxes", "angle", "fontface", "family", "lineheight",
    "track_id", "label_text_original", "label_size_requested", "label_size_final",
    "label_size_min", "label_fit_reason", ".ggchord_resolved_size"
  )
  if ("source_row" %in% names(geometry)) {
    idx <- geometry$source_row
  } else if ("seq_id" %in% names(geometry) && "seq_id" %in% names(input)) {
    idx <- match(as.character(geometry$seq_id), as.character(input$seq_id))
    geometry <- geometry[!is.na(idx), , drop = FALSE]
    idx <- idx[!is.na(idx)]
  } else {
    return(geometry)
  }
  valid <- !is.na(idx) & idx >= 1 & idx <= nrow(input)
  # Protect computed geometry, not names that the geometry does not contain.
  # A source column such as label may still supply an ordinary visual mapping.
  candidate <- if (is.null(keep_cols)) names(input) else intersect(names(input), keep_cols)
  cols <- setdiff(candidate, intersect(protected, names(geometry)))
  all_valid <- all(valid)
  valid_idx <- if (all_valid) idx else idx[valid]
  n_geom <- nrow(geometry)
  for (nm in cols) {
    source <- input[[nm]]
    if (is.data.frame(source) || !is.null(dim(source))) {
      idx_2d <- if (all_valid) valid_idx else ifelse(valid, idx, NA_integer_)
      geometry[[nm]] <- source[idx_2d, , drop = FALSE]
    } else if (all_valid) {
      geometry[[nm]] <- source[valid_idx]
    } else if (is.list(source) && (!is.object(source) || inherits(source, "AsIs"))) {
      value <- vector("list", n_geom)
      value[valid] <- unclass(source)[valid_idx]
      geometry[[nm]] <- if (inherits(source, "AsIs")) I(value) else value
    } else if (is.object(source)) {
      idx_obj <- ifelse(valid, idx, NA_integer_)
      geometry[[nm]] <- source[idx_obj]
    } else {
      value <- rep(ggchord_typed_na(source), n_geom)
      value[valid] <- source[valid_idx]
      geometry[[nm]] <- value
    }
  }
  geometry
}

# Bind an explicitly used ggplot2 aesthetic to its standard scale and guide.
# Domain-specific aesthetics still supply independently trained default styles.
ggchord_bind_visual_mapping <- function(layer, plot) {
  if (is.null(layer$ggchord_type)) return(layer)
  if (identical(layer$ggchord_type, "track")) {
    keys <- layer$geom_params$track_keys
    user <- layer$ggchord_input_mapping
    use <- vapply(names(keys), function(name) {
      key <- keys[[name]]
      key %in% names(user) && plot$scales$has_scale(name) && !plot$scales$has_scale(key)
    }, logical(1))
    if (any(use)) {
      target <- keys[use]
      to_standard <- setNames(names(target), unname(target))
      names(user)[match(target, names(user))] <- names(target)
      layer$ggchord_input_mapping <- ggchord_track_stage_mapping(user,
        layer$ggchord_params$track_id, replacements = to_standard)
      defaults <- layer$geom$default_aes
      names(defaults)[match(target, names(defaults))] <- names(target)
      layer$geom <- ggchord_geom_defaults(layer$geom, defaults)
      layer$geom_params$track_keys[use] <- names(target)
    }
    # ggplot2 matches a named legend flag to the aesthetic trained by its scale.
    # Resolve public names after choosing between plot and track-specific scales.
    if (!is.null(names(layer$show.legend))) {
      flags <- ggplot2::standardise_aes_names(names(layer$show.legend))
      for (name in names(keys)) {
        aliases <- c(name, paste0("track_", name), keys[[name]])
        flags[flags %in% aliases] <- layer$geom_params$track_keys[[name]]
      }
      names(layer$show.legend) <- flags
    }
    return(layer)
  }
  line_roles <- c(colour = "link_colour", alpha = "link_alpha",
    linewidth = "link_linewidth", linetype = "link_linetype")
  roles <- switch(layer$ggchord_type,
    alignment = line_roles, link = line_roles,
    gene_poly = c(fill = if (isTRUE(layer$ggchord_params$is_feature)) "feature_fill" else "gene_fill"),
    seq = c(colour = "seq_colour"), ribbon = c(fill = "ribbon_fill", alpha = "ribbon_alpha"),
    seq_region = c(fill = "region_fill"), NULL)
  user <- layer$ggchord_input_mapping
  if (isTRUE(layer$inherit.aes)) for (nm in setdiff(names(plot$mapping), names(user)))
    user[[nm]] <- plot$mapping[[nm]]
  ink <- attr(plot$theme, "ggchord.domain_ink", exact = TRUE)
  if (!is.null(ink) && (identical(layer$ggchord_type, "domain_label") ||
      (identical(layer$ggchord_type, "alignment") &&
       identical(layer$ggchord_params$dotplot_mark, "point")))) {
    style <- plot$theme[["geom"]]
    panel <- plot$theme[["panel.background"]]
    defaults <- layer$geom$default_aes
    if (inherits(style, "ggplot2::element_geom") && is.null(style$ink) && is.null(style$colour) &&
        inherits(panel, "element_rect") && identical(panel$fill, ink$background) &&
        !any(c("colour", "link_colour") %in% c(names(user), names(layer$aes_params))) &&
        # A caller may have set a fixed default or their own from_theme()
        # expression with update_geom_defaults(). Neither is ours to replace.
        rlang::is_quosure(defaults$colour) &&
        identical(rlang::quo_get_env(defaults$colour), environment(ggplot2::from_theme)) &&
        rlang::is_call(rlang::quo_get_expr(defaults$colour), "from_theme")) {
      defaults$colour <- ink$colour
      layer$geom <- ggchord_geom_defaults(layer$geom, defaults)
    }
  }
  if (identical(layer$ggchord_type, "domain_label")) {
    layer$geom_params$auto_contrast <- !"colour" %in% c(names(user), names(layer$aes_params))
    return(layer)
  }
  for (nm in names(roles)) {
    role <- roles[[nm]]
    if (role %in% names(user)) next
    mapped <- nm %in% names(user)
    fixed <- nm %in% names(layer$aes_params)
    if (!mapped && !fixed) next
    if (mapped && !is.null(layer$aes_params[[role]])) {
      if (isTRUE(unname(layer$ggchord_params$style_defaults[role]))) layer$aes_params[[role]] <- NULL else {
        layer$ggchord_input_mapping[[nm]] <- NULL
        next
      }
    }
    defaults <- layer$geom$default_aes
    names(defaults)[names(defaults) == role] <- nm
    layer$geom <- ggchord_geom_defaults(layer$geom, defaults)
    if (!fixed) layer$mapping[[nm]] <- user[[nm]]
    layer$mapping[[role]] <- NULL
    if (role %in% names(layer$show.legend)) names(layer$show.legend)[names(layer$show.legend) == role] <- nm
    if (identical(role, "feature_fill")) {
      layer$ggchord_params$user_feature_fill <- TRUE
      layer$ggchord_params$gene_colors <- NULL
      layer$ggchord_params$feature_fill_mapping <- layer$mapping[[nm]]
      layer$ggchord_params$feature_fill_fixed <- layer$aes_params[[nm]]
    }
  }
  layer
}

# ggproto retains the parent expression. Force it before replacing layer$geom.
ggchord_geom_defaults <- function(parent, defaults) {
  force(parent)
  ggproto(NULL, parent, default_aes = defaults)
}
