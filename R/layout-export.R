#' Export the source, mapped, statistical, position or rendered stages of a plot
#' @param plot A ggchord plot, Fusion, registered character plot or the
#'   result of [measure_ggchord_layout()].
#' @param layers Optional layer IDs in the root, or a table with list-column
#'   panel_path and character layer_id. An empty path selects the root. Prefer
#'   explicit `id` / `layers` over positional `ggplot2::layer_data(p, i)`,
#'   whose indices can shift when automatic sequence axis decorations are added.
#' @param stages One or more of `"source"`, `"mapped"`, `"statistic"`,
#'   `"position"` and `"geometry"`.
#' @param width,height Optional target device dimensions, specified together.
#' @param units Device dimensions in inches, millimetres or centimetres.
#' @param device A png, pdf or svg device, a device function, or NULL.
#' @param dpi Raster device resolution.
#' @return Per-layer stage tables, geometry components, stage status, reference
#'   and provenance information, diagnostics and measurement conditions.
#'   When the source stage is requested, provenance includes available
#'   lineage from [data_report()].
#'   The position stage returns a table of logical placements, with one row
#'   for each body placement unit or annotation request. It includes source
#'   members, layer and view identity, the resolved policy and its origin,
#'   lane and offsets, candidate and selected regions, and the final status.
#'   For plain interval feature bodies with the identity Stat and no supplied
#'   lineage, `source_members` identifies the one-based layer input rows
#'   before window expansion or panel selection. Supplied or computed members
#'   can be record identifiers, labels or sets; a numeric member is not
#'   necessarily a subscript into the layer input.
#'   Resolved body settings, request priority and selected label arrangement
#'   explain the policy used for each placement.
#'   `leader_route_status` records a detour or an unresolved routing conflict
#'   when automatic circular leaders need additional routing.
#'   Display anchors, symbols, leader attachments and text positions are
#'   list-columns with coordinates in mm from the lower-left panel corner.
#'   Text directions are in degrees. Source anchors retain biological units.
#'   When dimensions are omitted the position stage uses an estimated device.
#'   If optional labels cannot be placed, their records and other resolved
#'   placements remain available from the position stage. Its availability
#'   is reported separately from that of the rendered geometry.
#' @details Fusion export records failed views by path and failed root
#' components by path and layer ID. Successful siblings retain their data.
#' Root Links retain source row identity, resolved facets and instances, and
#' measured path coordinates in millimetres. Magnify is a decoration, with
#' source correspondence and effective Auto windows in `geometry$zoom_regions`.
#' Its statistic stage is not applicable. Composition geometry also reports
#' guide layout and jointly trained visual scale domains. Character views
#' include observed cells and their view paths in `geometry$residue_cells`.
#'   For Grid character layers the source stage retains the original input,
#'   the mapped stage contains normalized cell roles, and statistical
#'   summaries (consensus/logo) report their computed data separately.
#' Auto records its requested and measured display levels in `geometry$zoom_regions`.
#' `measurement$status` describes the device used for measurement. When a
#' successful measurement is reused for mapped or statistical data, the
#' reported device is the captured one, even without requesting geometry.
#' Reading a snapshot does not open a new device. A source-only export does not
#' report a measurement. With the geometry stage, `geometry$metrics` reports
#' each panel's measurement status,
#' geometry metric status, convergence and number of refinement passes. A
#' render using a private estimate device can converge on that device while
#' its geometry metrics remain estimates for the requested output. Native
#' character panels report measured cell positions; glyphs are fitted at draw
#' time. `converged` is missing when physical refinement was not evaluated.
#' Consult `stage_status` separately for the availability of layer data.
#' Feature, site, link and domain-label layers can have an available position
#' stage with zero records. Layers without logical position records report
#' `not_applicable` for that stage.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' p_basic <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_collinear()
#'
#' export_ggchord_layout(p_basic, stages = c("source", "statistic"))
#' export_ggchord_layout(p_basic, stages = c("position", "geometry"),
#'   width = 8, height = 5, units = "in", device = "pdf")
export_ggchord_layout <- function(plot, layers = NULL, stages = "geometry",
    width = NULL, height = NULL, units = "in", device = NULL, dpi = 300) {

  caller <- "export_ggchord_layout()"
  measured <- inherits(plot, "ggchord_measured_layout")
  if (!measured) ggchord_output_plot(plot, caller)
  choices <- c("source", "mapped", "statistic", "position", "geometry")
  if (!is.character(stages) || !length(stages) || anyNA(stages) ||
      any(!stages %in% choices) || anyDuplicated(stages))
    ggchord_stop(caller, ": stages must be unique names from ", paste(choices, collapse = ", "))
  request <- ggchord_output_request(width, height, units, device, dpi, caller)
  selections <- ggchord_output_selection(layers, caller)
  if (measured) request <- ggchord_check_measured_request(plot, request,
    !missing(device), !missing(dpi), caller)
  failures <- list()
  record_failure <- function(path, error, layer_id = NULL) {
    failures[[length(failures) + 1L]] <<- list(path = path, layer_id = layer_id,
      message = conditionMessage(error), condition = error)
  }
  catalogue <- if (measured) plot$catalogue else ggchord_output_catalogue(plot, stages, record_failure)
  prospective <- catalogue$plot
  entries <- catalogue$layers
  if (!is.null(selections)) {
    at <- vapply(selections, function(selection) {
      hit <- which(vapply(entries, function(entry) identical(entry$layer_id, selection$layer_id) &&
        identical(entry$panel_path, selection$panel_path), logical(1)))
      if (length(hit) != 1L)
        ggchord_stop(caller, ": unknown layer '", selection$layer_id, "' in the selected path")
      hit
    }, integer(1))
    if (anyDuplicated(at)) ggchord_stop(caller, ": select each layer only once")
    entries <- entries[at]
  }

  need_geometry <- "geometry" %in% stages && !is.null(request$size)
  need_position <- "position" %in% stages
  device_request <- request
  if (need_position && is.null(request$size))
    device_request <- ggchord_output_request(7, 7, "in", NULL, dpi, caller)
  need_build <- need_geometry || need_position || any(stages %in% c("mapped", "statistic"))
  if (measured) {
    failures <- if (!need_build) plot$setup_failures else if (need_geometry || need_position) {
      plot$failures
    } else Filter(function(issue) !inherits(issue$condition, "ggchord_annotation_error") &&
      !isTRUE(issue$condition$ggchord_draw_failure), plot$failures)
  }
  failure <- NULL
  measurement_device <- NULL
  diagnostic <- data.frame()
  results <- NULL
  geometry <- list(layers = list(), panels = data.frame(), fronts = data.frame(),
    paths = data.frame(), text = data.frame(), connections = data.frame(),
    zoom_regions = data.frame(), zoom_paths = data.frame(), residue_cells = data.frame(),
    composition = NULL)
  if (!measured && "source" %in% stages)
    for (entry in entries) ggchord_output_capture_source(entry)
  if (need_build) {
    if (measured) {
      if (need_geometry || need_position) {
        results <- plot$result
        measurement_device <- plot$actual
        failure <- plot$failure
      }
    } else results <- tryCatch({
      if (need_geometry || need_position) {
        ggchord_with_output_device(device_request, function() {
          measurement_device <<- names(dev.cur())
          result <- ggchord_output_build_geometry(prospective, record_failure,
            draw = need_geometry || ggchord_output_has_extension(prospective), guides = FALSE)
          if (need_geometry) ggchord_output_attach_geometry(entries, result)
          result
        })
      } else {
        ggchord_output_build_stages(prospective, record_failure)
        NULL
      }
    }, error = function(e) {
      failure <<- conditionMessage(e)
      record_failure(character(), e)
      NULL
    })
    if (!is.null(results$fusion)) {
      fusion <- results$fusion$export
      for (field in intersect(names(geometry), names(fusion))) geometry[[field]] <- fusion[[field]]
      geometry$composition <- fusion$metadata
      if (!is.null(selections)) {
        for (field in c("connections", "fronts", "paths", "zoom_regions", "zoom_paths")) {
          d <- geometry[[field]]
          if (!nrow(d)) next
          keep <- vapply(seq_len(nrow(d)), function(row)
            any(vapply(entries, function(entry)
              identical(entry$layer_id, d$layer_id[[row]]) &&
                identical(ggchord_output_composition_key(entry$panel_path), d$composition_id[[row]]),
              logical(1))), logical(1))
          geometry[[field]] <- d[keep, , drop = FALSE]
        }
      }
      geometry$panels <- ggchord_output_panel_paths(geometry$panels)
      geometry$fronts <- ggchord_output_panel_paths(geometry$fronts)
    } else if (!is.null(results$leaf)) {
      geometry$panels <- ggchord_output_panel_table(results$leaf$context)
      if (need_geometry && identical(results$leaf$context$status, "measured") &&
          is.data.frame(results$leaf$layout$character_data)) {
        cells <- results$leaf$layout$character_data
        cells$panel_id <- rep("", nrow(cells))
        cells$panel_path <- rep(list(character()), nrow(cells))
        geometry$residue_cells <- cells
      }
    }
  }
  if (length(failures)) {
    diagnostic <- ggchord_rbind_fill(c(list(diagnostic), lapply(failures, function(issue) {
      annotation <- inherits(issue$condition, "ggchord_annotation_error")
      layer_id <- issue$layer_id %||% if (annotation)
        ggchord_annotation_error_owner(issue$condition) else NA_character_
      ggchord_output_issue("error",
        if (annotation) "annotation_unplaced" else "build_failed", issue$message, issue$path,
        layer_id, suggestion = issue$condition$suggestion %||% NA_character_)
    })))
  }
  # Reading a successful snapshot does not discard its device provenance.
  if (measured && need_build && is.null(measurement_device) &&
      !is.null(plot$actual) && !is.null(plot$result) && is.null(plot$failure))
    measurement_device <- plot$actual
  measurement <- ggchord_output_measurement(device_request, !is.null(measurement_device),
    failure = if ((need_geometry || need_position) && is.null(measurement_device)) failure,
    actual = measurement_device)
  if (need_position) {
    positions <- if (measured) plot$positions else ggchord_output_positions(results, measurement, failures)
    if (!measured) ggchord_capture_positions(entries, positions, results)
    matching <- lapply(entries, function(entry) entry$capture$position_rows)
    positions <- positions[sort(unique(unlist(matching, use.names = FALSE))), , drop = FALSE]
  }
  statuses <- lapply(entries, function(entry) {
    local <- Filter(function(issue)
      length(issue$path) <= length(entry$panel_path) &&
        identical(issue$path, head(entry$panel_path, length(issue$path))) &&
        (is.null(issue$layer_id) || identical(issue$layer_id, entry$layer_id)), failures)
    ggchord_output_stage_status(entry, stages, request,
      if (length(local)) local[[1L]]$message else failure)
  })
  report <- ggchord_rbind_fill(statuses) %||% data.frame(
    layer_id = character(), stage = character(), status = character(), reason = character(),
    panel_path = I(list()))
  stage_tables <- setNames(lapply(stages, function(stage) {
    lapply(entries, function(entry) {
      list(panel_path = entry$panel_path, layer_id = entry$layer_id, data = entry$capture[[stage]])
    })
  }), stages)
  if (need_position) stage_tables$position <- positions
  if ("geometry" %in% stages) {
    geometry$layers <- stage_tables$geometry
    geometry$metrics <- ggchord_output_geometry_metrics(results$leaves, measurement$status,
      failure, failures)
    text <- lapply(entries, function(entry) {
      value <- entry$capture$text
      if (is.null(value) || !nrow(value)) return(NULL)
      value$layer_id <- rep(entry$layer_id, nrow(value))
      value$panel_path <- rep(list(entry$panel_path), nrow(value))
      value
    })
    geometry$text <- ggchord_rbind_fill(text) %||% data.frame()
    stage_tables$geometry <- geometry
  }
  structure(c(stage_tables, list(stage_status = report, measurement = measurement,
    reference = catalogue$reference, diagnostics = diagnostic,
    provenance = lapply(entries, function(entry) {
      source <- entry$capture$source
      list(panel_path = entry$panel_path, layer_id = entry$layer_id,
        import = attr(source, "ggchord_import"), conversion = attr(source, "ggchord_conversion"),
        lineage = data_report(source, sections = "lineage")$lineage %||% attr(source, "ggchord_report"))
    }))), class = c("ggchord_layout_export", "list"))
}

ggchord_output_plot <- function(plot, caller) {
  if (!inherits(plot, c("ggchord", "ggchord_fusion")) &&
      (!ggplot2::is_ggplot(plot) || !ggchord_character_plot(plot)))
    ggchord_stop(caller, ": expected ggchord, Fusion or registered character plot")
}

ggchord_output_request <- function(width, height, units, device, dpi, caller) {
  units <- ggchord_match_arg(units, c("in", "mm", "cm"))
  if (xor(is.null(width), is.null(height)))
    ggchord_stop(caller, ": supply width and height together")
  positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if ((!is.null(width) && (!positive(width) || !positive(height))) || !positive(dpi))
    ggchord_stop(caller, ": width, height and dpi must be positive finite numbers")
  if (!is.null(device) && !is.function(device) &&
      (!is.character(device) || length(device) != 1L || is.na(device) ||
        !device %in% c("png", "pdf", "svg")))
    ggchord_stop(caller, ": use a png, pdf or svg device name or a device function")
  # Values sliced from a named vector can otherwise become width.width etc.
  if (!is.null(width)) {
    width <- unname(width)
    height <- unname(height)
  }
  size <- if (!is.null(width)) c(width = width, height = height) /
    switch(units, "in" = 1, "mm" = 25.4, "cm" = 2.54)
  list(size = size, width = width, height = height, units = units, device = device, dpi = dpi)
}

ggchord_with_output_device <- function(request, code) {
  previous <- dev.cur()
  existing <- grDevices::dev.list()
  owned <- NULL
  estimated <- is.null(request$device)
  path <- tempfile("ggchord-output-", fileext = if (is.character(request$device))
    paste0(".", request$device) else ".pdf")
  on.exit({
    # An opener can throw after creating a device. Freeze ownership as soon
    # as it succeeds; never adopt a pre-existing device or one opened by code().
    ids <- owned %||% setdiff(grDevices::dev.list(), existing)
    for (id in rev(ids)) if (id %in% grDevices::dev.list()) grDevices::dev.off(id)
  }, add = TRUE)
  on.exit({
    if (previous %in% grDevices::dev.list()) grDevices::dev.set(previous)
    unlink(path)
  }, add = TRUE)
  width <- request$size[["width"]]
  height <- request$size[["height"]]
  if (estimated) {
    close <- ggchord_measurement_device(width = width, height = height)
    owned <- integer() # The private device has its own cleanup function.
    on.exit(close(), add = TRUE)
  } else if (is.function(request$device)) {
    formals <- names(formals(request$device))
    explicit <- list(width = width, height = height, units = "in", res = request$dpi, dpi = request$dpi)
    args <- explicit[intersect(formals, names(explicit))]
    if ("..." %in% formals) for (name in setdiff(c("width", "height"), names(args)))
      args[[name]] <- explicit[[name]]
    file_arg <- intersect(c("filename", "file"), formals)
    if (!length(file_arg) && "..." %in% formals) file_arg <- "filename"
    if (length(file_arg)) args[[file_arg[1L]]] <- path
    do.call(request$device, args)
  } else {
    ggchord_diagnostic_device(path, request$device, width, height, request$dpi)
  }
  if (!estimated) {
    owned <- setdiff(grDevices::dev.list(), existing)
    if (length(owned) != 1L || !dev.cur() %in% owned)
      ggchord_stop("The requested measurement device must open one new, active graphics device")
    actual <- dev.size("in")
    pixels <- dev.size("px")
    # Raster backends may truncate either dimension by almost one pixel.
    tolerance <- ifelse(is.finite(pixels) & pixels > 0, actual / pixels, 1 / request$dpi)
    if (any(!is.finite(actual) | actual <= 0) ||
        any(abs(actual - request$size) > tolerance + sqrt(.Machine$double.eps)))
      ggchord_stop("Measurement device size mismatch: requested ",
        paste(request$size, collapse = " x "), " in, got ", paste(actual, collapse = " x "), " in")
  }
  grid::grid.newpage()
  value <- code()
  if (!is.null(value)) attr(value, "measurement_device") <- names(dev.cur())
  value
}

ggchord_output_measurement <- function(request, used, failure = NULL, actual = NULL) {
  status <- if (!is.null(failure)) "failed" else if (!used) "unavailable" else
    if (is.null(request$device)) "estimated" else "measured"
  reason <- if (!is.null(failure)) failure else if (is.null(request$size)) "missing_dimensions" else
    if (!used) "geometry_not_requested" else NA_character_
  list(status = status, reason = reason, width = request$width, height = request$height,
    units = request$units, dpi = request$dpi,
    device = actual %||% if (is.character(request$device)) request$device,
    font_conditions = if (status == "estimated") "Private measurement backend and its fonts were used as an estimate" else
      if (status == "measured") "Metrics from the specified backend; font fallback and embedding were not inspected")
}

ggchord_output_selection <- function(layers, caller) {
  if (is.null(layers)) return(NULL)
  if (is.character(layers)) layers <- data.frame(layer_id = layers,
    panel_path = I(rep(list(character()), length(layers))))
  if (!is.data.frame(layers) || !"panel_path" %in% names(layers))
    ggchord_stop(caller, ": supply a data frame with panel_path and layer_id or layer_index")
  has_id <- "layer_id" %in% names(layers)
  has_idx <- "layer_index" %in% names(layers)
  if (!has_id && !has_idx)
    ggchord_stop(caller, ": supply layer_id (character) and/or layer_index (positive integer)")
  if (is.character(layers$panel_path)) {
    paths <- lapply(layers$panel_path, function(p) if (is.na(p) || !nzchar(p)) character() else p)
  } else if (is.list(layers$panel_path)) {
    paths <- layers$panel_path
  } else {
    ggchord_stop(caller, ": panel_path must be a list of character paths or a character vector")
  }
  if (has_idx && !is.numeric(layers$layer_index)) {
    ggchord_stop(caller, ": layer_index must be positive integer(s), not character strings")
  }
  lapply(seq_len(nrow(layers)), function(i) {
    path <- paths[[i]]
    if (length(path)) ggchord_fusion_check_path(path, caller)
    p_out <- if (!length(path)) character() else unname(path)
    id_val <- if (has_id) {
      if (is.list(layers$layer_id)) layers$layer_id[[i]] else layers$layer_id[i]
    } else NA_character_
    idx_val <- if (has_idx) layers$layer_index[i] else NA_integer_
    id_missing <- is.null(id_val) || (length(id_val) == 1L && is.na(id_val))
    idx_missing <- is.null(idx_val) || (length(idx_val) == 1L && is.na(idx_val))
    if (!id_missing && !idx_missing)
      ggchord_stop(caller, ": row ", i, " must supply either layer_id or layer_index, not both")
    if (id_missing && idx_missing)
      ggchord_stop(caller, ": row ", i, " must supply a nonempty layer_id or positive integer layer_index")
    if (!idx_missing) {
      if (!is.numeric(idx_val) || length(idx_val) != 1L || !is.finite(idx_val) ||
          idx_val < 1 || idx_val != floor(idx_val))
        ggchord_stop(caller, ": row ", i, " layer_index must be a single positive integer")
      return(list(panel_path = p_out, layer_id = NA_character_,
        layer_index = as.integer(idx_val), id_kind = "index"))
    }
    if (is.numeric(id_val)) {
      if (length(id_val) != 1L || !is.finite(id_val) || id_val < 1 || id_val != floor(id_val))
        ggchord_stop(caller, ": row ", i, " numeric layer selector must be a single positive integer")
      return(list(panel_path = p_out, layer_id = NA_character_,
        layer_index = as.integer(id_val), id_kind = "index"))
    }
    if (!is.character(id_val) || length(id_val) != 1L || is.na(id_val) || !nzchar(id_val))
      ggchord_stop(caller, ": row ", i, " layer_id must be a nonempty character string or positive integer")
    list(panel_path = p_out, layer_id = id_val, layer_index = NA_integer_, id_kind = "name")
  })
}

ggchord_output_layer_ids <- function(plot) {
  ids <- lapply(plot$layers, function(layer) layer$ggchord_layer_id %||% layer$ggchord_params$id)
  declared <- unlist(ids, use.names = FALSE)
  if (anyDuplicated(declared)) ggchord_stop("Duplicate declared layer ID")
  vapply(seq_along(ids), function(i) {
    id <- ids[[i]]
    if (!is.null(id)) return(id)
    id <- paste0("ggplot-layer-", i)
    while (id %in% declared) id <- paste0(id, "-native")
    id
  }, character(1))
}

ggchord_output_copy_native <- function(layer, id) {
  copy <- ggproto(NULL, layer, ggchord_layer_id = id)
  if (!isTRUE(layer$ggchord_native_input_cached) && is.function(layer$data))
    copy$data <- ggchord_render_data_once(layer$data)
  copy
}

ggchord_output_native_stat <- function(layer, capture) {
  force(capture)
  parent <- layer$stat
  copy <- ggproto(NULL, layer)
  failed_panels <- new.env(parent = emptyenv())
  pending <- NULL
  copy$stat <- ggproto(NULL, parent,
    parameters = function(extra = FALSE) parent$parameters(extra),
    compute_panel = function(self, data, scales, ...) {
      panel <- as.character(data$PANEL[1L])
      pending <<- NULL
      if (length(panel) != 1L || is.na(panel))
        return(ggproto_parent(parent, self)$compute_panel(data, scales, ...))
      if (exists(panel, failed_panels, inherits = FALSE))
        ggchord_rethrow(failed_panels[[panel]])
      withCallingHandlers(ggproto_parent(parent, self)$compute_panel(data, scales, ...),
        error = function(e) pending <<- list(panel = panel, error = e))
    },
    compute_layer = function(self, data, params, layout) {
      capture$mapped <- data
      if (!is.null(capture$native_stat_error)) ggchord_rethrow(capture$native_stat_error)
      # The standard engine turns an escaped panel error into a warning.
      # Preserve successful sibling panels and allow custom Stats to recover
      # inside compute_layer without misclassifying their output as failed.
      result <- withCallingHandlers(ggproto_parent(parent, self)$compute_layer(data, params, layout),
        warning = function(w) {
          if (!is.null(pending) && identical(w$parent, pending$error)) {
            failed_panels[[pending$panel]] <- pending$error
            capture$statistic_errors <- union(capture$statistic_errors, conditionMessage(pending$error))
          }
        },
        error = function(e) capture$native_stat_error <- e)
      capture$statistic <- result
      result
    })
  copy
}

ggchord_output_catalogue <- function(plot, stages, on_error) {
  catalogue <- new.env(parent = emptyenv())
  catalogue$layers <- list()
  catalogue$reference <- list()
  catalogue$on_error <- on_error
  prepared <- ggchord_output_prepare(plot, character(), stages, catalogue)
  list(plot = prepared, layers = catalogue$layers, reference = catalogue$reference)
}

ggchord_output_prepare <- function(plot, path, stages, catalogue) {
  record <- function(id, type, capture, source) {
    catalogue$layers <- c(catalogue$layers, list(list(panel_path = path, layer_id = id,
      type = type, capture = capture, source = source)))
  }
  fresh_capture <- function() {
    value <- new.env(parent = emptyenv())
    value$requested <- unique(c("source",
      if (any(stages %in% c("mapped", "statistic", "geometry"))) "mapped",
      if (any(stages %in% c("statistic", "geometry"))) "statistic", stages))
    value
  }
  if (inherits(plot, "ggchord_fusion")) {
    for (key in names(plot$panels))
      plot$panels[[key]]$plot <- ggchord_output_prepare(plot$panels[[key]]$plot,
        c(path, ggchord_fusion_path_ids(key)), stages, catalogue)
    for (layer in plot$ribbons) {
      capture <- fresh_capture()
      record(layer$id, paste0("fusion_", layer$kind), capture, local({ value <- layer$data; function() value }))
      plot$ribbons[[layer$id]]$capture <- capture
    }
    for (layer in plot$zooms) {
      capture <- fresh_capture()
      source <- ggchord_magnify_source(layer)
      if (identical(layer$mode, "auto")) capture$mapped <- source
      capture$not_applicable <- "statistic"
      record(layer$id, "fusion_zoom", capture, local({ value <- source; function() value }))
      plot$zooms[[layer$id]]$capture <- capture
    }
    return(plot)
  }
  genomic <- ggchord_sequence_plot(plot)
  grid <- inherits(plot, "ggchord_grid_plot") || inherits(plot$coordinates, "CoordGrid")
  grid_characters <- function(layer) {
    ggchord_is_grid_char_layer(layer) || isTRUE(layer$grid_consensus) || !is.null(layer$grid_logo)
  }
  grid_tracks <- function(layer) identical(layer$ggchord_type, "track")
  if (genomic) {
    # An auto-typed feature reads its source to determine its layer type.
    # Capture readers first so even a failed leaf uses the same callback
    # outcome for its source, its geometry, and any siblings' diagnostics.
    plot <- ggchord_cache_render_inputs(plot)
    plot <- tryCatch(ggchord_render_inputs(plot),
      ggchord_data_callback_error = function(e) plot,
      error = function(e) {
        if (!length(path) || is.null(catalogue$on_error)) ggchord_rethrow(e)
        catalogue$on_error(path, e)
        plot
      })
    plot <- ggchord_register_layers(ggchord_render_plot_copy(plot))
    reference <- plot$ggchord$data$seq_data
  } else {
    if (grid) {
      # The Grid builder resolves observations and computes its summaries
      # before ggplot2 sees any projected x/y positions. Install the same
      # stage capture before that preparation, on render-owned layers.
      plot$layers <- lapply(plot$layers, function(layer) {
        if (!grid_characters(layer) && !grid_tracks(layer)) return(layer)
        copy <- ggproto(NULL, layer)
        copy$ggchord_params$stage_capture <- fresh_capture()
        copy
      })
      prepared_grid <- tryCatch(ggchord_grid_inputs(plot), error = function(e) {
        if (!length(path) || is.null(catalogue$on_error)) ggchord_rethrow(e)
        catalogue$on_error(path, e)
        NULL
      })
      if (!is.null(prepared_grid)) {
        plot <- prepared_grid
        reference <- plot$ggchord_alignment
      } else {
        reference <- NULL
      }
    } else {
      reference <- tryCatch(ggchord_character_data(plot), error = function(e) {
        if (!length(path) || is.null(catalogue$on_error)) ggchord_rethrow(e)
        catalogue$on_error(path, e)
        NULL
      })
    }
  }
  if (!is.null(reference)) catalogue$reference <- c(catalogue$reference,
    list(list(panel_path = path, data = reference)))
  ids <- ggchord_output_layer_ids(plot)
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    grid_character <- grid && grid_characters(layer)
    grid_track <- grid && grid_tracks(layer)
    capture <- if (grid_character || grid_track)
      layer$ggchord_params$stage_capture %||% fresh_capture() else fresh_capture()
    capture$track <- identical(layer$ggchord_type, "track")
    capture$anchor <- layer$ggchord_params$anchor_layer
    native <- is.null(layer$ggchord_type)
    source <- if (native) {
      layer <- ggchord_output_copy_native(layer, ids[i])
      if (grid_character) {
        local({ value <- capture$source; function() value })
      } else {
        plot_data <- plot$data
        local({ lyr <- layer; global <- plot_data; function() lyr$layer_data(global) })
      }
    } else {
      layer <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
      layer$ggchord_params$stage_capture <- capture
      if (!is.null(layer$ggchord_params$source_stat))
        layer$ggchord_params$source_stat_cache <- new.env(parent = emptyenv())
      local({
        lyr <- layer
        grid <- inherits(plot, "ggchord_grid_plot")
        type <- lyr$ggchord_params$type
        fallback <- ggchord_layer_fallback(lyr, plot$ggchord$data)
        if (grid && !ggchord_reference_layer(type, lyr$ggchord_params$label_kind))
          fallback <- plot$data
        grid_reference <- grid && identical(type, "seq") && !is.null(lyr$ggchord_input_data)
        cells <- if (grid_reference) plot$data
        anchor <- lyr$ggchord_params$anchor_layer
        function() {
          if (grid_reference) return(ggchord_grid_reference_claim(lyr, cells))
          if (grid && identical(type, "domain_label") && !is.data.frame(lyr$ggchord_input_data)) {
            if (identical(lyr$ggchord_params$label_kind, "sequence")) {
              refs <- NULL
              for (candidate in plot$layers) {
                if (identical(candidate$ggchord_type, "seq") && !is.null(candidate$ggchord_input_data)) {
                  refs <- ggchord_grid_reference_claim(candidate, plot$data)
                  break
                }
              }
              refs <- refs %||% unique(plot$data[c("seq_id", "row_id")])
              return(ggchord_layer_source(lyr, refs))
            }
            if (!is.null(anchor)) {
              # Resolve the same deferred feature types and IDs as the Grid build.
              branch <- plot
              targets <- if (inherits(anchor, "ggchord_auto_layer"))
                Filter(function(x) isTRUE(x$ggchord_type %in% c("annotation", "gene_poly", "restriction_site")),
                  plot$layers) else plot$layers[ids %in% anchor]
              branch$layers <- c(targets, list(lyr))
              branch <- ggchord_grid_bind_annotations(branch)
              bound <- branch$layers[[length(branch$layers)]]
              return(ggchord_layer_source(bound, bound$ggchord_params$anchor_data %||% fallback))
            }
          }
          if (is.null(anchor) || is.data.frame(lyr$ggchord_input_data))
            return(ggchord_layer_source(lyr, fallback))
          # An anchored callback consumes the target's source/statistic stage.
          # Resolve precisely those two layers without building text geometry.
          at <- match(anchor, ids)
          if (is.na(at)) ggchord_stop("Unknown anchor layer '", anchor, "'")
          branch <- ggchord_prepare_facet_sources(plot)
          owner <- branch$layers[[at]]
          if (!is.null(owner$ggchord_params$source_stat)) {
            owner <- reconstruct_layer(owner, owner$data, mapping = owner$mapping)
            owner$ggchord_params$source_stat_facet <- branch$ggchord$source_facet_setup
          }
          branch$layers <- list(owner, lyr)
          branch <- ggchord_bind_domain_labels(branch)
          ggchord_layer_source(branch$layers[[2L]], fallback)
        }
      })
    }
    if (grid_track && !is.null(capture$source))
      source <- local({ value <- capture$source; function() value })
    if (native && !grid_character && any(stages %in% c("mapped", "statistic", "geometry", "position")))
      layer <- ggchord_output_native_stat(layer, capture)
    plot$layers[[i]] <- layer
    record(ids[i], if (native) "native" else layer$ggchord_type, capture, source)
  }
  plot
}

ggchord_output_capture_source <- function(entry) {
  entry$capture$source <- tryCatch(entry$source(), error = function(e) {
    entry$capture$source_error <- conditionMessage(e)
    NULL
  })
}

ggchord_output_build_stages <- function(plot, on_error = NULL, path = character()) {
  if (inherits(plot, "ggchord_fusion")) {
    for (layer in plot$ribbons) {
      layer$capture$mapped <- tryCatch({
        ggchord_fusion_check_style_mapping(layer)
        ggchord_fusion_input(layer)
      }, error = function(e) {
        ggchord_fusion_layer_error(layer, "mapped", e, function(ignored, error, id) {
          if (is.null(on_error)) ggchord_rethrow(error)
          on_error(path, error, id)
        })
      })
      layer$capture$statistic <- layer$capture$mapped
    }
    for (id in names(plot$panels)) {
      child <- c(path, ggchord_fusion_path_ids(id))
      tryCatch(ggchord_output_build_stages(plot$panels[[id]]$plot, on_error, child),
        error = function(e) {
          if (is.null(on_error)) ggchord_rethrow(e)
          on_error(child, e)
        })
    }
  } else {
    built <- ggplot_build(plot)
    cells <- built$plot$ggchord_alignment
    if (!is.null(cells)) ggchord_alignment_layout(built, cells)
    ggchord_output_capture_build(plot, built, built$plot$ggchord$ref$layout)
  }
}

ggchord_output_capture_build <- function(plot, built, layout) {
  for (layer in plot$layers) {
    capture <- layer$ggchord_params$stage_capture
    if (is.null(capture)) next
    id <- layer$ggchord_layer_id
    if ("mapped" %in% capture$requested && is.null(capture$mapped))
      capture$mapped <- capture$source
    if ("statistic" %in% capture$requested && is.null(capture$statistic)) {
      data <- if (identical(layer$ggchord_type, "ribbon"))
        layout$layer_layouts[[id]]$ribbon_stat_data else layout$track_statistics[[id]]
      capture$statistic <- ggchord_restore_instance_data(data, layout$display_instances) %||%
        capture$mapped %||% capture$source
    }
  }
}

# A drawing failure after ggplot_build() belongs to rendered output. A
# caller inspecting previously captured mapped/statistic rows can still
# retrieve them without attributing that failure to the data stage.
ggchord_output_render_stage <- function(expr, built = NULL) {
  tryCatch(expr, error = function(e) {
    if (!is.null(built)) {
      source <- attr(built, "ggchord_source_plot") %||% built$plot
      ggchord_output_capture_build(source, built, built$plot$ggchord$ref$layout)
    }
    e$ggchord_draw_failure <- TRUE
    ggchord_rethrow(e)
  })
}

# An extension may validate its grob only in drawDetails(). Preserve that
# failure on a display query, including extensions in nested Fusion leaves.
ggchord_output_has_extension <- function(plot) {
  if (inherits(plot, "ggchord_fusion")) return(any(vapply(plot$panels,
    function(panel) ggchord_output_has_extension(panel$plot), logical(1))))
  !ggchord_sequence_plot(plot) || any(vapply(plot$layers, function(layer)
    is.null(layer$ggchord_type) || !is.null(layer$ggchord_params$native_geom), logical(1)))
}

ggchord_output_build_geometry <- function(plot, on_error = NULL, draw = TRUE, guides = TRUE) {
  if (inherits(plot, "ggchord_fusion")) {
    fusion <- ggchord_build_fusion(plot, on_error)
    if (draw) ggchord_output_render_stage(grid.draw(fusion$grob))
    return(list(fusion = fusion, leaves = fusion$panel_registry, render_grob = fusion$grob))
  }
  built <- ggplot_build(plot)
  if (ggchord_sequence_plot(plot)) {
    table <- ggchord_output_render_stage(ggchord_render_table(built, force = TRUE), built)
    leaf <- attr(table, "ggchord_render_scene")
    if (is.null(leaf)) leaf <- ggchord_scene(attr(table, "ggchord_render_built"),
      attr(table, "ggchord_render_layout"), attr(table, "ggchord_render_context"))
  } else {
    layout <- ggchord_alignment_layout(built, built$plot$ggchord_alignment)
    table <- ggchord_output_render_stage(ggplot_gtable(built))
    leaf <- ggchord_scene(built, layout, ggchord_panel_context(table, built))
  }
  ggchord_output_capture_build(plot, leaf$built, leaf$layout)
  if (draw) ggchord_output_render_stage(grid.draw(table))
  if (guides) leaf$guides <- ggchord_diagnostic_guides(table, ggchord_render_dimensions())
  # Retain the drawable table without copies of the build and scene in attributes.
  attr(table, "ggchord_render_scene") <- NULL
  attr(table, "ggchord_render_built") <- NULL
  attr(table, "ggchord_render_layout") <- NULL
  list(leaf = leaf, leaves = setNames(list(leaf), ""), render_grob = table)
}

ggchord_output_composition_key <- function(path) {
  ggchord_fusion_path_key(path)
}

ggchord_output_attach_geometry <- function(entries, results, text_cache = NULL) {
  for (entry in entries) {
    capture <- entry$capture
    if (entry$type %in% c("fusion_ribbon", "fusion_link", "fusion_zoom")) {
      tables <- if (entry$type != "fusion_zoom") c("connections", "fronts", "paths") else
        c("zoom_regions", "zoom_paths")
      key <- ggchord_output_composition_key(entry$panel_path)
      capture$geometry <- setNames(lapply(tables, function(table) {
        value <- results$fusion$export[[table]]
        if (!nrow(value)) return(value)
        value[value$composition_id == key & value$layer_id == entry$layer_id, , drop = FALSE]
      }), tables)
      next
    }
    key <- ggchord_fusion_path_key(entry$panel_path)
    leaf <- if (!nzchar(key)) results$leaf else results$leaves[[key]]
    if (is.null(leaf) || !identical(leaf$context$status, "measured")) next
    data <- leaf$layout$layer_geometry[[entry$layer_id]]
    if (isTRUE(leaf$layout$matrix))
      data <- list(alignment = leaf$layout$alignment[[entry$layer_id]])
    built <- leaf$built
    ids <- vapply(built$plot$layers, function(layer) layer$ggchord_layer_id %||% "", character(1))
    hit <- which(ids == entry$layer_id)
    if (!length(hit) && isTRUE(leaf$layout$character)) {
      capture$geometry_unavailable <- "view_selected_residue"
      next
    }
    if (length(hit)) {
      capture$text <- ggchord_rbind_fill(lapply(hit, function(i) {
        ggchord_rbind_fill(ggchord_layer_panel_text(leaf, i, key, text_cache))
      }))
    }
    if (is.null(data)) data <- list(vertices = ggchord_rbind_fill(built$data[hit]) %||% data.frame())
    if (identical(entry$type, "ribbon") && length(hit)) {
      tips <- lapply(hit, function(i) {
        params <- built$plot$layers[[i]]$geom_params
        d <- built$data[[i]]
        if (!nrow(d) || identical(params$tip %||% "none", "none")) return(NULL)
        raw <- built$plot$layers[[i]]$data
        if (is.null(d$source_row) && nrow(d) == nrow(raw)) d$source_row <- raw$source_row
        ggchord_rbind_fill(lapply(split(d, interaction(d$PANEL, d$group, drop = TRUE)), function(piece) {
          panel <- as.integer(piece$PANEL[1L])
          context <- leaf$context$facet_contexts[[panel]] %||% leaf$context
          trace <- ggchord_ribbon_trace(piece, params$tip, params$tip_length,
            built$layout$coord, built$layout$panel_params[[panel]], context$panel_mm,
            params$.front_axis)
          ggchord_rbind_fill(lapply(names(trace$tips), function(side) {
            xy <- trace$tips[[side]]
            data.frame(x = xy[, 1L], y = xy[, 2L], PANEL = panel,
              group = piece$group[1L], source_row = piece$source_row[1L] %||% NA_integer_,
              endpoint = side, component_type = "decoration")
          }))
        }))
      })
      if (any(lengths(tips) > 0L)) data$tip <- ggchord_rbind_fill(tips)
    }
    capture$geometry <- lapply(data, ggchord_restore_instance_data,
      instances = leaf$layout$display_instances)
  }
}

ggchord_output_panel_paths <- function(data) {
  if (is.data.frame(data) && "panel_id" %in% names(data))
    data$panel_path <- lapply(data$panel_id, ggchord_fusion_path_ids)
  data
}

ggchord_output_panel_table <- function(context) {
  if (!is.null(context$facet_panels_mm)) return(context$facet_panels_mm)
  if (is.null(context$panel_bounds_mm)) return(data.frame())
  as.data.frame(as.list(context$panel_bounds_mm))
}

ggchord_position_records <- function(layout) {
  ggchord_rbind_fill(list(layout$body_positions, layout$annotation_positions))
}

ggchord_annotation_error_owner <- function(error) {
  positions <- error$positions
  owners <- unique(positions$owner_layer[positions$status %in% "unplaced"])
  if (length(owners) == 1L) owners[[1L]] else NA_character_
}

ggchord_output_position_columns <- function() {
  list(owner_layer = character(), entity_id = character(), placement_unit_id = character(),
    request_id = character(), source_members = list(), view_path = list(), PANEL = integer(),
    reference_id = character(), display_instance = character(), declared_position = character(),
    resolved_position = character(), resolved_position_settings = list(),
    position_priority = numeric(), default_origin = character(), resolved_label_layout = list(),
    body_region = character(), partition = character(), position_lane = integer(),
    normal_offset_mm = numeric(), tangent_offset_mm = numeric(), candidate_regions = list(),
    selected_region = character(), selected_arrangement = character(), renderer = character(), fit_applied = character(),
    fallback_reason = character(), leader_route_status = character(), anchor_owner = character(), source_anchor = list(),
    display_anchor = list(), leader_attachment = list(), symbol_position = list(),
    text_position = list(), status = character(), conflict_owners = list(), reason_code = character(),
    coordinate_space = character(), measurement_status = character(), device = character(),
    panel_width_mm = numeric(), panel_height_mm = numeric(), iteration_count = integer(),
    termination_reason = character())
}

ggchord_output_position_table <- function(data) {
  fields <- ggchord_output_position_columns()
  if (is.null(data)) data <- data.frame()
  for (field in setdiff(names(fields), names(data))) {
    prototype <- fields[[field]]
    data[[field]] <- if (is.list(prototype)) rep(list(NULL), nrow(data)) else
      rep(prototype[NA_integer_], nrow(data))
  }
  data[c(names(fields), setdiff(names(data), names(fields)))]
}

ggchord_output_position_points <- function(value, panel, context, coord) {
  if (is.null(value)) return(NULL)
  if (is.list(value) && !all(c("x", "y") %in% names(value)))
    return(lapply(value, ggchord_output_position_points, panel = panel,
      context = context, coord = coord))
  angle <- if ("angle" %in% names(value)) value[["angle"]]
  if (is.null(panel) || is.null(context$panel_mm)) {
    xy <- c(x = NA_real_, y = NA_real_)
  } else {
    x <- if ("x" %in% names(value)) value[["x"]] else value[[1L]]
    y <- if ("y" %in% names(value)) value[["y"]] else value[[2L]]
    xy <- coord$transform(data.frame(x = x, y = y), panel)
    xy <- c(x = xy$x * context$panel_mm[["width"]], y = xy$y * context$panel_mm[["height"]])
  }
  if (!is.null(angle)) xy <- c(xy, angle = angle)
  xy
}

ggchord_panel_position_records <- function(layout, context, built_layout, device) {
  coordinates <- c("display_anchor", "leader_attachment", "symbol_position", "text_position")
  d <- ggchord_output_position_table(ggchord_position_records(layout))
  if (!nrow(d)) return(d)
  d$view_path <- rep(list(character()), nrow(d))
  d$PANEL <- as.integer(d$PANEL)
  d$PANEL[is.na(d$PANEL)] <- 1L
  d$coordinate_space <- "panel_mm"
  d$device <- device %||% NA_character_
  d$iteration_count <- context$refinement_passes %||% 0L
  for (p in unique(d$PANEL)) {
    at <- which(d$PANEL == p)
    panel_context <- context$facet_contexts[[p]] %||% context
    panel <- built_layout$panel_params[[p]]
    size <- panel_context$panel_mm
    d$panel_width_mm[at] <- size[["width"]] %||% NA_real_
    d$panel_height_mm[at] <- size[["height"]] %||% NA_real_
    converged <- isTRUE(panel_context$converged)
    unavailable <- length(size) != 2L || any(!is.finite(size))
    d$measurement_status[at] <- if (unavailable) "unavailable" else
      if (converged) "measured" else "estimated"
    d$termination_reason[at] <- if (converged) "converged" else
      if (unavailable) "panel_unavailable" else if (!d$iteration_count[at[1L]])
        "estimated" else "refinement_budget"
    for (field in coordinates) {
      d[[field]][at] <- lapply(d[[field]][at], ggchord_output_position_points,
        panel = panel, context = panel_context, coord = built_layout$coord)
    }
  }
  d
}

ggchord_output_positions <- function(results, measurement, failures = list()) {
  with_path <- function(d, path) {
    if (!NROW(d)) return(NULL)
    d$view_path <- rep(list(path), nrow(d))
    if (!identical(measurement$status, "measured")) {
      d$measurement_status[d$measurement_status %in% "measured"] <- "estimated"
    }
    d
  }
  leaves <- results$leaves
  tables <- lapply(seq_along(leaves), function(i) {
    leaf <- leaves[[i]]
    layout <- leaf$layout
    grid_pos <- leaf$built$plot$ggchord$grid_label_positions
    if (is.data.frame(grid_pos) && nrow(grid_pos)) {
      if (is.null(layout)) layout <- list()
      layout$annotation_positions <- ggchord_rbind_fill(list(layout$annotation_positions, grid_pos))
    }
    positions <- ggchord_panel_position_records(layout, leaf$context,
      leaf$built$layout, measurement$device)
    with_path(positions, ggchord_fusion_path_ids(names(leaves)[i]))
  })
  failed <- lapply(failures, function(failure)
    with_path(failure$condition$positions, failure$path))
  ggchord_output_position_table(ggchord_rbind_fill(c(tables, failed)))
}

ggchord_capture_positions <- function(entries, positions, results) {
  path <- vapply(positions$view_path, ggchord_fusion_path_key, character(1))
  rows <- split(seq_len(nrow(positions)), ggchord_annotation_key(path, positions$owner_layer))
  resolved_paths <- names(results$leaves)
  position_types <- c("annotation", "gene_poly", "restriction_site", "link", "ribbon", "domain_label")
  for (entry in entries) {
    owner <- ggchord_fusion_path_key(entry$panel_path)
    matching <- rows[[ggchord_annotation_key(owner, entry$layer_id)]] %||% integer()
    entry$capture$position_rows <- matching
    if (length(matching) || (entry$type %in% position_types && owner %in% resolved_paths)) {
      entry$capture$position <- positions[matching, , drop = FALSE]
    } else if (!entry$type %in% position_types) {
      entry$capture$not_applicable <- union(entry$capture$not_applicable, "position")
    }
  }
}

ggchord_output_geometry_metrics <- function(leaves, device_status, failure, failures) {
  row <- function(path, panel = NA_integer_, panel_status = "unavailable",
      metric_status = "unavailable", converged = NA, passes = NA_integer_, residual = NA_real_) {
    data.frame(panel_path = I(list(ggchord_fusion_path_ids(path))), PANEL = panel,
      panel_measurement = panel_status, geometry_metric_status = metric_status,
      converged = converged, refinement_passes = passes, refinement_residual = residual)
  }
  if (!is.null(failure)) return(row("", metric_status = "failed"))
  if (identical(device_status, "unavailable")) return(row(""))
  measured <- lapply(seq_along(leaves), function(at) {
    path <- names(leaves)[at]
    leaf <- leaves[[at]]
    context <- leaf$context
    panels <- as.integer(leaf$built$layout$layout$PANEL)
    passes <- context$refinement_passes %||% 0L
    ggchord_rbind_fill(lapply(seq_along(panels), function(i) {
      info <- context$facet_contexts[[i]] %||% context
      status <- if (!identical(info$status, "measured")) "unavailable" else
        if (identical(device_status, "estimated")) "estimated" else
        if (!is.null(context$refinement_passes)) info$geometry_metric_status else
        if (isTRUE(leaf$layout$character)) "measured_positions" else "measured"
      row(path, panels[i], info$status, status,
        if (passes > 0L && identical(info$status, "measured")) info$converged else NA,
        as.integer(passes), info$refinement_residual %||% NA_real_)
    }))
  })
  panel_failures <- Filter(function(x) is.null(x$layer_id), failures)
  failed_paths <- unique(vapply(panel_failures, function(x)
    ggchord_fusion_path_key(x$path), character(1)))
  failed <- lapply(setdiff(failed_paths, names(leaves)), function(path)
    row(path, metric_status = "failed"))
  ggchord_rbind_fill(c(measured, failed)) %||% row("")
}

ggchord_output_stage_status <- function(entry, stages, request, build_failure) {
  capture <- entry$capture
  issue <- function(stage) {
    if (stage == "geometry" && is.null(request$size)) return("missing_dimensions")
    if (stage %in% c("statistic", "position", "geometry") && length(capture$statistic_errors))
      return(paste(capture$statistic_errors, collapse = "\n"))
    capture[[paste0(stage, "_error")]] %||% if (is.null(capture[[stage]]) && stage != "source") build_failure
  }
  rows <- lapply(stages, function(stage) {
    if (stage %in% capture$not_applicable)
      return(data.frame(stage = stage, status = "not_applicable",
        reason = if (stage == "position") "layer_has_no_position_records" else "decoration"))
    unavailable <- capture[[paste0(stage, "_unavailable")]]
    if (!is.null(unavailable))
      return(data.frame(stage = stage, status = "unavailable", reason = unavailable))
    problem <- issue(stage)
    if (identical(problem, "missing_dimensions"))
      return(data.frame(stage = stage, status = "unavailable", reason = problem))
    if (!is.null(problem)) return(data.frame(stage = stage, status = "failed", reason = problem))
    if (!is.null(capture[[stage]])) return(data.frame(stage = stage, status = "available", reason = NA_character_))
    data.frame(stage = stage, status = "unavailable", reason = "stage_not_produced")
  })
  value <- do.call(rbind, rows)
  value$panel_path <- rep(list(entry$panel_path), nrow(value))
  value$layer_id <- rep(entry$layer_id, nrow(value))
  value
}

ggchord_output_issue <- function(severity, code, message, panel_path = character(),
    layer_id = NA_character_, component = "plot", suggestion = NA_character_) {
  data.frame(severity = severity, code = code, panel_path = I(list(panel_path)),
    layer_id = layer_id, component = component, message = message, suggestion = suggestion)
}
ggchord_sequence_display <- function(layout) {
  ids <- layout$seqs
  ref <- layout$sequence_reference
  length <- unname(ref$lens[ids])
  tab <- layout$sequence_layout
  span <- if (!isTRUE(layout$collinear)) abs(ref$ends[ids] - ref$starts[ids]) else
    if (all(c("axis_min", "axis_max") %in% names(tab))) tab$axis_max - tab$axis_min else
      tab$xmax - tab$xmin
  data.frame(seq_id = ids, source_length = length, display_length = unname(span),
    display_scale_factor = unname(span / length), length_mode = layout$length_mode %||% "proportional",
    domain_type = vapply(ids, function(id) if (ggchord_cell_width(id, layout) == 0) "point" else "cell", character(1), USE.NAMES = FALSE),
    display_unit = if (isTRUE(layout$collinear)) "layout" else "radian")
}
