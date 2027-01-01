# Evidence-limited checks of one requested render. These do not certify file
# portability, font embedding, accessibility, or a user's biological choices.

ggchord_diagnostic_device <- function(path, device, width, height, dpi) {
  if (device == "png") {
    args <- list(filename = path, width = width, height = height, units = "in", res = dpi)
    if (isTRUE(capabilities("aqua"))) args$type <- "quartz"
    do.call(grDevices::png, args)
  } else if (device == "pdf") {
    grDevices::pdf(path, width = width, height = height)
  } else if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(path, width = width, height = height)
  } else grDevices::svg(path, width = width, height = height)
}

ggchord_diagnostic_guides <- function(table, canvas_mm) {
  selected <- which(grepl("^guide-box", table$layout$name))
  values <- lapply(selected, function(i) {
    grob <- table$grobs[[i]]
    if (inherits(grob, "zeroGrob")) return(NULL)
    size <- tryCatch(c(width = convertWidth(grobWidth(grob), "mm", valueOnly = TRUE),
      height = convertHeight(grobHeight(grob), "mm", valueOnly = TRUE)),
      error = function(e) c(width = NA_real_, height = NA_real_))
    data.frame(guide = table$layout$name[i], width_mm = size[["width"]],
      height_mm = size[["height"]],
      canvas_area_fraction = prod(size) / prod(canvas_mm),
      exceeds_canvas = if (all(is.finite(size))) any(size > canvas_mm) else NA,
      stringsAsFactors = FALSE)
  })
  values <- Filter(Negate(is.null), values)
  if (length(values)) do.call(rbind, values) else data.frame(guide = character(),
    width_mm = numeric(), height_mm = numeric(), canvas_area_fraction = numeric(), exceeds_canvas = logical())
}

ggchord_diagnostic_text_styles <- function(data, layer) {
  # Identity layers retain render-order sidecars that are not aesthetics.
  # In particular axis arc glyphs draw as component='text'; losing their
  # parent identity turns intentional contacts within one string into clashes.
  original <- layer$data
  if (is.data.frame(original) && nrow(original) == nrow(data) &&
      inherits(layer$stat, 'StatIdentity') && inherits(layer$position, 'PositionIdentity')) for (field in setdiff(intersect(
        c('.arc_parent_group', '.arc_glyph_index', '.axis_label', 'source_row',
          'seq_id', 'display_instance_id'), names(original)), names(data))) data[[field]] <- original[[field]]
  if (!'.component' %in% names(data)) return(data)
  apply_style <- function(component, style, overrides = list()) {
    at <- which(data$.component %in% component)
    if (!length(at)) return()
    if (isTRUE(style$hidden)) {
      data$label[at] <<- NA_character_
      return()
    }
    style <- c(style[setdiff(names(style), c('hidden', names(overrides)))], overrides)
    for (key in intersect(names(style), c('colour', 'alpha', 'size', 'family', 'fontface',
        'lineheight', 'angle', 'hjust', 'vjust'))) if (length(style[[key]]) == 1L) {
      if (!key %in% names(data)) data[[key]] <<- rep(NA, nrow(data))
      data[[key]][at] <<- style[[key]]
    }
  }
  if (inherits(layer$geom, 'GeomGgchordTrack')) {
    p <- layer$geom_params
    for (role in names(p$track_keys)) data[[role]] <- data[[p$track_keys[[role]]]]
    overrides <- list(alpha = 1)
    if (!is.null(p$axis_colour)) overrides$colour <- p$axis_colour
    if (!is.null(p$axis_size)) overrides$size <- p$axis_size
    apply_style('track_axis_text', p$axis_text_params, overrides)
    apply_style('track_axis_title', p$axis_title_params, overrides)
  } else if (inherits(layer$geom, 'GeomRestrictionSite')) {
    apply_style('label', layer$geom_params$text_params)
    data$.ggchord_composite_label <- rep(isTRUE(layer$geom_params$composite_labels), nrow(data))
  } else if (inherits(layer$geom, "GeomDomainLabel")) {
    # Placement has already chosen the text size and prepared curved glyphs.
    # Measuring a straight copy of the entire string gives unrelated bounds.
    data$size <- data$.prepared_size %||% data$size
    data$.ggchord_composite_label <- data$.label_renderer %in% "site"
    data$enzyme_fontface <- rep("bold", nrow(data))
    arc <- which(data$.component == "text" & data$.label_renderer %in% "arc")
    if (length(arc)) {
      glyph_rows <- lapply(arc, function(i) {
        glyph <- data$.label_glyphs[[i]]
        if (!NROW(glyph)) return(NULL)
        prepared <- data[rep(i, nrow(glyph)), , drop = FALSE]
        prepared$x <- glyph$text_x
        prepared$y <- glyph$text_y
        prepared$angle <- glyph$text_angle
        prepared$label <- glyph$text
        prepared$hjust <- prepared$vjust <- .5
        prepared$.arc_parent_group <- data$group[i] %||% i
        prepared$.arc_glyph_index <- seq_len(nrow(glyph))
        prepared
      })
      data <- ggchord_rbind_fill(c(list(data[-arc, , drop = FALSE]), glyph_rows))
    }
  } else if (inherits(layer$geom, 'GeomChordAxis') || inherits(layer$geom, 'GeomChordGeneLabelRepel')) {
    style <- layer$geom_params$text_params
    if (inherits(layer$geom, 'GeomChordGeneLabelRepel') && isTRUE(style$.ggchord_resolved_size)) style$size <- NULL
    apply_style(c('text', 'arc_text'), style)
  }
  data
}

ggchord_diagnostic_text <- function(data, coordinate, panel, context, parse = FALSE, size_unit = 'mm') {
  if (!all(c("x", "y", "label", "size") %in% names(data))) return(data.frame())
  selected <- !is.na(data$label) & nzchar(as.character(data$label)) &
    is.finite(data$size) & data$size > 0
  if ('alpha' %in% names(data)) selected <- selected & (is.na(data$alpha) | data$alpha > 0)
  if ('colour' %in% names(data)) selected <- selected & vapply(data$colour, function(colour)
    !is.na(colour) && col2rgb(colour, alpha = TRUE)[4L] > 0, logical(1))
  if (".component" %in% names(data) && any(!is.na(data$.component))) selected <- selected &
    data$.component %in% c("text", "label", "arc_text", "name", "length", "track_axis_text", "track_axis_title", "track_text")
  if (all(c(".draw_as_arc", ".component") %in% names(data))) selected <- selected &
    !(data$.draw_as_arc %in% TRUE & data$.component %in% "text")
  data <- data[selected, , drop = FALSE]
  if (!nrow(data)) return(data.frame())
  xy <- coordinate$transform(data, panel)
  justify <- ggchord_ggplot2_private("compute_just")
  data$hjust <- justify(xy$hjust %||% .5, xy$x, xy$y, xy$angle %||% 0)
  data$vjust <- justify(xy$vjust %||% .5, xy$y, xy$x, xy$angle %||% 0)
  points_per_unit <- switch(size_unit, mm = 72.27/25.4, cm = 72.27/2.54,
    'in' = 72.27, pt = 1, pc = 12, 72.27/25.4)
  result <- lapply(seq_len(nrow(data)), function(i) {
    value <- function(name, fallback) if (is.null(data[[name]])) fallback else data[[name]][i]
    label <- if (isTRUE(parse) || isTRUE(value("plotmath_label", FALSE))) {
      tryCatch(parse(text = as.character(data$label[i]))[[1L]], error = function(e) as.character(data$label[i]))
    } else data$label[i]
    grob <- textGrob(label, gp = gpar(
      fontsize = data$size[i] * points_per_unit, fontfamily = value("family", ""),
      fontface = value("fontface", 1), lineheight = value("lineheight", 1.2)))
    w <- convertWidth(grobWidth(grob), "mm", valueOnly = TRUE)
    h <- convertHeight(grobHeight(grob), "mm", valueOnly = TRUE)
    composite <- isTRUE(value('.ggchord_composite_label', FALSE)) &&
      all(c('enzyme_label', 'coordinate_label', 'enzyme_fontface') %in% names(data))
    if (composite) {
      exact <- ggchord_site_label_metrics(value('enzyme_label', ''), value('coordinate_label', ''),
        data$size[i], value('family', ''), value('enzyme_fontface', 'plain'),
        value('lineheight', 1.2))
      w <- exact$width; h <- exact$height
    }
    angle <- value("angle", 0) * pi / 180
    hj <- if (composite) .5 else value('hjust', .5); vj <- value('vjust', .5)
    cx <- xy$x[i] * context$panel_mm[["width"]] + context$panel_bounds_mm[["xmin"]] +
      (.5 - hj) * w * cos(angle) - (.5 - vj) * h * sin(angle)
    cy <- xy$y[i] * context$panel_mm[["height"]] + context$panel_bounds_mm[["ymin"]] +
      (.5 - hj) * w * sin(angle) + (.5 - vj) * h * cos(angle)
    callout_edge <- if (value(".label_renderer", "text") %in% "box") .3 + .34 / 2 else 0
    bw <- abs(cos(angle)) * w + abs(sin(angle)) * h + 2 * callout_edge
    bh <- abs(sin(angle)) * w + abs(cos(angle)) * h + 2 * callout_edge
    data.frame(source_row = value("source_row", NA_integer_), label = as.character(data$label[i]),
      text_object = if (value('.component', '') %in% 'arc_text' || !is.na(value('.arc_glyph_index', NA_real_)))
        paste0('arc-', value('.arc_parent_group', value('group', NA_real_)), '/', value('source_row', NA_integer_), '/',
          value('display_instance_id', value('seq_id', ''))) else paste0('row-', i),
      size_mm = as.numeric(data$size[i]) * points_per_unit / (72.27/25.4), xmin_mm = cx - bw / 2, xmax_mm = cx + bw / 2,
      ymin_mm = cy - bh / 2, ymax_mm = cy + bh / 2,
      centre_x_mm = cx, centre_y_mm = cy, width_mm = w, height_mm = h,
      angle_radians = angle, stringsAsFactors = FALSE)
  })
  unique(do.call(rbind, result))
}

#' Diagnose plot references, layout and target-device fit
#' @inheritParams export_ggchord_layout
#' @param action Return a report, warn on issues, or stop on error-level issues.
#' @return A structured issue table and measurement conditions. With target
#'   dimensions, the report also includes `positions` and `placement_summary`.
#' @details Without target dimensions, checks include feature bounds and
#'   references to leaf panels in Fusion ribbons. With dimensions, a failed
#'   Fusion layer is reported by its composition path and layer ID.
#'   Position records show default origins, candidate order, fallbacks,
#'   authorised hiding or overlap, and unresolved annotation requests.
#'   An annotation error retains other resolved positions and the conditions
#'   of the device used for layout. `placement_summary` counts label
#'   outcomes and indicates whether another region was used.
#'   A boundary failure records the affected limits and distinguishes
#'   geometry-derived limits from explicitly requested limits. With measured
#'   dimensions, information-level issues identify intersections between the
#'   text bounds of visible native ggplot2 text or label layers and ggchord
#'   domain labels. These layers may intentionally overlay the plot. Native
#'   text with draw-time overlap suppression, partially clipped text and
#'   arbitrary extension grobs are outside this check.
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
#' diagnose_ggchord(p_basic, width = 8, height = 4, device = "pdf")
diagnose_ggchord <- function(plot, width = NULL, height = NULL, units = "in",
    device = NULL, dpi = 300, action = "report") {

  caller <- "diagnose_ggchord()"
  measured <- inherits(plot, "ggchord_measured_layout")
  if (!measured) ggchord_output_plot(plot, caller)
  action <- ggchord_match_arg(action, c("report", "warn", "error"))
  request <- ggchord_output_request(width, height, units, device, dpi, caller)
  if (measured) request <- ggchord_check_measured_request(plot, request,
    !missing(device), !missing(dpi), caller)
  warnings <- character()
  failures <- list()
  failure <- NULL
  measurement_device <- NULL
  failed_positions <- list()
  record_failure <- function(path, error, layer_id = NULL) {
    code <- if (inherits(error, "ggchord_annotation_error")) "annotation_unplaced" else "build_failed"
    if (is.null(layer_id) && code == "annotation_unplaced")
      layer_id <- ggchord_annotation_error_owner(error)
    failures[[length(failures) + 1L]] <<- ggchord_output_issue("error", code,
      conditionMessage(error), path, layer_id %||% NA_character_,
      suggestion = error$suggestion %||% NA_character_)
    failed_positions[[length(failed_positions) + 1L]] <<- list(path = path, condition = error)
  }
  if (measured) {
    for (issue in plot$failures) record_failure(issue$path, issue$condition, issue$layer_id)
    warnings <- plot$warnings
    failure <- plot$failure
    measurement_device <- plot$actual
    built <- list(issues = plot$issues, result = plot$result)
  } else built <- tryCatch(withCallingHandlers({
    if (is.null(request$size)) {
      list(issues = ggchord_diagnose_sources(plot))
    } else {
      ggchord_with_output_device(request, function() {
        measurement_device <<- names(dev.cur())
        result <- ggchord_output_build_geometry(ggchord_query_clone(plot), record_failure)
        list(issues = ggchord_diagnose_built(result, request$size * 25.4), result = result)
      })
    }
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    failure <<- conditionMessage(e)
    record_failure(character(), e)
    NULL
  })
  measurement <- ggchord_output_measurement(request, !is.null(measurement_device),
    failure = if (is.null(measurement_device)) failure, actual = measurement_device)
  warning_rows <- lapply(unique(warnings), function(message)
    ggchord_output_issue("warning", "plot_warning", message))
  problems <- ggchord_rbind_fill(c(list(built$issues), failures, warning_rows)) %||%
    ggchord_output_issue("information", "", "")[FALSE, ]
  positions <- if (measured) plot$positions else
    ggchord_output_positions(built$result, measurement, failed_positions)
  labels <- positions[!is.na(positions$request_id), , drop = FALSE]
  labels$fell_back <- !is.na(labels$selected_region) & vapply(seq_len(nrow(labels)),
    function(i) length(labels$candidate_regions[[i]]) > 0L &&
      !identical(labels$candidate_regions[[i]][1L], labels$selected_region[i]), logical(1))
  summary <- if (nrow(labels)) stats::aggregate(list(n = rep(1L, nrow(labels))),
    labels[c("status", "default_origin", "fell_back")], sum) else data.frame()
  errors <- problems$message[problems$severity == "error"]
  warned <- problems$message[problems$severity %in% c("warning", "error")]
  if (action == "error" && length(errors)) rlang::abort(
    paste0(caller, ": ", paste(errors, collapse = "\n")),
    class = "ggchord_diagnosis_error", positions = positions, issues = problems)
  if (action == "warn" && length(warned)) warning(paste(warned, collapse = "\n"), call. = FALSE)
  structure(list(issues = problems, measurement = measurement, positions = positions,
    placement_summary = summary), class = "ggchord_diagnostics")
}

ggchord_diagnose_sources <- function(plot) {
  issues <- list()
  check <- function(expr, path, layer = NA_character_) {
    tryCatch(expr, error = function(e) {
      issues[[length(issues) + 1L]] <<- ggchord_output_issue(
        "error", "source_failed", conditionMessage(e), path, layer, "source")
      NULL
    })
  }
  leaf_keys <- function(plot) {
    unlist(lapply(names(plot$panels), function(id) {
      panel <- plot$panels[[id]]$plot
      if (inherits(panel, "ggchord_fusion")) paste(id, leaf_keys(panel), sep = "/") else id
    }), use.names = FALSE)
  }
  walk <- function(plot, path) {
    if (inherits(plot, "ggchord_fusion")) {
      leaves <- leaf_keys(plot)
      for (layer in plot$ribbons) check({
        input <- ggchord_fusion_input(layer)
        ggchord_fusion_check_style_mapping(layer)
        rows <- seq_len(nrow(input))
        for (row in rows) {
          paths <- lapply(c("panel_path", "panel_path2"), function(name) {
            value <- ggchord_fusion_selector(input[row, , drop = FALSE], name)
            if (!is.null(value)) ggchord_fusion_check_path(value, "Fusion link")
          })
          q <- paths[[1L]]
          s <- paths[[2L]]
          unknown <- setdiff(c(q, s), leaves)
          if (length(unknown))
            ggchord_stop("Fusion ", layer$id, " row ", row, ": unknown leaf panel '", unknown[1L], "'")
          if (!is.null(q) && identical(q, s)) ggchord_stop("Fusion: links require distinct panels")
        }
      }, path, layer$id)
      for (id in names(plot$panels))
        walk(plot$panels[[id]]$plot, c(path, ggchord_fusion_path_ids(id)))
      return(invisible(NULL))
    }
    if (inherits(plot, "ggchord_grid_plot")) {
      plot <- check(ggchord_grid_inputs(plot), path)
      if (is.null(plot)) return(invisible(NULL))
    }
    if (!ggchord_sequence_plot(plot)) {
      ids <- ggchord_output_layer_ids(plot)
      for (i in seq_along(plot$layers))
        check(plot$layers[[i]]$layer_data(plot$data), path, ids[i])
      return(invisible(NULL))
    }
    check({
      plot <- ggchord_render_inputs(plot)
      plot <- ggchord_register_layers(plot)
      ggchord_scale_scopes(plot)
      if (isTRUE(plot$coordinates$ggchord_dotplot)) {
        ggchord_dotplot_geometry(plot)
      } else {
        ggchord_validate_coord_contract(plot)
        plot <- ggchord_prepare_geometry_inputs(plot, prepare_instances = FALSE)
        sequences <- plot$ggchord$data$seq_data
        lengths <- setNames(sequences$length, sequences$seq_id)
        before <- length(issues)
        for (layer in plot$layers) {
          if (is.null(layer$ggchord_type)) {
            check(layer$layer_data(plot$data), path, layer$ggchord_layer_id %||% NA_character_)
            next
          }
          check({
            input <- ggchord_resolve_layer_input(layer,
              ggchord_layer_fallback(layer, plot$ggchord$data))
            if (identical(layer$ggchord_params$type, "gene")) {
              ggchord_require_columns(input, c("seq_id", "start", "end"), "Feature layer")
              ggchord_check_reference_ids(input, "seq_id", sequences$seq_id, "Feature layer")
              ggchord_check_feature_bounds(input, lengths)
            }
          }, path, layer$ggchord_layer_id)
        }
        if (length(issues) == before) ggchord_prepare_instances(plot, sequences)
      }
    }, path)
    invisible(NULL)
  }
  walk(plot, character())
  ggchord_rbind_fill(issues) %||% ggchord_output_issue("information", "", "")[FALSE, ]
}

# Measure each built layer on its actual panel. A snapshot has two consumers
# on the same device (text export and diagnostics) and shares this local cache.
ggchord_layer_panel_text <- function(leaf, index, path, cache) {
  key <- paste0(path, ":", index)
  if (!is.null(cache) && exists(key, cache, inherits = FALSE)) return(cache[[key]])
  built <- leaf$built
  layer <- built$plot$layers[[index]]
  data <- built$data[[index]]
  panels <- list()
  if (is.data.frame(data) && nrow(data) && "label" %in% names(data)) {
    styled <- ggchord_diagnostic_text_styles(data, layer)
    panels <- lapply(split(seq_len(nrow(styled)), as.integer(styled$PANEL)), function(rows) {
      panel <- as.integer(styled$PANEL[rows[1L]])
      value <- ggchord_diagnostic_text(styled[rows, , drop = FALSE], built$layout$coord,
        built$layout$panel_params[[panel]], leaf$context$facet_contexts[[panel]] %||% leaf$context,
        parse = layer$geom_params$parse %||% FALSE, size_unit = layer$geom_params$size.unit %||% "mm")
      if (nrow(value)) value$PANEL <- rep(panel, nrow(value))
      value
    })
  }
  if (!is.null(cache)) cache[[key]] <- panels
  panels
}

ggchord_diagnose_built <- function(result, canvas_mm, text_cache = NULL) {
  issues <- list()
  add <- function(severity, code, message, path = character(), layer = NA_character_,
      component = "panel", suggestion = NA_character_) {
    issues[[length(issues) + 1L]] <<- ggchord_output_issue(severity, code, message, path,
      layer, component, suggestion)
  }
  for (i in seq_along(result$leaves)) {
    key <- names(result$leaves)[i]
    path <- ggchord_fusion_path_ids(key)
    leaf <- result$leaves[[i]]
    context <- leaf$context
    if (!identical(context$status, "measured")) {
      add("warning", "panel_measurement_unavailable", context$basis %||% "Unable to measure panel", path)
      next
    }
    if (identical(context$converged, FALSE) &&
        !identical(context$geometry_metric_status, "not_required")) {
      add("warning", "geometry_not_converged",
        "The physical geometry did not converge", path, suggestion = "Increase available panel size")
    }
    built <- leaf$built
    grid_diag <- built$plot$ggchord$grid_label_diagnostics
    if (is.data.frame(grid_diag) && nrow(grid_diag)) {
      hidden <- which(grid_diag$status == "hidden_overlap")
      for (h in hidden) {
        add("warning", "grid_label_hidden",
          paste0("Grid label '", grid_diag$label[h], "' hidden due to overlap"),
          path, grid_diag$layer_id[h], "text",
          "Use label_layout_repel() or adjust label offset/canvas size")
      }
      hidden_ov <- which(grid_diag$status == "hidden_overflow")
      for (h in hidden_ov) {
        add("warning", "grid_label_hidden",
          paste0("Grid label '", grid_diag$label[h], "' hidden due to overflow"),
          path, grid_diag$layer_id[h], "text",
          "Change overflow policy, adjust offset, or enlarge canvas")
      }
      over <- which(!is.na(grid_diag$overflow) & grid_diag$overflow &
        !grid_diag$status %in% c("hidden_overlap", "hidden_overflow"))
      for (o in over) {
        add("warning", "grid_label_overflow",
          paste0("Grid label '", grid_diag$label[o], "' extends beyond ",
            if (identical(grid_diag$region[o], "on_feature")) "feature bounds" else "grid frame"),
          path, grid_diag$layer_id[o], "text",
          "Adjust label offset/orientation or enlarge canvas")
      }
    }
    text_role <- vapply(built$plot$layers, function(layer) {
      if (inherits(layer$geom, "GeomDomainLabel")) return("domain")
      if (class(layer$geom)[1L] %in% c("GeomText", "GeomLabel") &&
          !isTRUE(layer$geom_params$check_overlap)) return("native")
      ""
    }, character(1))
    mixed_text <- all(c("domain", "native") %in% text_role)
    contacts <- list()
    for (j in seq_along(built$data)) {
      data <- built$data[[j]]
      layer <- built$plot$layers[[j]]
      id <- layer$ggchord_layer_id %||% paste0("ggplot-layer-", j)
      if (!is.data.frame(data) || !nrow(data) || !all(c("x", "y", "label") %in% names(data))) next
      panels <- ggchord_layer_panel_text(leaf, j, key, text_cache)
      for (index in names(panels)) {
        panel <- as.integer(index)
        text <- panels[[index]]
        if (nrow(text) && any(text$xmin_mm < 0 | text$ymin_mm < 0 |
            text$xmax_mm > canvas_mm[1L] | text$ymax_mm > canvas_mm[2L]))
          add("warning", "canvas_text_bounds", "Text extends beyond the target canvas", path, id,
            "text", "Increase output dimensions or revise label placement")
        if (mixed_text && nzchar(text_role[j]) && nrow(text)) {
          limits <- c(xmin = 0, xmax = unname(canvas_mm[1L]),
            ymin = 0, ymax = unname(canvas_mm[2L]))
          if (identical(built$layout$coord$clip, "on")) {
            bounds <- (context$facet_contexts[[panel]] %||% context)$panel_bounds_mm
            limits[c("xmin", "ymin")] <- pmax(limits[c("xmin", "ymin")], bounds[c("xmin", "ymin")])
            limits[c("xmax", "ymax")] <- pmin(limits[c("xmax", "ymax")], bounds[c("xmax", "ymax")])
          }
          visible <- which(text$xmin_mm >= limits["xmin"] & text$xmax_mm <= limits["xmax"] &
            text$ymin_mm >= limits["ymin"] & text$ymax_mm <= limits["ymax"])
          if (length(visible)) {
            boxes <- ggchord_diagnostic_text_boxes(text[visible, , drop = FALSE])
            boxes$role <- text_role[j]
            boxes$layer_id <- id
            boxes$PANEL <- panel
            contacts[[length(contacts) + 1L]] <- boxes
          }
        }
      }
    }
    if (length(contacts)) {
      boxes <- do.call(rbind, contacts)
      native <- which(boxes$role == "native")
      groups <- split(native, interaction(boxes$PANEL[native], boxes$layer_id[native], drop = TRUE))
      for (group in groups) {
        panel <- boxes$PANEL[group[1L]]
        domain <- which(boxes$role == "domain" & boxes$PANEL == panel)
        owners <- unique(unlist(lapply(group, function(row) {
          hit <- ggchord_box_pairs_overlap(boxes, boxes, row, domain)
          boxes$layer_id[domain[hit]]
        }), use.names = FALSE))
        if (length(owners)) add("information", "native_domain_text_overlap",
          paste0("Native text bounds intersect labels from ", paste(owners, collapse = ", "),
            " in panel ", panel, "."), path, boxes$layer_id[group[1L]], "text",
          "Review the overlay if the contact is unintended.")
      }
    }
    guides <- leaf$guides
    if (any(guides$exceeds_canvas %in% TRUE)) add("warning", "guide_size",
      "A guide exceeds the target canvas", path, component = "guide",
      suggestion = "Change the guide layout or increase the output dimensions")
  }
  ggchord_rbind_fill(issues) %||% ggchord_output_issue("information", "", "")[FALSE, ]
}

ggchord_diagnostic_text_boxes <- function(text) {
  data.frame(cx = text$centre_x_mm, cy = text$centre_y_mm,
    ow = text$width_mm, oh = text$height_mm, angle = text$angle_radians,
    xmin = text$xmin_mm, xmax = text$xmax_mm, ymin = text$ymin_mm, ymax = text$ymax_mm)
}

#' @export
print.ggchord_diagnostics <- function(x, ...) {

  cat("ggchord diagnostics\n")
  cat("Measurement: ", x$measurement$status, "\n", sep = "")
  print(x$issues, row.names = FALSE)
  if (nrow(x$placement_summary)) print(x$placement_summary, row.names = FALSE)
  invisible(x)
}
