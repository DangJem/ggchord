# The source computation happens before reference-window projection. The
# drawing-side identity Stat makes the source results available to after_stat.
StatGgchordLink <- ggproto(
  "StatGgchordLink", ggplot2::Stat, required_aes = c("x", "y"),
  compute_panel = function(data, scales) {
    keys <- grep("^\\.ggchord_link_stat_", names(data), value = TRUE)
    for (key in keys) data[[sub("^\\.ggchord_link_stat_", "", key)]] <- data[[key]]
    data
  }
)

ggchord_ribbon_stat <- function(name, dots) {
  if (!is.character(name) || !name %in% c("link_bundle", "link_density"))
    return(list(geom_parameters = dots))
  controls <- if (name == "link_bundle") c("bins", "min_bundle") else c("bins", "normalization")
  arguments <- dots[intersect(names(dots), controls)]
  list(stat = name, arguments = arguments,
    geom_parameters = dots[setdiff(names(dots), names(arguments))])
}

ggchord_link_stat_fields <- function(type) {
  if (type == "link_bundle") c("n_members", "sum_weight", "is_summary") else
    c("q_bin", "s_bin", "bin_weight", "bin_area", "density_raw", "density",
      "normalization", "density_unit")
}

ggchord_apply_ribbon_stat <- function(layer, specification) {
  type <- specification$stat
  fields <- ggchord_link_stat_fields(type)
  layer$stat <- StatGgchordLink
  layer$ggchord_params$link_stat <- list(type = type, arguments = specification$arguments)
  for (field in fields)
    layer$mapping[[paste0(".ggchord_link_stat_", field)]] <- as.name(field)
  layer$ggchord_role_aes <- c(layer$ggchord_role_aes, "group", "weight")
  layer
}

# Resolve roles and calculate their statistic as a single render-local value.
# Display refinement must never combine a second mapping with a prior result.
ggchord_link_stat_snapshot <- function(layer, plot, references, specification) {
  caller <- ggchord_layer_input_context(layer)
  fallback <- ggchord_layer_fallback(layer, plot$ggchord$data)
  source <- ggchord_layer_source(layer, fallback)
  input <- ggchord_resolve_layer_input(layer, fallback, data = source)
  if (is.null(input)) ggchord_stop(caller, ": supply interval link data")
  declared_mapping <- layer$ggchord_input_mapping %||% aes()
  declared_names <- names(declared_mapping)
  if (isTRUE(layer$inherit.aes) && !is.null(plot$mapping))
    declared_names <- union(declared_names, names(plot$mapping))
  has_weight <- "weight" %in% declared_names
  has_group <- "group" %in% declared_names || !is.null(layer$aes_params[["group"]])
  if (!has_weight) input$weight <- NULL
  if (!has_group) input$group <- NULL
  fields <- c("start", "end", "start2", "end2")
  ggchord_require_columns(input, fields, caller)
  if (has_weight) {
    fields <- c(fields, intersect("weight", names(input)))
  }
  for (field in fields) {
    value <- input[[field]]
    if (is.logical(value) && all(is.na(value))) input[[field]] <- as.numeric(value)
  }
  if (has_weight && !is.null(input$weight) && (!is.numeric(input$weight) ||
      any(is.infinite(input$weight) | is.nan(input$weight) | input$weight < 0, na.rm = TRUE)))
    ggchord_stop(caller, ": weight must be numeric, finite and nonnegative")
  missing <- !complete.cases(input[fields])
  if (!".source_row" %in% names(input)) input$.source_row <- seq_len(nrow(input))
  if (any(missing) && !isTRUE(layer$geom_params$na.rm))
    warning(caller, ": omitted ", sum(missing), " incomplete relationship row(s)", call. = FALSE)
  observations <- input[!missing, , drop = FALSE]
  source_rows <- which(!missing)
  members <- ggchord_facet_stat_input(source[source_rows, , drop = FALSE], plot, layer)
  arguments <- specification$arguments
  density <- identical(specification$type, "link_density")
  stat_fields <- ggchord_link_stat_fields(specification$type)
  normalization <- if (density)
    ggchord_match_arg(arguments$normalization %||% "none", c("none", "pair_max"))
  compute <- function(rows) {
    raw <- observations[rows, , drop = FALSE]
    data <- raw
    if (!density && !inherits(source, "ggchord_table")) {
      data[intersect(c("n_members", "sum_weight", "is_summary", "aggregated"), names(data))] <- NULL
    }
    ggchord_require_columns(data, ggchord_schema$interval_link$required, caller)
    group <- if (has_group) raw[intersect("group", names(raw))] else data.frame()
    grid <- ggchord_link_bins(data, references, arguments$bins %||% 80,
      if (has_weight) raw$weight else NULL, group, caller)
    if (!density) {
      out <- ggchord_bundle_binned_links(data, grid, arguments$min_bundle %||% 2)
      groups <- attr(out, "ggchord_data_report", exact = TRUE)$metadata$grouped_rows
      return(list(data = out, groups = lapply(groups, function(i) source_rows[rows[i]])))
    }
    # Statistical outputs own their canonical names in the statistic table.
    # The original source mask and its row map are retained separately.
    data$q_bin <- grid$qbin
    data$s_bin <- grid$sbin
    if (nrow(grid)) {
      bg_f <- match(grid$bin_group, unique(grid$bin_group))
      sums <- rowsum(grid$weight, bg_f, reorder = FALSE)[, 1L]
      data$bin_weight <- unname(sums[bg_f])
    } else {
      data$bin_weight <- numeric()
    }
    data$bin_area <- grid$area
    data$density_raw <- data$bin_weight / grid$area
    data$density <- data$density_raw
    if (normalization == "pair_max" && nrow(data)) {
      pg_f <- match(grid$pair_group, unique(grid$pair_group))
      ord_p <- order(pg_f, -data$density_raw, method = "radix")
      first_p <- !duplicated(pg_f[ord_p])
      pmax_vals <- numeric(max(pg_f))
      pmax_vals[pg_f[ord_p[first_p]]] <- data$density_raw[ord_p[first_p]]
      pair_max <- pmax_vals[pg_f]
      data$density <- ifelse(pair_max > 0, data$density_raw / pair_max, 0)
    }
    data$normalization <- rep(normalization, nrow(data))
    data$density_unit <- rep("weight/(query source unit \u00d7 subject source unit)", nrow(grid))
    data$source_members <- I(ggchord_link_source_members(data))
    list(data = data, groups = as.list(source_rows[rows]))
  }
  if (is.null(members)) {
    computed <- compute(seq_len(nrow(observations)))
    result <- computed$data
    groups <- computed$groups
  } else {
    panels <- plot$ggchord$source_facet_setup$panels
    keys <- setdiff(ggchord_facet_vars(plot),
      c(stat_fields, layer$ggchord_role_aes, ".ggchord_stat_panel"))
    parts <- lapply(seq_len(nrow(panels)), function(panel) {
      rows <- members$.ggchord_input_index[as.integer(members$PANEL) == panel]
      part <- compute(rows)
      part$data$.ggchord_stat_panel <- rep.int(panel, nrow(part$data))
      for (key in keys) part$data[[key]] <- rep(panels[[key]][panel], nrow(part$data))
      part
    })
    result <- ggchord_rbind_fill(lapply(parts, "[[", "data"))
    groups <- unlist(lapply(parts, "[[", "groups"), recursive = FALSE)
  }
  if (density) attr(result, "ggchord_density_normalization") <- normalization
  list(source = source, mapped = input, statistic = result, groups = groups)
}

# A bundle has one drawing row per group. Its source-only visual value is
# retained when all members agree, just as with other consistent metadata.
ggchord_link_stat_group_values <- function(value, groups) {
  first <- vapply(groups, "[", integer(1), 1L)
  result <- if (is.matrix(value)) value[first, , drop = FALSE] else value[first]
  for (i in which(lengths(groups) > 1L)) {
    rows <- groups[[i]]
    if (is.matrix(value)) {
      if (any(!vapply(rows, function(j)
        identical(unname(value[j, , drop = FALSE]), unname(value[first[i], , drop = FALSE])),
        logical(1)))) result[i, ] <- NA
    } else if (any(!vapply(rows, function(j)
      identical(unname(value[j]), unname(value[first[i]])), logical(1)))) {
      result[i] <- ggchord_typed_na(value)
    }
  }
  result
}

ggchord_link_stat_visual_source <- function(snapshot, layer) {
  visual <- new.env(parent = emptyenv())
  visual$data <- snapshot$source
  visual$values <- new.env(parent = emptyenv())
  groups <- snapshot$groups
  visual$rows <- vapply(groups, "[", integer(1), 1L)
  if (!any(lengths(groups) > 1L)) return(visual)

  # Evaluate source-only expressions before aggregation. Grouping the
  # evaluated values also preserves expressions that agree even when their
  # underlying columns differ. Mixed expressions use consistent source fields.
  source <- visual$data
  original <- new.env(parent = emptyenv())
  original$data <- source
  original$rows <- seq_len(nrow(source))
  original$values <- new.env(parent = emptyenv())
  mapping <- layer$ggchord_input_mapping
  for (key in setdiff(names(mapping), layer$ggchord_role_aes)) {
    start <- ggchord_start_mapping(mapping[[key]])
    value <- ggchord_visual_value(original, key, start, data.frame(),
      original$rows, projected = FALSE)
    if (!is.null(value)) {
      visual$values[[key]] <- if (is.null(value[[1L]])) value else
        list(ggchord_link_stat_group_values(value[[1L]], groups))
    }
  }
  visual$data <- as.data.frame(lapply(source, ggchord_link_stat_group_values,
    groups = groups), optional = TRUE)
  visual$rows <- seq_len(nrow(snapshot$statistic))
  visual
}

# Source values used by stage(start = ..., after_stat = ...) still enter
# the drawing Stat, but must not choose the final aesthetic's default scale.
# Move only that stage to an auxiliary mapping and restore it in the Stat
# before ggplot2 evaluates the unchanged after-stat expression.
ggchord_link_stat_staged_mapping <- function(layer, mapping) {
  starts <- character()
  for (key in setdiff(names(mapping), layer$ggchord_role_aes)) {
    q <- mapping[[key]]
    expr <- get_expr(q)
    if (!is_call(expr, "stage")) next
    stages <- match.call(ggplot2::stage, expr)
    if (is.null(stages$start) || is.null(stages$after_stat)) next
    channel <- tail(make.unique(c(names(mapping), names(layer$mapping),
      paste0(".ggchord_link_start_", key))), 1L)
    mapping[[channel]] <- new_quosure(stages$start, get_env(q))
    stages$start <- NULL
    mapping[[key]] <- quo_set_expr(q, stages)
    starts[key] <- channel
  }
  if (length(starts)) {
    layer$stat <- ggproto(NULL, StatGgchordLink,
      compute_panel = function(data, scales) {
        data <- StatGgchordLink$compute_panel(data, scales)
        available <- starts[starts %in% names(data)]
        data[names(available)] <- data[unname(available)]
        data[unname(available)] <- NULL
        data
      })
  }
  mapping
}

ggchord_prepare_link_statistics <- function(plot, references) {
  for (layer in plot$layers) {
    p <- layer$ggchord_params
    specification <- p$link_stat
    if (is.null(specification)) next
    cache <- p$link_stat_cache
    snapshot <- cache$snapshot
    if (is.null(snapshot)) {
      snapshot <- ggchord_link_stat_snapshot(layer, plot, references, specification)
      if (!is.null(cache)) cache$snapshot <- snapshot
    }
    input <- snapshot$mapped
    result <- snapshot$statistic
    capture <- p$stage_capture
    if (!is.null(capture)) {
      if ("source" %in% capture$requested) capture$source <- snapshot$source
      if ("mapped" %in% capture$requested) capture$mapped <- input
      if ("statistic" %in% capture$requested) capture$statistic <- result
    }
    mapping <- layer$ggchord_input_mapping
    for (name in intersect(layer$ggchord_role_aes, names(mapping)))
      mapping[[name]] <- new_quosure(sym(name), emptyenv())
    layer$ggchord_input_mapping <- ggchord_link_stat_staged_mapping(layer, mapping)
    layer$ggchord_input_data <- result
    layer$ggchord_params$link_stat_source <- input
    if (is.null(cache$visual)) {
      visual <- ggchord_link_stat_visual_source(snapshot, layer)
      if (!is.null(cache)) cache$visual <- visual
    } else visual <- cache$visual
    layer$ggchord_params$visual_source <- visual
  }
  plot
}

#' Aggregate source intervals in a complete reference grid
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param geom Compatible geometry to consume this statistic.
#' @param position A compatible Position for placement of the layer geometry.
#' @param bins Number of bins for both axes, or a named vector with q and s counts.
#' @param min_bundle Minimum number of source records required to aggregate a bin.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Omit records with missing endpoint coordinates or weights.
#'   Set to `TRUE` to omit them silently. Invalid references, units and
#'   out-of-bounds coordinates remain errors.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer whose statistic output retains the original members
#'   in `source_members`, with `n_members` and `sum_weight` for each result.
#' @details The statistic bins the midpoints of closed query and subject
#'   intervals over their complete references. Bins are evaluated within
#'   reference pairs, orientation, explicit groups and facets. Bins below
#'   `min_bundle` retain separate source records.
#'   For a bundle of multiple input rows, existing plain numeric
#'   `qspan` and `sspan` columns of valid input spans are set to typed
#'   `NA`, even when equal. A single input row keeps its values.
#'   Inspect the source stage for the original spans.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   stat_link_bundle(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         fill = after_stat(n_members)),
#'     data = links, bins = c(q = 20, s = 20), min_bundle = 2
#'   ) +
#'   scale_fill_viridis_c(name = "Members") + coord_chord()
stat_link_bundle <- function(mapping = NULL, data = NULL, geom = "link_ribbon",
    position = "identity", ..., bins = 80, min_bundle = 2, na.rm = FALSE, show.legend = NA,
    inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!identical(geom, "link_ribbon")) ggchord_stop("stat_link_bundle(): requires an interval link geometry")
  geom_link_ribbon(mapping, data, stat = "link_bundle", position = position,
    ..., bins = bins, min_bundle = min_bundle, na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Compute source interval density
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param geom Compatible geometry to consume this statistic.
#' @param position A compatible Position for placement of the layer geometry.
#' @param bins Number of bins for both axes, or a named vector with q and s counts.
#' @param normalization Return raw bin density or also normalize relative to the pair maximum.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Omit records with missing endpoint coordinates or weights.
#'   Set to `TRUE` to omit them silently. Invalid references, units and
#'   out-of-bounds coordinates remain errors.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer. Its statistic output retains the source rows and
#'   adds `q_bin`, `s_bin`, `bin_weight`, `bin_area`, `density_raw`,
#'   `density`, `normalization`, `density_unit` and `source_members`.
#' @details Each interval midpoint is assigned to a bin along its full
#'   reference. The query and subject bin widths determine `bin_area`.
#'   The sum of nonnegative weights in a cell gives `bin_weight`, with
#'   unit weight per row by default. `density_raw` is `bin_weight / bin_area`,
#'   expressed in weight per product of the two source units. The
#'   `density_unit` label describes the query and subject coordinate units
#'   generically, since their domain types do not specify physical units.
#'
#'   With `normalization = "pair_max"`, `density` is relative to the maximum
#'   in the same reference pair, orientation, group and facet. An all-zero
#'   group returns zero. The normalization is recorded in the statistic
#'   output, including when the plot uses facets. Use
#'   `aes(fill = after_stat(density))` to map the result to colour.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   stat_link_density(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         fill = after_stat(density)),
#'     data = links, bins = 20, normalization = "pair_max"
#'   ) +
#'   scale_fill_viridis_c(name = "Relative density", limits = c(0, 1)) +
#'   coord_chord()
stat_link_density <- function(mapping = NULL, data = NULL, geom = "link_ribbon",
    position = "identity", ..., bins = 80, normalization = "none", na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!identical(geom, "link_ribbon")) ggchord_stop("stat_link_density(): requires an interval link geometry")
  geom_link_ribbon(mapping, data, stat = "link_density", position = position,
    ..., bins = bins, normalization = normalization, na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}
