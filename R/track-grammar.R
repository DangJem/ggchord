# Exact names claimed by the Stat are not abbreviations of layer defaults.
# Limit the exception to this known collision. All other forwarded names still
# use the existing argument guard and layer-specific validation.
ggchord_track_stat_n_argument <- function(stat) {
  builtins <- c(smooth = "StatSmooth", density = "StatDensity", ecdf = "StatEcdf")
  if (is.character(stat) && length(stat) == 1L && stat %in% names(builtins))
    stat <- getExportedValue("ggplot2", builtins[[stat]])
  if (inherits(stat, "Stat") && "n" %in% stat$parameters(TRUE)) "n" else character()
}

# Native statistical grammar runs on source coordinates, before any projection.
#' Draw a sequence-local data layer with ggplot2 grammar
#'
#' Statistics and data positions are calculated independently within each
#' reference and facet before projection into the physical track band. Supported
#' geoms are point, line, path, step, col, bar, tile, area, interval, ribbon,
#' rect, segment, linerange, errorbar and text.
#' Supported statistics are identity,
#' count, bin, summary, smooth, density and ecdf, plus the ggchord interval
#' coverage statistic; unsupported combinations fail
#' in the native layer. Smooth/density/ecdf retain each estimation group's
#' complete eligible source-row set, not new independent observations. These
#' sets describe the group submitted to the native estimator, not per-point
#' influence or a custom model's additional internal filtering decisions.
#' Count and summary provenance lists the eligible input rows at each native
#' group and position, before a data-position adjustment.
#' Source x stays in sequence units. The track value transformation applies
#' to input y before the statistic and to new y values at the after-stat stage.
#' Exported heights use the original measurement units.
#' ECDF requires explicit pad=FALSE because infinite anchors are not source
#' positions. Density's native bounds argument is not forwarded: bounds here
#' controls source-coordinate clipping, not density boundary correction.
#' New estimation combinations use position="identity": smooth with
#' line/path/point, density with line/path/point/area, and ecdf with
#' line/path/point/step. Other combinations are explicitly rejected.
#' Count counts identical positions; bin requires explicit binwidth or breaks.
#' An explicit group mapping or fixed group takes priority over discrete
#' style mappings. For example, `group = 1` pools the source observations.
#' A fixed aesthetic conflicts with a local mapping and overrides an inherited mapping before statistics
#' and grouping.
#' Point shape categories and their factor order are shared with other point
#' layers through the plot's shape scale. Use `scale_shape_manual()` to choose
#' symbols by category, or set a fixed `shape` on the layer.
#' Missing discrete styles form an implicit group and follow the visual
#' scale's missing-value settings. An explicit group must be non-missing.
#' When exported track geometry combines factor shape categories and fixed
#' numeric point symbols, the combined column uses their character values.
#' Per-layer statistics retain the factor levels of the mapped categories.
#' An explicit `domain_type` in track data must match the reference (`"cell"` or `"point"`).
#' When a sequence layer supplies the backbone table, its accessions, lengths
#' and units define the reference for tracks and coverage windows.
#' Bin source membership follows the native statistic, including outer edges
#' and its numerical boundary tolerance, before data positions move the bars.
#' Mapping x/y refers to source position/local numerical value, not screen x/y.
#' @param mapping,data Standard layer input. Supply seq_id and source positions
#'   through x/pos, or interval start/end.
#'   For statistics that need input heights, map y or supply the value column.
#'   Count, bin, density and ecdf compute heights from x and ignore an
#'   unmapped value column.
#'   Start-stage expressions read the layer's source columns, including the
#'   original accession when `seq_id` is mapped. A zero-row input must still
#'   provide the columns used by these expressions.
#' @param geom,stat Native geometry and statistic names, or `stat = "coverage"`
#'   for interval coverage. The seven native
#'   statistics also accept their built-in ggplot2 Stat objects, for example
#'   `ggplot2::StatBin`. Bar defaults to count, other geoms to identity.
#'   A ggplot2 Stat object may also compute positions and values for a track.
#'   Its input includes `source_row`, an integer index into this layer's source
#'   table. It can report the contributing indices as a `source_rows` list
#'   column (one integer vector per result). Unreported membership is exported
#'   as NULL with `source_status = "unknown"`. An explicit empty integer vector
#'   denotes a known empty set. Reported members must belong to the same
#'   accession and facet as the result.
#' @param track Character ID declared with [layout_track()]. Omit to create an individual band.
#' @param position Native data adjustment such as `"identity"`, `"stack"` or
#'   `ggplot2::position_dodge(width = 10)`. Source x uses sequence units.
#'   `NULL` selects stacking for bars, columns and areas and identity for
#'   other geometries. Coverage always requires identity placement.
#'   Feature placement belongs on feature layers.
#' @param id Layer identifier for visual scales and exported rows. See [auto_id()].
#' @param show.legend Standard ggplot2 layer legend selection. A named logical
#'   vector such as `c(fill = FALSE, colour = TRUE)` controls this layer's
#'   contribution to each guide, including guides on named track scales.
#' @param inherit.aes Whether to inherit the plot mapping.
#' @param ... Native geom/stat parameters and fixed styles. Coverage requires
#'   a positive whole `binwidth` in sequence units or explicit `windows`.
#'   `measure` names the quantity represented by height. Different declared
#'   measures need separate bands. Coverage and mean depth identify their
#'   measures automatically. `bounds` controls whether out-of-range positions
#'   fail or are clipped, and a nonzero `baseline` requires identity placement.
#'   `outline` controls the border drawn by area tracks.
#'   A supplied parameter accepted by both an external Stat and the selected
#'   Geom raises an error. For example, name a custom Stat's search radius
#'   `radius` to use it alongside a column Geom's `width`.
#' @section Interval coverage:
#' Supply one inclusive interval per row with seq_id, start and end. Prepare
#' these standard columns before adding the layer. Supply the
#' observation table to the layer. Compound features can declare their actual
#' intervals in `segments`. Each accession or focused window
#' starts at position 1. With binwidth 4, bins are 1-4, 5-8 and so on.
#' The final bin uses its actual length. Cross-bin intervals contribute only
#' their intersection with each bin. Missing endpoints are errors. The default
#' bounds policy rejects out-of-range intervals; clip intersects them with the
#' sequence first. For grouped data, compute a complete grid per observed
#' group within each accession. Absent groups have no statistical rows.
#' Without grouping, windows on registered references with no intervals
#' have zero coverage. Explicit windows may overlap; see [stat_coverage()].
#'
#' The default height `after_stat(coverage)` is the fraction covered by the
#' union of intervals. `after_stat(mean_depth)` divides the sum of intersection
#' lengths by bin length, counting overlaps repeatedly. Other computed variables
#' are covered (distinct covered units), denominator (actual window length),
#' depth_sum (sum of intersection lengths), n_interval (intersecting input rows),
#' window_start and window_end (inclusive source coordinates). Empty bins have
#' zero values and an empty source_rows list element. Bars span the bin,
#' points/lines/steps use its centre, and `geom_track_interval()` fills the
#' full band without a numerical axis. `geom_track_tile()` has a numerical
#' height. Coverage always uses identity position: group fractions can
#' overlap and must not be stacked. Facet by group to compare them.
#' @return A ggplot2 track layer.
#' @section Track scales:
#' Add a continuous ggplot2 `scale_y_*()` after a numerical track to
#' configure its height. Limits use the scale's out-of-bounds policy.
#' Supply numeric limits when using a Stat that computes new values or
#' a Position that adjusts data. Use [add_track()] for multiple layers
#' on one band and [scale_for()] to select complete bands explicitly.
#' @export
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param shape Interval shape preset or a fixed point shape.
#' @param baseline Reference height for a filled track.
#' @param measure Optional name of the measured quantity.
#' @param closed Whether to close a line on a complete circular reference.
#' @param outline Which area borders to draw.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @param direction Step direction, one of hv, vh or mid.
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' gc_bins <- data.frame(seq_id = "A", pos = c(20, 50, 80), gc = c(.4, .5, .6))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   geom_track_col(aes(seq_id = seq_id, pos = pos, y = gc), data = gc_bins) +
#'   scale_y_continuous(limits = c(0, 1)) +
#'   coord_collinear()
geom_track <- function(mapping = NULL, data = NULL, stat = NULL, position = NULL, ...,
    location_type = NULL, geom = "point", track = NULL, bounds = "error", baseline = 0,
    measure = NULL, closed = FALSE, outline = "upper", direction = "hv", shape = NULL,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geoms <- c("point", "line", "path", "step", "col", "bar", "area", "tile", "interval",
    "ribbon", "rect", "segment", "linerange", "errorbar", "text")
  if (!is.character(geom) || length(geom) != 1L || !geom %in% geoms)
    ggchord_stop("geom_track(): unsupported geometry")
  dots <- ggchord_colour_dots(list(...), "geom_track()")
  if (geom == "step") dots$direction <- ggchord_match_choice(direction, c("hv", "vh", "mid"), "direction")
  if (geom != "step" && !missing(direction)) ggchord_stop("direction requires step geometry")
  if (geom == "point" && !is.null(shape)) dots$shape <- shape
  if (!is.null(shape) && !geom %in% c("point", "interval")) ggchord_stop("shape requires point or interval geometry")
  bounds <- ggchord_match_arg(bounds, c("error", "clip"))
  if (!is.null(location_type))
    location_type <- ggchord_location_type(location_type, geom %in% c("interval", "rect", "segment"))
  if (!is.logical(closed) || length(closed) != 1L || is.na(closed))
    ggchord_stop("geom_track(): closed must be TRUE or FALSE")
  if (!missing(closed) && !geom %in% c("line", "path"))
    ggchord_stop("geom_track(): only line and path support closing")
  if (!missing(baseline) && !geom %in% c("col", "bar", "area"))
    ggchord_stop("geom_track(): baseline requires col, bar or area")
  if (!missing(outline) && geom != "area")
    ggchord_stop("geom_track(): outline applies to area")
  if (geom == "interval" && !is.null(measure))
    ggchord_stop("geom_track_interval(): measure requires a numerical height")
  outline <- ggchord_match_arg(outline, c("upper", "both", "full"))
  dots[c("bounds", "baseline", "measure", "closed", "outline")] <- NULL
  if (geom == "interval")
    mapping <- ggchord_local_mapping(mapping, ggchord_slots$geom_track_interval, "geom_track_interval()")
  if (geom == "interval" && ggchord_identity_stat(stat %||% "identity")) {
    if (!ggchord_is_data_identity(position %||% "identity") ||
        any(c("x", "pos", "y", "ymin", "ymax", "height", "width") %in% c(names(mapping), names(dots))))
      ggchord_stop("geom_track_interval(): use interval endpoints and an identity position")
    l <- ggchord_track_layer("tile", mapping, data, track,
      "grey60", NA, 1, 0.2, 1, bounds, 0, FALSE, show.legend, inherit.aes,
      c(fill = FALSE, colour = FALSE, alpha = FALSE, linewidth = FALSE, linetype = FALSE),
      c(list(na.rm = na.rm), dots), id)
    l$ggchord_params$location_type <- location_type
    l$ggchord_params$interval_shape <- shape %||% "block"
    return(l)
  }
  interval <- geom == "interval"
  if (interval) geom <- "tile"
  stat <- stat %||% if (geom == "bar") "count" else "identity"
  stats <- c(identity = "StatIdentity", count = "StatCount", bin = "StatBin",
    summary = "StatSummary", smooth = "StatSmooth", density = "StatDensity", ecdf = "StatEcdf")
  custom_stat <- NULL
  if (inherits(stat, "Stat")) {
    builtin <- names(stats)[vapply(stats, function(name)
      identical(stat, getExportedValue("ggplot2", name)), logical(1))]
    if (!length(builtin)) custom_stat <- stat
    stat <- if (length(builtin)) builtin else "custom"
  }
  if (!is.character(stat) || length(stat) != 1L ||
      (!stat %in% c(names(stats), "coverage") && is.null(custom_stat)))
    ggchord_stop("geom_track(): use a ggplot2 Stat object or a supported statistic name")
  position <- position %||% if (stat != "coverage" && geom %in% c("bar", "col", "area"))
    "stack" else "identity"
  estimates <- list(smooth = c("line", "path", "point"),
    density = c("line", "path", "point", "area"), ecdf = c("line", "path", "point", "step"))
  if (ggchord_local_position(position))
    ggchord_stop("geom_track(): position adjusts source data; use feature placement on a feature layer")
  identity_position <- ggchord_is_data_identity(position)
  if (stat %in% names(estimates) && (!geom %in% estimates[[stat]] || !identity_position))
    ggchord_stop("geom_track(): ", stat, " requires position='identity' and geom in ", paste(estimates[[stat]], collapse = ", "))
  fixed <- character()
  if (length(dots)) {
    # Resolve the source layer's Geom, Stat and Position just as ggplot2 will
    # for its build. Coverage consumes its public windows before that build.
    receiver_stat <- if (stat == "coverage") StatGgchordCoverage else custom_stat %||% stat
    geom_aesthetics <- ggchord_check_geom_params(dots, geom, "geom_track()", position, receiver_stat,
      extra = if (stat == "coverage") c("binwidth", "windows", "empty_domain"))
    names(dots) <- ggplot2::standardise_aes_names(names(dots))
    fixed <- intersect(names(dots), geom_aesthetics)
  }
  if (interval && stat != "coverage")
    ggchord_stop("geom_track_interval(): this Stat does not supply source interval edges")
  if (stat == "coverage") {
    if (!identity_position)
      ggchord_stop("Coverage requires position='identity'; facet by group rather than stacking overlapping windows")
    width <- dots[["binwidth"]]
    windows <- dots[["windows"]]
    if (is.null(width) == is.null(windows))
      ggchord_stop("Coverage requires exactly one of binwidth or windows")
    if (!is.null(windows) && !is.data.frame(windows))
      ggchord_stop("Coverage windows must be a table of seq_id, start and end")
    if (!is.null(width) && (!is.numeric(width) || length(width) != 1L ||
        !is.finite(width) || width <= 0))
      ggchord_stop("Coverage requires a positive finite binwidth")
    conflict <- intersect(names(dots), c("width", "breaks", "bins", "boundary", "center", "closed", "pad", "weight", "sequence_length", "window_grid"))
    if (length(conflict)) ggchord_stop("Coverage window specification is incompatible with parameter: ", conflict[1L])
  }
  if (stat == "ecdf" && !identical(dots[["pad"]], FALSE))
    ggchord_stop("geom_track(stat='ecdf'): supply pad=FALSE; infinite ECDF anchors are not source coordinates")
  if (stat == "bin") {
    bins_val <- dots[["bins"]]
    if (is.null(dots[["binwidth"]]) && is.null(dots[["breaks"]]) && is.null(bins_val))
      ggchord_stop("geom_track(stat='bin'): supply bins, binwidth, or breaks explicitly")
    if (!is.null(bins_val)) {
      if (!is.numeric(bins_val) || !length(bins_val) || any(!is.finite(bins_val)) ||
          any(bins_val < 1 | bins_val != trunc(bins_val)))
        ggchord_stop("geom_track(stat='bin'): bins must be positive integer(s)")
      if (length(bins_val) > 1L) {
        bn <- names(bins_val)
        if (is.null(bn) || anyNA(bn) || any(!nzchar(bn)) || anyDuplicated(bn))
          ggchord_stop("geom_track(stat='bin'): multi-value bins must be uniquely named by seq_id")
      }
    }
  }
  if (!is.null(dots[["orientation"]]) && !identical(dots[["orientation"]],"x"))
    ggchord_stop("geom_track(): source position uses x; orientation='y' is unsupported")
  if (!is.null(dots[["size.unit"]]) && !identical(dots[["size.unit"]],"mm"))
    ggchord_stop("geom_track(): text size currently uses mm")
  if (!is.null(dots[["outline.type"]]) && !identical(dots[["outline.type"]],"full"))
    ggchord_stop("geom_track(): only full polygon outlines are supported")
  slots <- if (interval || identical(stat, "coverage")) ggchord_slots$geom_track_interval else
    if (identical(stat, "bin")) c("seq_id", "pos") else
    switch(geom,
      bar = c("seq_id", "pos"),
      ribbon = ggchord_slots$geom_track_ribbon,
      rect = ggchord_slots$geom_track_rect,
      segment = ggchord_slots$geom_track_segment,
      linerange = ggchord_slots$geom_track_linerange,
      errorbar = ggchord_slots$geom_track_errorbar,
      text = ggchord_slots$geom_track_text,
      c("seq_id", "pos", "y"))
  mapping <- ggchord_local_mapping(mapping, slots, "geom_track()", axes = TRUE) %||% aes()
  ggchord_fixed_conflict(mapping, fixed, "geom_track()")
  ggchord_validate_track_mapping(mapping)
  mapping[fixed] <- NULL
  dots$na.rm <- na.rm
  if (!is.numeric(baseline) || length(baseline) != 1L || !is.finite(baseline)) ggchord_stop("Track baseline must be finite")
  if (baseline != 0 && !identity_position)
    ggchord_stop("geom_track(): a nonzero baseline requires position='identity'")
  l <- ggchord_track_layer("line", NULL, data, track, "#86AFB9",
    if (geom %in% c("point", "line", "path", "step", "segment", "linerange", "errorbar", "text")) "#387D88" else NA,
    1, .4, 1, bounds, 0, FALSE, show.legend, FALSE,
    c(fill = FALSE, colour = FALSE, alpha = FALSE, linewidth = FALSE, linetype = FALSE), dots[intersect(c("key_glyph", "name"), names(dots))])
  l$layout <- dots[["layout"]]
  dots$layout <- NULL
  l$ggchord_params$id <- id
  l$ggchord_params$location_type <- location_type
  l$ggchord_params$native_geom <- geom
  l$ggchord_params$interval <- interval
  l$ggchord_params$closed <- closed
  l$ggchord_params$outline <- outline
  l$ggchord_params$native_stat <- stat
  l$ggchord_params$custom_stat <- custom_stat
  l$ggchord_params$measure <- ggchord_measure_name(measure)
  l$ggchord_params$native_position <- position
  l$ggchord_params$native_mapping <- mapping
  l$ggchord_params$native_params <- dots
  l$ggchord_params$fixed_aesthetics <- fixed
  l$geom$default_aes$fill <- "grey60"
  l$geom$default_aes$colour <- if (geom %in% c("point", "line", "path", "step", "segment", "linerange", "errorbar", "text")) "black" else NA
  l$geom$default_aes$linewidth <- if (geom %in% c("line", "path", "step", "segment", "linerange", "errorbar")) .5 else
    if (geom == "tile") .2 else .3
  l$geom$default_aes$size <- if (geom == "text") 3 else 1.5
  l$ggchord_params$native_inherit <- inherit.aes
  l$ggchord_params$baseline <- baseline
  l
}

#' Draw a track point layer
#' @export
#' @param mapping On a sequence backbone, map `aes(seq_id, pos, y)` (`aes(seq_id, pos)`
#'   for `geom_track_bar()`). On a grid, map `aes(pos = ..., y = ...)` for column
#'   tracks, `aes(seq_id = ..., y = ...)` for row tracks, or `aes(seq_id, pos, y)`
#'   for cell tracks. Use [layout_track()] to choose placement.
#'   Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param measure Optional name of the measured quantity.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_point(aes(seq_id = seq_id, pos = pos, y = value), data = signal, size = 2) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_point <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "point", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track line layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param measure Optional name of the measured quantity.
#' @param closed Whether to close a line on a complete circular reference.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_line <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, closed = FALSE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "line", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, closed = closed, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track path layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param measure Optional name of the measured quantity.
#' @param closed Whether to close a line on a complete circular reference.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_path(aes(seq_id = seq_id, pos = pos, y = value), data = signal) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_path <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, closed = FALSE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "path", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, closed = closed, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track step layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param measure Optional name of the measured quantity.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @param direction Step direction, one of hv, vh or mid.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_step(aes(seq_id = seq_id, pos = pos, y = value), data = signal, direction = "hv") +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_step <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, direction = "hv", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "step", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds, direction = direction,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track col layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position `NULL` uses stacking except for `stat = "coverage"`, which
#'   requires identity placement. Pass `"identity"` for unstacked marks.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param baseline Reference height for a filled track.
#' @param measure Optional name of the measured quantity.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_col(aes(seq_id = seq_id, pos = pos, y = value), data = signal, width = 40) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_col <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, track = NULL, bounds = "error", baseline = 0, measure = NULL,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "col", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, baseline = baseline, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track bar layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default, `"count"`,
#'   counts observations at each source position within each group.
#' @param position `NULL` uses stacking except for `stat = "coverage"`, which
#'   requires identity placement. Pass `"identity"` for unstacked marks.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param baseline Reference height for a filled track.
#' @param measure Optional name of the measured quantity.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_bar(aes(seq_id = seq_id, pos = pos), data = signal, width = 40) +
#'   scale_y_continuous(name = "Count") +
#'   coord_collinear()
geom_track_bar <- function(mapping = NULL, data = NULL, stat = "count", position = NULL, ...,
    location_type = NULL, track = NULL, bounds = "error", baseline = 0, measure = NULL,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "bar", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, baseline = baseline, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track area layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position `NULL` uses stacking except for `stat = "coverage"`, which
#'   requires identity placement. Pass `"identity"` for unstacked marks.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param baseline Reference height for a filled track.
#' @param measure Optional name of the measured quantity.
#' @param outline Which area borders to draw.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_area(
#'     aes(seq_id = seq_id, pos = pos, y = value),
#'     data = signal, position = "identity"
#'   ) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_area <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, track = NULL, bounds = "error", baseline = 0, measure = NULL,
    outline = "upper", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "area", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, baseline = baseline, measure = measure, outline = outline, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track tile layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param measure Optional name of the measured quantity.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_tile(
#'     aes(seq_id = seq_id, pos = pos, y = value, fill = value),
#'     data = signal, width = 40, height = 0.5
#'   ) +
#'   scale_y_continuous(name = "Signal") +
#'   coord_collinear()
geom_track_tile <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "tile", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a track interval layer
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Track observation table, or a function returning it. Numerical measurements use source positions and values.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param track ID of the physical band. Omit to create an individual band.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Numerical tracks use `x` in sequence units and `y` in measurement units. Map both axes explicitly for measured observations. An interval fills the band across `start` and `end` without training a numerical height. Track bands set geometry in millimetres.
#' @param location_type Source cell anchor. Use start, center or end, or two anchors for intervals.
#' @param shape Interval shape preset or a fixed point shape.
#' @param bounds Reject out-of-range coordinates or clip to the reference.
#' @examples
#' library(ggplot2)
#'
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
#' states <- genes[c("seq_id", "start", "end", "type")]
#'
#' gene_colours <- c(CDS = "#187B77", tRNA = "#CC7D3A")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_interval(aes(seq_id = seq_id, start = start, end = end, fill = type), data = states) +
#'   scale_fill_manual(values = gene_colours) +
#'   coord_collinear()
geom_track_interval <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    shape = "block", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "interval", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, shape = shape, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a quantitative track ribbon layer
#'
#' Maps a continuous lower (`ymin`) and upper (`ymax`) envelope along `pos`
#' inside a quantitative track band, such as confidence or dispersion intervals.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' band <- data.frame(
#'   seq_id = "A", pos = c(10, 50, 90),
#'   lo = c(0.2, 0.4, 0.3), hi = c(0.5, 0.8, 0.6)
#' )
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_ribbon(
#'     aes(seq_id = seq_id, pos = pos, ymin = lo, ymax = hi),
#'     data = band, fill = "#0F766E", alpha = 0.35
#'   ) +
#'   coord_collinear()
geom_track_ribbon <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "ribbon", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a quantitative track rectangle layer
#'
#' Maps explicit sequence interval endpoints (`start`, `end`) and quantitative
#' vertical bounds (`ymin`, `ymax`) inside a track band.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' boxes <- data.frame(
#'   seq_id = "A", start = c(10, 55), end = c(40, 85),
#'   ymin = c(0.1, 0.4), ymax = c(0.6, 0.9)
#' )
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_rect(
#'     aes(seq_id = seq_id, start = start, end = end, ymin = ymin, ymax = ymax),
#'     data = boxes, fill = "#2B6CB0", alpha = 0.5
#'   ) +
#'   coord_collinear()
geom_track_rect <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "rect", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a quantitative track segment layer
#'
#' Maps sequence endpoints (`start`, `end` or `pos`, `xend`) and numeric values
#' (`y`, optional `yend` defaulting to `y`) for piecewise segments, threshold
#' lines, or quantitative lollipop stems inside a track band.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' segs <- data.frame(seq_id = "A", start = c(1, 51), end = c(50, 100), y = c(0.2, 0.8))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_segment(
#'     aes(seq_id = seq_id, start = start, end = end, y = y),
#'     data = segs, colour = "#C53030", linewidth = 0.8
#'   ) +
#'   coord_collinear()
geom_track_segment <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "segment", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a quantitative track linerange layer
#'
#' Draws vertical numeric intervals from `ymin` to `ymax` at each `pos`.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' rng <- data.frame(seq_id = "A", pos = c(20, 50, 80), lo = c(0.1, 0.3, 0.2), hi = c(0.5, 0.9, 0.7))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_linerange(
#'     aes(seq_id = seq_id, pos = pos, ymin = lo, ymax = hi),
#'     data = rng, colour = "#1E293B"
#'   ) +
#'   coord_collinear()
geom_track_linerange <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "linerange", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw a quantitative track errorbar layer
#'
#' Draws vertical error bars with horizontal end caps from `ymin` to `ymax` at each `pos`.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' err <- data.frame(seq_id = "A", pos = c(20, 50, 80), lo = c(0.2, 0.4, 0.3), hi = c(0.6, 0.9, 0.7))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_errorbar(
#'     aes(seq_id = seq_id, pos = pos, ymin = lo, ymax = hi),
#'     data = err, width = 6, colour = "#1E293B"
#'   ) +
#'   coord_collinear()
geom_track_errorbar <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "errorbar", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw numeric text annotations inside a track band
#'
#' Places text labels directly at `(pos, y)` coordinates inside a quantitative track band.
#' @inheritParams geom_track_line
#' @return A ggplot2 layer for addition to a plot.
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = "A", length = 100)
#' pts <- data.frame(seq_id = "A", pos = c(25, 75), val = c(0.4, 0.85), tag = c("p1", "peak"))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_track_point(aes(seq_id = seq_id, pos = pos, y = val), data = pts) +
#'   geom_track_text(
#'     aes(seq_id = seq_id, pos = pos, y = val, label = tag),
#'     data = pts, vjust = -0.8, size = 3
#'   ) +
#'   scale_y_continuous(limits = c(0, 1.1)) +
#'   coord_collinear()
geom_track_text <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, track = NULL, bounds = "error",
    measure = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(),
    dots = if ("n" %in% ...names()) ggchord_track_stat_n_argument(stat) else character())
  geom_track(mapping, data, geom = "text", stat = stat, position = position,
    track = track, ...,
    location_type = location_type, measure = measure, bounds = bounds,
    na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

ggchord_validate_track_mapping <- function(mapping) {
  aliases <- intersect(names(mapping), c("x", "track_value", "track_fill", "track_colour"))
  if (length(aliases))
    ggchord_stop("Track mappings use seq_id, pos, y, fill and colour; unsupported role ", aliases[1L])
  invisible(NULL)
}
