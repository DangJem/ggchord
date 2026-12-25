# Role-specific scales for ggchord. Keeping roles separate lets one plot use
# independent sequence, ribbon, gene, feature and region scales without the
# usual fill/colour collisions.

#' @noRd
scale_seq_colour_manual <- function(..., values) {
  scale_colour_manual(..., values = values, aesthetics = "seq_colour")
}

#' @noRd
scale_seq_color_manual <- scale_seq_colour_manual

#' @noRd
scale_seq_ring_manual <- function(..., values, name = "Ring",
                                  limits = NULL, guide = "none") {
  if (!is.numeric(values) || length(values) == 0L || anyNA(values) ||
      any(!is.finite(values)) || any(values <= 0)) {
    ggchord_stop(
      "scale_seq_ring_manual(): values must be finite positive radii"
    )
  }
  if (is.null(limits) && !is.null(names(values))) limits <- names(values)
  discrete_scale(
    aesthetics = "seq_ring", palette = scales::manual_pal(values),
    ..., name = name, limits = limits, na.value = NA_real_, guide = guide
  )
}

#' @noRd
scale_ribbon_fill_stepsn <- function(
    ..., colours, values = NULL, colors,
    guide = ggplot2::guide_coloursteps(available_aes = "ribbon_fill")) {
  has_colours <- !missing(colours)
  has_colors <- !missing(colors)
  if (has_colours && has_colors)
    ggchord_stop("scale_ribbon_fill_stepsn(): use only one of colours and colors")
  if (!has_colours && !has_colors)
    ggchord_stop("scale_ribbon_fill_stepsn(): colours (or colors) is required")
  if (!has_colours) colours <- colors
  ggplot2::scale_fill_stepsn(
    ..., colours = colours, values = values, aesthetics = "ribbon_fill",
    guide = guide
  )
}

#' @noRd
scale_ribbon_fill_gradientn <- function(
    ..., colours, values = NULL, colors,
    guide = ggplot2::guide_colourbar(available_aes = "ribbon_fill")) {
  has_colours <- !missing(colours)
  has_colors <- !missing(colors)
  if (has_colours && has_colors)
    ggchord_stop("scale_ribbon_fill_gradientn(): use only one of colours and colors")
  if (!has_colours && !has_colors)
    ggchord_stop("scale_ribbon_fill_gradientn(): colours (or colors) is required")
  if (!has_colours) colours <- colors
  scale_fill_gradientn(
    ..., colours = colours, values = values, aesthetics = "ribbon_fill",
    guide = guide
  )
}

#' @noRd
scale_ribbon_fill_manual <- function(..., values) {
  scale_fill_manual(..., values = values, aesthetics = "ribbon_fill")
}

#' @noRd
scale_ribbon_fill_identity <- function(...) {
  scale_fill_identity(..., aesthetics = "ribbon_fill")
}

#' @noRd
scale_ribbon_alpha_continuous <- function(..., range = NULL) {
  # Older 4.0.x finds the default palette by aesthetic name, so an extension
  # role needs the same explicit fallback range as the native alpha scale.
  if (is.null(range) && !"fallback.palette" %in% names(formals(continuous_scale))) {
    range <- c(0.1, 1)
  }
  ggplot2::scale_alpha_continuous(
    ..., range = range, aesthetics = "ribbon_alpha"
  )
}

#' @noRd
scale_ribbon_alpha_manual <- function(..., values) {
  ggplot2::scale_alpha_manual(..., values = values, aesthetics = "ribbon_alpha")
}

#' @noRd
scale_ribbon_colour_manual <- function(..., values) {
  scale_colour_manual(
    ..., values = values, aesthetics = "ribbon_colour"
  )
}

#' @noRd
scale_ribbon_color_manual <- scale_ribbon_colour_manual

#' @noRd
scale_ribbon_linetype_manual <- function(..., values) {
  ggplot2::scale_linetype_manual(
    ..., values = values, aesthetics = "ribbon_linetype"
  )
}

#' @noRd
scale_gene_fill_manual <- function(..., values) {
  scale_fill_manual(..., values = values, aesthetics = "gene_fill")
}

#' @noRd
scale_feature_fill_manual <- function(..., values, limits = NULL) {
  if (is.null(limits) && !is.null(names(values))) limits <- names(values)
  out <- scale_fill_manual(..., values = values, limits = limits,
    aesthetics = "feature_fill")
  attr(out, "ggchord_scale_priority") <- 2L
  out
}

#' @noRd
scale_feature_shape_manual <- function(..., values, name = "Feature",
                                       limits = NULL, guide = "none") {
  if (!is.character(values) || length(values) == 0L || anyNA(values) ||
      any(!vapply(values, function(value)
        ggchord_parse_feature_shape(value)$name %in% ggchord_feature_shapes, logical(1)))) {
    ggchord_stop(
      "scale_feature_shape_manual(): values contain an unknown geometry"
    )
  }
  if (is.null(limits) && !is.null(names(values))) limits <- names(values)
  out <- discrete_scale(
    aesthetics = "feature_shape",
    palette = scales::manual_pal(values),
    ..., name = name, limits = limits, na.value = "arrow_block", guide = guide
  )
  attr(out, "ggchord_scale_priority") <- 2L
  out
}

#' Plasmid feature colours
#'
#' This dictionary uses lowercase keys for annotation types and display roles
#' such as `"reporter"`. Related types can share a colour. For names from an
#' annotation table, [pal_feature_type()] matches presets regardless of case
#' and preserves the input spelling. It also assigns colours to custom types.
#' To use a record's own colour, map its colour column to fill and add
#' [ggplot2::scale_fill_identity()].
#' @return A colour vector named by lowercase feature keys.
#' @export
pal_plasmid <- function() {
  c(
    cds="#993366", gene="#993366", resistance_gene="#CCFFCC",
    selection_marker="#CCFFCC", reporter="#05FD14",
    peptide="#CC99B2", tag="#CC99B2",
    promoter="#FFFFFF", rep_origin="#FFFF00", replication_origin="#FFFF00",
    ori="#FFFF00", origin="#FFFF00", primer_bind="#A020F0",
    primer="#A020F0", terminator="#FFFFFF", enhancer="#FFFFFF",
    protein_bind="#31849B", binding_site="#31849B", operator="#31849B",
    rbs="#A6ACB3", polya_signal="#A6ACB3", poly_a_signal="#A6ACB3",
    regulatory="#A6ACB3", ltr="#FFE4C4", repeat_region="#FFE4C4",
    misc_rna="#00CCFF", mcs="#99CCFF", misc_feature="#A6ACB3",
    exon="#B87396", intron="#AAB3C3",
    "5'utr"="#8EBEE0", five_prime_utr="#8EBEE0",
    "3'utr"="#74ABBF", three_prime_utr="#74ABBF",
    trna="#60BDAA", rrna="#43A6A1", ncrna="#85BCA8", mrna="#76A8C7",
    sig_peptide="#C49CB1", propeptide="#BB86A2", mat_peptide="#B37799",
    orit="#E5B655", misc_recomb="#D59768", mobile_element="#C79768",
    misc_signal="#A6ACB3", ribosome_binding_site="#A6ACB3",
    polya_site="#BBBDC9", stem_loop="#8CAA83",
    misc_binding="#49899A", source="#D3D5D7"
  )
}

#' Lighten a feature colour for an external callout
#' @noRd
ggchord_feature_callout_fill <- function(fill, luminance = .56) {
  fill <- as.character(fill)
  keys <- unique(fill)
  adjusted <- vapply(keys, function(value) {
    rgb <- tryCatch(
      col2rgb(value, alpha = TRUE)[, 1L] / 255,
      error = function(e) c(184, 189, 195, 255) / 255
    )
    brightness <- function(colour) {
      linear <- ifelse(colour <= .04045, colour / 12.92,
        ((colour + .055) / 1.055)^2.4)
      sum(linear * c(.2126, .7152, .0722))
    }
    # Preserve already light colours. Dark fills are mixed with just enough
    # white for readable dark callout text; one large fixed blend washed out
    # operators and reporter colours into nearly identical grey boxes.
    low <- 0
    high <- 1
    if (brightness(rgb[1:3]) < luminance) {
      for (i in seq_len(18L)) {
        amount <- (low + high) / 2
        mixed <- rgb[1:3] + (1 - rgb[1:3]) * amount
        if (brightness(mixed) < luminance) low <- amount else high <- amount
      }
    } else high <- 0
    mixed <- rgb[1:3] + (1 - rgb[1:3]) * high
    grDevices::rgb(mixed[1L], mixed[2L], mixed[3L], alpha = rgb[4L])
  }, character(1L), USE.NAMES = FALSE)
  adjusted[match(fill, keys)]
}

ggchord_contrast_colour <- function(fill) {
  fill <- as.character(fill)
  keys <- unique(fill)
  contrast <- vapply(keys, function(value) {
    rgb <- tryCatch(col2rgb(value)[, 1L] / 255,
      error = function(e) c(1, 1, 1))
    linear <- ifelse(rgb <= .04045, rgb / 12.92,
      ((rgb + .055) / 1.055)^2.4)
    if (sum(linear * c(.2126, .7152, .0722)) < .36) "#FFFFFF" else "#202020"
  }, character(1), USE.NAMES = FALSE)
  contrast[match(fill, keys)]
}

#' @noRd
scale_feature_fill_plasmid <- function(..., limits = NULL) {
  out <- discrete_scale(
    aesthetics = "feature_fill", palette = ggchord_feature_type_palette,
    ..., limits = limits, na.value = "#B8BDC3"
  )
  attr(out,"ggchord_scale_priority") <- 1L
  out
}

#' @noRd
scale_feature_shape_plasmid <- function(..., limits = NULL, guide = "none") {
  short <- shape_spec("arrow_block", head_length = 1)
  values <- c(
    CDS="arrow_block", gene="arrow_block", resistance_gene="arrow_block",
    selection_marker="arrow_block", reporter="arrow_block", peptide=short,
    tag=short,
    rep_origin="arrow_block", replication_origin="arrow_block", ori="arrow_block",
    promoter="arrow_block", primer_bind=short,
    primer=short, protein_bind="block", binding_site="block",
    operator="block", terminator="block", enhancer="block",
    regulatory=short, RBS="block", polyA_signal="block",
    poly_a_signal="block", LTR="block", repeat_region="block",
    misc_RNA="block", intron="capped_line", MCS="block", misc_feature="block"
  )
  if (is.null(limits)) limits <- names(values)
  out <- discrete_scale(
    aesthetics="feature_shape",palette=scales::manual_pal(values),
    ...,limits=limits,na.value="block",guide=guide
  )
  attr(out,"ggchord_scale_priority") <- 1L
  out
}

#' @noRd
scale_region_fill_manual <- function(..., values) {
  scale_fill_manual(..., values = values, aesthetics = "region_fill")
}

#' Configure a sequence position guide
#'
#' @param sequences Source accessions, or a list with source and instance IDs.
#' @param side Positive or negative side of a local reference path. For a
#'   shared ruler, positive selects the bottom or left and negative selects
#'   the top or right, unless `position` is set.
#' @param angle `"auto"` or a fixed label angle in degrees. A fixed angle
#'   requires `orientation = "auto"`.
#' @param check.overlap Whether to adjust crowded sequence-end labels and hide
#'   overlapping interior labels. Endpoints keep their ticks and values. On
#'   projected axes, competing endpoint labels can move along their own
#'   sequence paths. Set to `FALSE` to keep the original positions.
#' @param theme Optional local axis theme.
#' @param gap Distance from the reference path as a nonnegative absolute
#'   `grid::unit()`. `NULL` uses the coordinate's default (zero for circular
#'   maps and 0.8 mm elsewhere).
#' @param orientation `"auto"`, `"parallel"`, `"perpendicular"`, or
#'   `"horizontal"`. Automatic labels follow the reference path.
#' @param placement Draw a ruler on each selected reference (`"local"`) or
#'   one ruler per collinear panel (`"shared"`). Shared axes require straight
#'   references with the same coordinate origin, direction and scale.
#' @param position For a shared axis, `"bottom"` or `"top"` for horizontal
#'   paths, or `"left"` or `"right"` for vertical paths. The default uses `side`.
#' @return A guide for [scale_seq_continuous()].
#' @export
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   scale_seq_continuous(breaks = scales::breaks_width(200),
#'     guide = guide_seq_axis(sequences = "A", side = "negative",
#'       gap = grid::unit(1, "mm"), orientation = "horizontal",
#'       theme = theme(axis.text = element_text(size = 8)))) +
#'   coord_collinear()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   scale_seq_continuous(guide = guide_seq_axis(placement = "shared")) +
#'   coord_collinear()
guide_seq_axis <- function(sequences = NULL, side = "positive", angle = "auto",
    check.overlap = TRUE, theme = NULL, gap = NULL, orientation = "auto",
    placement = "local", position = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_check_axis_selection(sequences)
  side <- ggchord_match_choice(side, c("positive", "negative"), "side")
  placement <- ggchord_match_choice(placement, c("local", "shared"), "placement")
  if (!is.null(position)) {
    if (placement == "local") ggchord_stop("guide_seq_axis(): position requires placement = 'shared'")
    position <- ggchord_match_choice(position, c("bottom", "top", "left", "right"), "position")
  }
  if (placement == "shared" && !is.null(sequences))
    ggchord_stop("guide_seq_axis(): a shared axis applies to all references in the panel")
  if (!identical(angle, "auto") && (!is.numeric(angle) || length(angle) != 1L || !is.finite(angle)))
    ggchord_stop("angle must be 'auto' or finite degrees")
  orientation <- ggchord_match_choice(orientation,
    c("auto", "parallel", "perpendicular", "horizontal"), "orientation")
  if (is.numeric(angle) && orientation != "auto")
    ggchord_stop("guide_seq_axis(): use either a fixed angle or a named orientation")
  if (!is.null(gap)) ggchord_check_axis_unit(gap, "guide_seq_axis(): gap", nonnegative = TRUE)
  ggchord_check_axis_theme(theme, check.overlap)
  structure(list(sequences = sequences, side = side, angle = angle,
    check.overlap = check.overlap, theme = theme, gap = gap,
    orientation = orientation, placement = placement, position = position), class = "ggchord_seq_axis")
}

ggchord_shared_axis <- function(plot) {
  guide <- plot$scales$get_scales("seq_position")$ggchord_axis_guide
  if (!identical(guide$placement, "shared")) return(NULL)
  coord <- plot$coordinates
  if (!inherits(coord, "CoordCollinear") || isTRUE(coord$ggchord_radial) || isTRUE(coord$ggchord_sankey))
    ggchord_stop("guide_seq_axis(): placement = 'shared' requires coord_collinear()")
  sides <- if (identical(coord$collinear_seq_axis, "vertical")) c("left", "right") else c("bottom", "top")
  position <- guide$position %||% sides[if (guide$side == "negative") 2L else 1L]
  if (!position %in% sides) ggchord_stop("guide_seq_axis(): shared axis position must be ",
    paste(sides, collapse = " or "), " for these reference paths")
  list(position = position, outward = if (position == sides[1L]) -1 else 1)
}

ggchord_check_axis_selection <- function(selection) {
  if (is.null(selection) || identical(selection, character())) return(invisible(NULL))
  if (is.list(selection)) {
    if (is.null(names(selection)) || anyDuplicated(names(selection)) ||
        any(!names(selection) %in% c("source", "instance")))
      ggchord_stop("Axis selection accepts list(source = ..., instance = ...)")
    for (ids in selection) ggchord_id_vector(ids, "Guide sequences")
  } else ggchord_id_vector(selection, "Guide sequences")
}

ggchord_axis_selection <- function(selection, sources, instances = NULL) {
  if (is.null(selection)) return(NULL)
  source_ids <- instances$seq_id %||% sources
  keys <- instances$key %||% sources
  source <- if (is.list(selection)) selection$source else selection
  local <- if (is.list(selection)) selection$instance
  if (any(!source %in% source_ids) || any(!local %in% (instances$instance_id %||% keys)))
    ggchord_stop("Axis guide selects an unknown source or instance")
  keys[source_ids %in% source | (instances$instance_id %||% keys) %in% local]
}

ggchord_check_axis_theme <- function(theme, overlap) {
  if (!is.logical(overlap) || length(overlap) != 1L || is.na(overlap))
    ggchord_stop("check.overlap must be TRUE or FALSE")
  if (!is.null(theme) && (!inherits(theme, "theme") ||
      any(!names(theme) %in% c("axis.line", "axis.ticks", "axis.ticks.length", "axis.text", "axis.title"))))
    ggchord_stop("The local guide theme can set axis.line, axis.ticks, axis.ticks.length, axis.text and axis.title")
}

#' Define the linear scale for sequence positions
#'
#' Reference positions are one-based. Use [layout_sequences()] to choose
#' display windows. This scale sets sequence-path ticks and labels.
#'
#' @param name Optional axis title.
#' @param breaks,minor_breaks Position vectors, functions or named lists.
#' @param labels Labels or a labelling function, optionally by source or instance.
#' @param coordinates Use local or original source coordinates for axis labels.
#' @param guide A sequence axis guide or `"none"`.
#'   When omitted for a circular reference, ticks and labels face inward.
#' @return A domain scale for use with sequence-path coordinates.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   scale_seq_continuous(
#'     breaks = scales::breaks_width(200),
#'     labels = scales::label_number(suffix = " bp")
#'   ) + coord_collinear()
scale_seq_continuous <- function(name = ggplot2::waiver(), breaks = ggplot2::waiver(), minor_breaks = ggplot2::waiver(), labels = ggplot2::waiver(), coordinates = "local", guide = guide_seq_axis()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  guide_explicit <- !missing(guide)
  coordinates <- ggchord_match_choice(coordinates, c("local", "source"), "coordinates")
  if (!is.null(name) && !is_waiver(name) &&
      (!(is.character(name) || is.expression(name)) || length(name) != 1L ||
       (is.character(name) && is.na(name))))
    ggchord_stop("scale_seq_continuous(): name must be one title or NULL")
  if (identical(guide, "none")) guide <- guide_seq_axis(character())
  if (!inherits(guide, "ggchord_seq_axis")) ggchord_stop("Use guide_seq_axis() or 'none'")
  out <- continuous_scale("seq_position", palette = identity,
    name = name, breaks = if (is.list(breaks)) waiver() else breaks,
    minor_breaks = if (is.list(minor_breaks)) waiver() else minor_breaks,
    labels = if (is.list(labels)) waiver() else labels, guide = "none")
  out$ggchord_axis_spec <- list(breaks = breaks, minor_breaks = minor_breaks, labels = labels)
  out$ggchord_position_coordinates <- coordinates
  out$ggchord_axis_guide <- guide
  out$ggchord_axis_guide_explicit <- guide_explicit
  out$ggchord_axis_sequences <- guide$sequences
  out
}

ggchord_check_track_y_scale <- function(scale) {
  if (!inherits(scale, "ScaleContinuousPosition") ||
      !setequal(scale$aesthetics, scale_y_continuous()$aesthetics))
    ggchord_stop("Track Y requires a continuous ggplot2 scale_y_*()")
  if (!is.null(scale$secondary.axis) && !is_waiver(scale$secondary.axis))
    ggchord_stop("Track Y does not support secondary axes")
}

ggchord_track_y_scale <- function(plot, id) {
  plot$ggchord$scale_plan$y[[id]] %||% plot$ggchord$track_y_scales[[id]]
}

ggchord_prepare_position_scales <- function(plot) {
  if (isTRUE(plot$ggchord$position_scales_prepared)) return(plot)
  plot <- ggchord_prepare_track_layout(plot)
  pending <- plot$ggchord$position_scales
  explicit <- Filter(function(scope) isTRUE(scope$y), plot$ggchord$scoped_scales)
  if (isTRUE(plot$coordinates$ggchord_dotplot)) {
    if (length(explicit) || any(vapply(pending, function(x) !is.null(x$track), logical(1))))
      ggchord_stop("coord_dotplot(): Track Y scales require a sequence-path coordinate")
    if (length(pending)) {
      plot$scales <- plot$scales$clone()
      for (spec in pending) plot$scales$add(spec$scale)
    }
  } else {
    layers <- plot$layers
    numerical <- vapply(layers, function(l) identical(l$ggchord_type, "track") &&
      !identical(l$ggchord_params$track_kind, "tile") && !isTRUE(l$ggchord_params$interval), logical(1))
    owners <- vapply(layers, function(l) l$ggchord_params$track_id %||% "", character(1))
    assigned <- list()
    for (spec in pending) {
      if (is.null(spec$track)) {
        if ("x" %in% spec$scale$aesthetics)
          ggchord_stop("Use scale_seq_continuous() for the reference axis. Native X scales require coord_dotplot().")
        ggchord_stop("Add a numerical Track before scale_y_*() or select one with scale_for().")
      }
      if (!spec$track %in% owners[numerical])
        ggchord_stop("Track '", spec$track, "' has no numerical layers for a Y scale")
      if (!is.null(assigned[[spec$track]]))
        ggchord_stop("Track '", spec$track, "' already has a continuous Y scale")
      assigned[[spec$track]] <- list(scale = spec$scale, by = "shared", group = spec$track)
    }
    claimed <- names(assigned)
    for (scope in explicit) {
      if (scope$by == "ring" && !isTRUE(plot$coordinates$ggchord_circular))
        ggchord_stop("scale_for(): by = 'ring' requires coord_circular()")
      selected <- ggchord_scope_layers(plot, scope)
      if (!is.null(scope$layers) && !all(numerical[selected]))
        ggchord_stop("scale_for(): Y can target only complete numerical tracks")
      ids <- unique(owners[selected[numerical[selected]]])
      if (!length(ids) || (!is.null(scope$tracks) && !all(scope$tracks %in% ids)) ||
          any(!which(numerical & owners %in% ids) %in% selected))
        ggchord_stop("scale_for(): select every numerical layer of each target track")
      overlap <- intersect(claimed, ids)
      if (length(overlap)) ggchord_stop("scale_for(): track '", overlap[1L], "' already has a scoped Y scale")
      claimed <- c(claimed, ids)
      for (id in ids) assigned[[id]] <- list(scale = scope$scale, by = scope$by, group = ids)
    }
    plot$ggchord$track_y_scales <- lapply(assigned, function(spec) {
      ggchord_check_track_y_scale(spec$scale)
      sc <- spec$scale$clone()
      axis <- ggchord_track_axis_guide(sc$guide)
      sc$ggchord_track_axis <- axis$show
      sc$ggchord_track_axis_guide <- axis$guide
      sc$ggchord_facet_domain <- spec$by
      sc$ggchord_track_group <- spec$group
      sc
    })
  }
  plot$ggchord$scale_plan <- list(y = plot$ggchord$track_y_scales,
    owners = lapply(plot$ggchord$track_entries, `[[`, "members"),
    visual = ggchord_scale_scopes(plot))
  plot$ggchord$position_scales_prepared <- TRUE
  plot
}

#' Report shared numerical limits across independent plots
#'
#' @param plots A ggchord plot or a list of independent ggchord plots.
#' @param tracks IDs of numerical tracks present in every plot. Omit when each
#'   plot has just one numerical track.
#' @return A data frame of current limits, units and available measure evidence.
#' @export
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' p1 <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal) +
#'   coord_collinear()
#' signal2 <- transform(signal, value = value * 2)
#' p2 <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal2) +
#'   coord_collinear()
#' rng <- track_limits(list(first = p1, second = p2))
#' p1 + scale_y_continuous(limits = rng$limits[[1]])
#' p2 + scale_y_continuous(limits = rng$limits[[1]])
track_limits <- function(plots, tracks = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (inherits(plots, "ggchord_measured_layout"))
    return(ggchord_snapshot_track_ranges(plots, tracks, "1"))
  if (inherits(plots, "ggchord")) plots <- list(plots)
  if (!is.list(plots) || !length(plots) || !all(vapply(plots, inherits, logical(1), "ggchord")))
    ggchord_stop("track_limits(): supply independent ggchord plots")
  if (!is.null(tracks)) ggchord_id_vector(tracks, "tracks")
  labels <- names(plots) %||% as.character(seq_along(plots))
  labels[!nzchar(labels)] <- as.character(which(!nzchar(labels)))
  reports <- lapply(plots, function(plot) {
    if (inherits(plot$coordinates, "CoordGrid"))
      return(ggchord_grid_inputs(ggchord_render_plot_copy(plot)))
    plot <- ggchord_render_inputs(plot)
    plot <- ggchord_register_layers(plot)
    plot <- ggchord_prepare_position_scales(plot)
    plot <- ggchord_prepare_facet_sources(plot)
    ggchord_prepare_track_layers(plot)
  })
  owners_for <- function(plot, id) Filter(function(l)
    !identical(l$ggchord_params$track_kind, "tile") &&
      identical(l$ggchord_params$track_id, id), plot$layers)
  implicit <- is.null(tracks)
  if (implicit) {
    available <- lapply(reports, function(plot) names(plot$ggchord$track_quantities))
    if (any(lengths(available) != 1L)) ggchord_stop(
      "track_limits(): specify tracks. Available numerical tracks: ",
      paste(unique(unlist(available)), collapse = ", "))
    tracks <- available[[1L]]
  }
  compatible <- function(values, field) {
    known <- unique(values[!is.na(values)])
    if (length(known) > 1L) ggchord_stop("Incompatible track ", field)
    if (anyNA(values)) NA_character_ else known[1L]
  }
  do.call(rbind, lapply(tracks, function(id) {
    ranges <- lapply(reports, function(plot) {
      resolved <- if (implicit) names(plot$ggchord$track_quantities)[1L] else id
      owners <- owners_for(plot, resolved)
      if (!length(owners)) ggchord_stop("No numerical layer in track '", id,
        "'. Available tracks: ", paste(names(plot$ggchord$track_quantities), collapse = ", "))
      scales <- if (inherits(plot$coordinates, "CoordGrid")) {
        plot$ggchord$grid_track_domains[resolved]
      } else {
        group <- ggchord_track_y_scale(plot, resolved)$ggchord_track_group %||% resolved
        selected <- unlist(lapply(group, function(owner) owners_for(plot, owner)), recursive = FALSE)
        source <- lapply(selected, ggchord_resolve_layer_input)
        by <- ggchord_track_y_scale(plot, resolved)$ggchord_facet_domain
        panelwise <- isTRUE(by %in% c("panel", "ring"))
        panels <- if (panelwise) plot$ggchord$source_facet_setup$panels$PANEL
        train <- function(panel = NULL) {
          if (identical(by, "ring")) {
            part <- lapply(source, function(data) {
              if (!is.null(panel) && ".ggchord_stat_panel" %in% names(data))
                data <- data[data$.ggchord_stat_panel %in% panel, , drop = FALSE]
              data
            })
            keys <- unique(unlist(lapply(part, `[[`, "seq_id"), use.names = FALSE))
            return(ggchord_ring_domains(plot, selected, part, ggchord_track_rings(plot, keys))[[resolved]])
          }
          values <- Map(function(data, layer) {
            if (!is.null(panel) && ".ggchord_stat_panel" %in% names(data))
              data <- data[data$.ggchord_stat_panel %in% panel, , drop = FALSE]
            ggchord_track_domain_values(data, layer$ggchord_params)
          }, source, selected)
          ggchord_train_track_scale(plot, resolved, unlist(values, use.names = FALSE))
        }
        domains <- if (length(panels)) lapply(as.integer(panels), train) else list(train())
        if (identical(by, "ring")) do.call(c, domains) else domains
      }
      scales <- lapply(Filter(function(domain) domain$has_domain, scales), `[[`, "scale")
      if (!length(scales)) ggchord_stop("No numerical domain in track '", id, "'")
      sc <- scales[[1L]]
      fitted <- lapply(scales, function(scale) scale$get_transformation()$inverse(scale$get_limits()))
      measures <- vapply(owners, function(l) l$ggchord_params$measure %||% NA_character_, character(1))
      list(limits = range(unlist(fitted, use.names = FALSE)),
        transform = sc$get_transformation()$name,
        unit = sc$ggchord_track_unit %||% NA_character_, measure = compatible(measures, "measure"))
    })
    collect <- function(key) vapply(ranges, `[[`, character(1), key)
    compatible(collect("transform"), "transform")
    unit <- compatible(collect("unit"), "unit")
    measure <- compatible(collect("measure"), "measure")
    data.frame(track = id, limits = I(list(range(unlist(lapply(ranges, `[[`, "limits"))))),
      unit = unit, measure = measure, plots = I(list(labels)),
      status = if (is.na(measure) || is.na(unit)) "unknown" else "available")
  }))
}

# Axis selection changes decorations, never source sequence membership.
ggchord_filter_sequence_axes <- function(layout, selection = NULL) {
  seqs <- as.character(layout$seqs %||% character())
  if (!is.null(selection)) {
    if (!is.character(selection) || anyNA(selection) || any(!nzchar(selection)) ||
        anyDuplicated(selection)) ggchord_stop(
      "guide_seq_axis(): sequences must name distinct displayed sequence IDs")
    unknown <- setdiff(selection, seqs)
    if (length(unknown)) ggchord_stop(
      "guide_seq_axis(): unknown or undisplayed axis sequence ID(s): ",
      paste(unknown, collapse = ", "), "; focused/segmented views require window IDs")
    for (component in c("axis_lines", "axis_ticks")) {
      data <- layout[[component]]
      if (is.data.frame(data) && nrow(data) && "seq_id" %in% names(data)) {
        layout[[component]] <- data[data$seq_id %in% selection, , drop = FALSE]
      }
    }
  }
  layout$axis_selection <- data.frame(seq_id = seqs,
    selected = if (is.null(selection)) rep(TRUE, length(seqs)) else seqs %in% selection,
    stringsAsFactors = FALSE)
  layout
}
