ggchord_label_integer <- function(value, name, minimum = 1, infinite = FALSE) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value < minimum ||
      (!is.finite(value) && !infinite) || value != floor(value))
    ggchord_stop(name, " must be a whole number >= ", minimum)
  value
}

#' Declare fixed label placement
#' @export
#' @param orientation Text orientation relative to the reference path or the canvas. Use
#'   `"tangent"` along the path or `"normal"` perpendicular to it.
#' @param side Side of the local reference path, `"positive"` or `"negative"`.
#'   Supply one value, values in display order, or values named by reference
#'   or instance (the instance takes precedence). On fixed feature labels
#'   `+` and `-` keys follow the biological strand even on a reversed view.
#'   Unspecified entries use `"positive"`.
#' @param offset Physical distance from the anchor in millimetres. Name values by
#'   reference or display instance. Fixed feature labels can also use strand keys.
#' @param offset_along Signed displacement in millimetres along the reference path.
#'   The matching rules are the same as for `offset`.
#' @param overlap Use `"allow"` for intentional overlap between consenting
#'   labels or `"hide"` to hide lower-priority conflicting labels.
#' @param fit Whether and how to fit text to available space.
#' @param wrap Optional text wrapping specification.
#' @return A placement declaration for compatible ggchord layers.
#' @details Layout policies arrange text in physical units while preserving the entity and its anchor. Supply the resulting declaration to a label geometry.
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
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes, id = "genes"
#'   ) +
#'   geom_feature_label(
#'     aes(label = label), layer = "genes",
#'     label_layout = label_layout_fixed(
#'       orientation = "horizontal", side = c("+" = "positive", "-" = "negative"),
#'       offset = 6
#'     )
#'   ) +
#'   coord_collinear(fit = "labels")
label_layout_fixed <- function(orientation = "feature", side = "positive", offset = 1,
    offset_along = 0, overlap = "allow", fit = "none", wrap = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(names(orientation))) ggchord_position_keys(orientation, "label_layout_fixed(orientation)")
  orient_choices <- c("feature", "tangent", "normal", "horizontal", "vertical")
  if (is.list(orientation)) {
    if (!length(orientation)) ggchord_stop("label_layout_fixed(orientation): expected at least one value")
    orientation <- lapply(orientation, function(v) {
      if (!is.character(v) || !length(v) || anyNA(v) || any(!nzchar(v)))
        ggchord_stop("label_layout_fixed(orientation): use one or more of ", paste(orient_choices, collapse = ", "))
      if (!is.null(names(v))) ggchord_position_keys(v, "label_layout_fixed(orientation)")
      setNames(vapply(v, ggchord_match_arg, character(1),
        choices = orient_choices, USE.NAMES = FALSE), names(v))
    })
  } else {
    if (!is.character(orientation) || !length(orientation) || anyNA(orientation) || any(!nzchar(orientation)))
      ggchord_stop("label_layout_fixed(orientation): use one or more of ", paste(orient_choices, collapse = ", "))
    orientation <- setNames(vapply(orientation, ggchord_match_arg, character(1),
      choices = orient_choices, USE.NAMES = FALSE), names(orientation))
  }
  side <- ggchord_fixed_label_side(side)
  overlap <- ggchord_match_arg(overlap, c("hide", "allow"))
  fit <- ggchord_match_arg(fit, c("none", "wrap"))
  if (!is.null(wrap)) {
    if (fit != "wrap") ggchord_stop("wrap requires fit = 'wrap'")
    wrap <- ggchord_label_integer(wrap, "wrap")
  }
  structure(list(orientation = orientation, side = side, overlap = overlap,
    offset = ggchord_physical_mm(offset, "label offset", TRUE),
    along = ggchord_physical_mm(offset_along, "label along"), fit = fit, wrap = wrap),
    class = c("LabelLayoutFixed", "ggchord_label_layout"))
}

ggchord_fixed_label_side <- function(side) {
  if (!is.null(names(side))) ggchord_position_keys(side, "label_layout_fixed(side)")
  if (is.list(side)) {
    if (!length(side)) ggchord_stop("label_layout_fixed(side): expected at least one value")
    return(lapply(side, ggchord_fixed_label_side))
  }
  choices <- c("positive", "negative")
  if (is.null(side)) return(choices[1L])
  if (!is.character(side) || !length(side) || anyNA(side) || any(!nzchar(side)))
    ggchord_stop("label_layout_fixed(side): use 'positive' or 'negative'")
  setNames(vapply(side, ggchord_match_arg, character(1), choices = choices,
    USE.NAMES = FALSE), names(side))
}

#' Declare collision-aware label placement
#' @md
#' @export
#' @param region First region to search: `"on_feature"`, `"adjacent"`, `"inside"`
#'   or `"outside"`. The adjacent search is bounded around the source anchor.
#' @param fallback Additional regions to search in order.
#' @param arrangement Use `"local"` for bounded placements or `"columns"`
#'   for outside callouts. `"auto"` chooses a valid arrangement per region.
#'   Circular outside labels share ordered perimeter candidates, including
#'   side queues and local top or bottom fans.
#' @param orientation Text orientation relative to the reference path or the canvas.
#' @param side Side of the reference path on which to lay out labels.
#' @param offset Physical distance from the anchor in millimetres. Name values by
#'   reference or display instance to vary the initial search distance.
#' @param padding Minimum clearance around a label in millimetres.
#' @param fit Whether and how to fit text to available space.
#'   `"wrap"` and the default `"none"` keep the label size as supplied.
#'   `"shrink"` and `"wrap_shrink"` allow labels to shrink individually.
#' @param wrap Optional maximum line width in characters. Repelled labels
#'   can try shorter word-preserving line breaks within `max_lines` when
#'   the available physical space requires them.
#' @param max_lines Maximum number of lines after text wrapping.
#' @param min_text_size Minimum text size in policies that can shrink text.
#' @param overflow Use `"report"` to report unplaced requests,
#'   `"hide"` to authorize hiding, or `"overlap"` to permit text overlap
#'   when the other label also permits it.
#' @return A placement declaration for compatible ggchord layers.
#' @details Layout policies arrange text in physical units while preserving the entity and its anchor. Supply the resulting declaration to a label geometry.
#'   Automatic circular feature labels with `side = "both"` prefer the
#'   centre-facing side of their owner. The `"inside"` region still constrains
#'   the complete text footprint relative to the circular reference.
#'   A feature on a non-innermost plasmid lane can use its body and the
#'   adjacent inward gap in the declared order. The complete text must
#'   fit there. If it cannot, the body lanes can move farther apart and
#'   the labels are placed again before applying the overflow policy.
#'   Outside-first requests use the exterior queue. Crowded inward
#'   labels can slide along the arc. An automatic leader may turn once
#'   after a centre-facing segment if that improves the placement.
#'   Exterior automatic leaders also use at most one bend. Explicit
#'   direction, leader style and text fitting remain authoritative.
#'   Long automatic cut-site leaders can shorten within the perimeter
#'   queue while preserving the source anchor and the queue order.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_feature(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = subset(genes, seq_id == "A"), id = "features"
#'   ) +
#'   geom_feature_label(
#'     aes(label = label), layer = "features", outside_size = 3.3,
#'     label_layout = label_layout_repel(
#'       region = "outside", arrangement = "columns", padding = 1.5
#'     )
#'   ) +
#'   coord_circular(fit = "labels")
label_layout_repel <- function(region = "adjacent", fallback = character(), arrangement = "auto",
    orientation = "auto", side = "both", offset = 1, padding = 1, fit = "none", wrap = NULL,
    max_lines = 2, min_text_size = 1.5, overflow = "report") {

  ggchord_check_argument_names(sys.call(), sys.function())
  regions <- c("on_feature", "adjacent", "inside", "outside")
  region <- ggchord_match_arg(region, regions)
  if (!is.character(fallback) || any(!fallback %in% regions) ||
      anyDuplicated(c(region, fallback)))
    ggchord_stop("fallback must contain distinct regions and exclude the main region")
  arrangement <- ggchord_match_arg(arrangement, c("auto", "local", "columns"))
  if (arrangement == "columns" && any(c(region, fallback) != "outside"))
    ggchord_stop("arrangement = 'columns' supports only region = 'outside'")
  overflow <- ggchord_match_arg(overflow, c("report", "hide", "overlap"))
  orientation <- ggchord_match_arg(orientation, c("auto", "feature", "tangent", "horizontal", "vertical"))
  side <- ggchord_match_arg(side, c("both", "positive", "negative"))
  fit <- ggchord_match_arg(fit, c("none", "wrap", "shrink", "wrap_shrink"))
  if (!is.null(wrap)) {
    if (!fit %in% c("wrap", "wrap_shrink")) ggchord_stop("wrap requires a wrapping fit")
    wrap <- ggchord_label_integer(wrap, "wrap")
  }
  if (!missing(max_lines) && !fit %in% c("wrap", "wrap_shrink"))
    ggchord_stop("max_lines requires a wrapping fit")
  if (!missing(min_text_size) && !fit %in% c("shrink", "wrap_shrink"))
    ggchord_stop("min_text_size requires a shrinking fit")
  padding <- ggchord_physical_mm(padding, "label padding", TRUE)
  min_size <- ggchord_physical_mm(min_text_size, "minimum label size", TRUE)
  if (length(padding) != 1L || length(min_size) != 1L || min_size <= 0)
    ggchord_stop("Label padding and minimum size must be physical scalars")
  structure(list(region = region, fallback = fallback, arrangement = arrangement,
    orientation = orientation, side = side, overflow = overflow,
    offset = ggchord_physical_mm(offset, "label offset", TRUE), padding = padding,
    fit = fit, wrap = wrap, max_lines = ggchord_label_integer(max_lines, "max_lines"),
    min_size = min_size),
    class = c("LabelLayoutRepel", "ggchord_label_layout"))
}

GeomDomainLabel <- ggproto("GeomDomainLabel", ggplot2::GeomText,
  default_aes = utils::modifyList(ggplot2::GeomText$default_aes, ggplot2::aes(fill = NA)),
  optional_aes = c("xend", "yend", ".component", ".perimeter_callout",
    ".label_over_feature", ".arc_units", "enzyme_label", "coordinate_label",
    "label_order", "annotation_side", ".ggchord_composite_label", ".leader_crosses_backbone",
    ".leader_crosses_text", ".label_renderer", ".label_glyphs", ".label_leaders", ".prepared_size", "group"),
  extra_params = c("na.rm", "leader_style", "auto_contrast"),
  draw_panel = function(data, panel_params, coord, na.rm = FALSE,
      leader_style = list(), parse = FALSE, check_overlap = FALSE,
      auto_contrast = FALSE) {
    leader <- data[data$.component %in% c("leader", "repeat_bracket"), , drop = FALSE]
    labels <- data[data$.component == "text", , drop = FALSE]
    grobs <- list()
    if (nrow(leader)) {
      leader$linewidth <- leader_style$linewidth %||% .3
      type <- leader_style$linetype %||% "auto"
      leader$linetype <- if (identical(type, "auto"))
        ifelse(leader$.leader_crosses_backbone %in% TRUE |
          leader$.leader_crosses_text %in% TRUE, "dashed", "solid") else type
      leader$colour <- leader_style$colour %||% leader$colour
      leader$alpha <- leader_style$alpha %||% leader$alpha
      grobs[[1L]] <- ggplot2::GeomSegment$draw_panel(leader, panel_params, coord,
        na.rm = na.rm)
    }
    labels$size <- labels$.prepared_size
    boxed <- labels$.label_renderer %in% "box"
    if (auto_contrast) {
      over_feature <- (labels$.label_over_feature %||% FALSE) %in% TRUE &
        !is.na(labels$fill)
      labels$colour[over_feature] <- ggchord_contrast_colour(labels$fill[over_feature])
      labels$fill[boxed] <- ggchord_feature_callout_fill(labels$fill[boxed])
      labels$colour[boxed] <- ggchord_contrast_colour(labels$fill[boxed])
    }
    if (any(boxed)) {
      callouts <- labels[boxed, , drop = FALSE]
      callouts$linewidth <- .34
      callouts$linetype <- 1
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomLabel$draw_panel(
        callouts, panel_params, coord, parse = parse, na.rm = na.rm,
        label.padding = unit(.3, "mm"), label.r = unit(.2, "mm"),
        border.colour = "#514A43")
    }
    composite <- labels$.label_renderer %in% "site"
    if (any(composite)) {
      sites <- coord$transform(labels[composite, , drop = FALSE], panel_params)
      for (i in seq_len(nrow(sites))) {
        site <- sites[i, ]
        colour <- scales::alpha(site$colour, site$alpha)
        parts <- ggchord_site_label_parts(site$enzyme_label, site$coordinate_label,
          site$size, site$family, "bold", site$lineheight, colour)
        order <- if (site$label_order %in% "position_enzyme")
          c("coordinate", "enzyme") else c("enzyme", "coordinate")
        first <- parts[[order[1L]]]
        second <- parts[[order[2L]]]
        width <- grobWidth(first) + parts$gap + grobWidth(second)
        first$x <- unit(site$x, "native") - site$hjust * width
        second$x <- first$x + grobWidth(first) + parts$gap
        first$y <- second$y <- unit(site$y, "native")
        first$hjust <- second$hjust <- 0
        first$vjust <- second$vjust <- site$vjust
        grobs[[length(grobs) + 1L]] <- grobTree(first, second)
      }
    }
    arc <- labels$.label_renderer %in% "arc"
    for (i in which(arc)) {
      prepared <- labels$.label_glyphs[[i]]
      glyphs <- labels[rep(i, nrow(prepared)), , drop = FALSE]
      glyphs$x <- prepared$text_x
      glyphs$y <- prepared$text_y
      glyphs$angle <- prepared$text_angle
      glyphs$label <- prepared$text
      glyphs$hjust <- glyphs$vjust <- .5
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomText$draw_panel(
        glyphs, panel_params, coord, na.rm = na.rm)
    }
    plain <- !boxed & !arc & !composite
    if (any(plain)) grobs[[length(grobs) + 1L]] <- ggplot2::GeomText$draw_panel(
      labels[plain, , drop = FALSE], panel_params, coord, na.rm = na.rm,
      parse = parse, check_overlap = check_overlap)
    do.call(grobTree, grobs)
  }
)

ggchord_label_empty <- function() data.frame(
  x = numeric(), y = numeric(), xend = numeric(), yend = numeric(), label = character(),
  size = numeric(), angle = numeric(), source_row = integer(), seq_id = character(),
  .component = character(), .perimeter_callout = logical(), .label_over_feature = logical(),
  .arc_units = numeric(), enzyme_label = character(), coordinate_label = character(),
  label_order = character(), .leader_crosses_backbone = logical(),
  .ggchord_composite_label = logical(),
  annotation_side = character(), .leader_crosses_text = logical(),
  anchor_x = numeric(), anchor_y = numeric())

ggchord_prepare_label_theme <- function(plot) {
  geom <- plot$theme[["geom"]]
  if (!inherits(geom, "ggplot2::element_geom")) return(plot)
  explicit <- plot$ggchord$theme_explicit[["geom"]]
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "domain_label")) next
    params <- layer$ggchord_params
    mapping <- layer$ggchord_input_mapping
    if (!isTRUE(params$label_size_fixed) && is.null(mapping$size) &&
        inherits(explicit, "ggplot2::element_geom") && !is.null(explicit$fontsize))
      params$label_size <- geom$fontsize
    if (is.null(params$text_style$family) && is.null(mapping$family))
      params$text_style$family <- geom$family
    layer$ggchord_params <- params
  }
  plot
}

ggchord_domain_label <- function(mapping, data, stat, anchor_layer, anchor, position,
    label_layout, leader, kind, dots, na.rm, show.legend, inherit.aes, id,
    outside_size = NULL) {
  if (!inherits(label_layout, c("ggchord_label_layout", "waiver")))
    ggchord_stop("label_layout must be a label layout strategy")
  if (inherits(anchor_layer, "ggchord_auto_layer") &&
      ((!is.null(data) && !is.data.frame(data)) || !is.null(position) ||
        !ggchord_identity_stat(stat))) {
    anchor_layer <- NULL
  }
  if (!is.null(anchor_layer) && !inherits(anchor_layer, "ggchord_auto_layer")) {
    ggchord_check_layer_id(anchor_layer)
    if (!is.null(position) || !ggchord_identity_stat(stat))
      ggchord_stop("Bound labels require an identity Stat and an unspecified Position")
  }
  declared_position <- position
  position <- ggchord_as_feature_position(position %||% "identity", "label position")
  if (ggchord_local_position(position) && !identical(position$strategy, "feature_offset"))
    ggchord_stop("An independent label may use identity or position_offset()")
  if (identical(anchor, "center") &&
      (inherits(label_layout, "LabelLayoutRepel") || ggchord_local_position(position)))
    ggchord_stop("A centre label requires a fixed strategy and identity Position")
  dots <- ggchord_colour_dots(dots, "label layer")
  leader <- ggchord_match_arg(leader, c("auto", "none", "straight", "elbow"))
  if (anchor == "center" && leader %in% c("straight", "elbow"))
    ggchord_stop("A centre label has no reference path anchor for a leader")
  leader_names <- c("segment_colour", "segment_linewidth", "segment_linetype", "segment_alpha")
  leader_style <- dots[intersect(names(dots), leader_names)]
  names(leader_style) <- sub("^segment_", "", names(leader_style))
  dots[leader_names] <- NULL
  if (isTRUE(dots[["check_overlap"]]))
    ggchord_stop("Use the label layout to select a text overlap policy")
  ggchord_check_geom_params(dots, GeomDomainLabel, "label layer", stat = stat)
  parameters <- ggchord_split_source_stat(stat, dots, GeomDomainLabel)
  initial_size <- dots[["size"]] %||% if (kind == "sequence") 3.5 else 3
  if (!is.null(outside_size)) {
    outside_size <- ggchord_physical_mm(outside_size, "outside_size")
    if (!is.numeric(outside_size) || length(outside_size) != 1L || outside_size <= 0)
      ggchord_stop("outside_size must be one positive physical size")
    if (!is.null(mapping$size)) ggchord_stop("outside_size conflicts with mapped size")
  }
  geom_parameters <- parameters$geom
  # All physical styles have already been resolved on the candidate rows.
  geom_parameters[c("size", "angle", "hjust", "vjust", "family", "fontface", "lineheight")] <- NULL
  layer <- ggplot2::layer(
    data = ggchord_label_empty(), mapping = aes(
      x = x, y = y, xend = xend, yend = yend, label = label,
      size = I(size), .prepared_size = I(size), angle = I(angle), hjust = I(hjust), vjust = I(vjust),
      family = I(family), fontface = I(fontface), lineheight = I(lineheight),
      .label_renderer = I(.label_renderer), .label_glyphs = I(.label_glyphs),
      .label_leaders = I(.label_leaders),
      .component = I(.component), .perimeter_callout = I(.perimeter_callout),
      .label_over_feature = I(.label_over_feature), .arc_units = I(.arc_units),
      enzyme_label = I(enzyme_label), coordinate_label = I(coordinate_label),
      label_order = I(label_order), annotation_side = I(annotation_side),
      .ggchord_composite_label = I(.ggchord_composite_label),
      .leader_crosses_backbone = I(.leader_crosses_backbone),
      .leader_crosses_text = I(.leader_crosses_text)),
    geom = GeomDomainLabel, stat = "identity", position = "identity", inherit.aes = inherit.aes,
    show.legend = show.legend, check.aes = FALSE, check.param = FALSE,
    params = c(list(na.rm = na.rm, leader_style = leader_style), geom_parameters)
  )
  layer$ggchord_type <- "domain_label"
  layer$ggchord_params <- list(id = id, type = "domain_label", label_kind = kind, anchor = anchor,
    anchor_layer = anchor_layer, label_layout = label_layout, leader = leader, feature_position = position,
    declared_label_position = declared_position, outside_size = outside_size,
    source_stat = parameters$stat, physical_layout = TRUE, label_size = initial_size,
    label_size_fixed = !is.null(dots[["size"]]),
    text_style = dots[intersect(names(dots), c("angle", "hjust", "vjust",
      "family", "fontface", "lineheight"))])
  roles <- switch(kind,
    sequence = c("seq_id", "label", "ring_id", "instance_id"),
    feature = c("seq_id", "start", "end", "pos", "strand", "cut_top", "cut_bottom",
      "label", "entity_id", "feature_id", "site_id", "pair_member", "ring_id", "instance_id"),
    site = c("seq_id", "pos", "boundary", "boundary2", "start", "end", "label",
      "entity_id", "feature_id", "site_id", "pair_member", "ring_id", "instance_id"))
  ggchord_capture_layer_input(layer, data, mapping, union(roles,
    c("angle", "hjust", "vjust", "family", "fontface", "lineheight")))
}

#' Label source annotations
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional label table or function. With a bound anchor, the default data consists of the target entities.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param location_type Address convention for an independent label.
#' @param pair_member Select the first or second member of a pair.
#' @param layer Use [auto_layer()] to follow the unique compatible layer, a layer ID to select a target, or `NULL` for independent labels.
#' @param anchor Position on the entity or reference path that anchors the text.
#' @param position For a bound label, leave unset to inherit the feature's
#'   position. An independent label can use identity or `position_offset()`
#'   to place its anchor (passing a fixed mm distance or a column name/expression
#'   to `position_offset(offset = ...)`).
#'   Use `label_layout` to move text relative to the anchor.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param outside_size Optional initial outside-candidate text size in millimetres
#'   or as an absolute grid unit. Incompatible with a mapped size.
#' @param repeats Use `"collect"` to label nearby, consecutive matching interval
#'   features on a circular lane once, with their count and a range bracket.
#'   The default `"individual"` labels each entity separately. Collective labels
#'   use the declared inside or outside regions of a repelled, bound feature
#'   layer. An obstructed bracket falls back to individual labels if every
#'   permitted side is blocked. The position export keeps each member and its
#'   anchor and reports `collective_id`, `collective_size` and `collective_label`.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Labels can follow interval, site or cut annotations. Supply a label
#' or a label mapping. The automatic anchor is the interval midpoint, the
#' directional head of a primer, or the source position of a site or cut.
#' A separate label table bound to a named layer can identify records by their
#' entity ID or by a matching source file and original row or feature number.
#' For circular features, mapping `fill` sets the background of an exterior
#' callout. Text uses a contrasting colour when `colour` is omitted.
#' Filled circular exterior labels have a visible outline. Circular
#' exterior feature labels use bold text by default. Set or
#' map `fontface` to override. Local inward labels can slide along an arc
#' or use a deeper text track. Automatic leaders stay on the feature's
#' radial line when it reaches a visible glyph, including off-centre glyphs.
#' Nearby inward callouts can adjust their arc positions and rows together
#' to keep text clear of other leaders.
#' Inward leaders that cross other label text are dashed. Automatic
#' leaders also use dashes when they cross their own backbone. Set
#' `segment_linetype` to override the automatic style.
#' Fixed layouts draw a leader when `leader` is set to `"straight"` or
#' `"elbow"`. Repelled layouts with `leader = "auto"` can route a leader
#' when the text leaves its anchor.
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
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes, id = "genes"
#'   ) +
#'   geom_feature_label(aes(label = label), layer = "genes") +
#'   coord_collinear(fit = "labels")
#'
#' repeats <- data.frame(seq_id = "p", start = c(10, 44, 78),
#'   end = c(28, 62, 96), strand = ".", label = "repeat")
#' ggchord(
#'   data.frame(seq_id = "p", length = 2400, topology = "circular"),
#'   aes(seq_id = seq_id, length = length, topology = topology)
#' ) +
#'   geom_feature(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = repeats, id = "features", position = position_lanes(side = "inside")
#'   ) +
#'   geom_feature_label(aes(label = label), layer = "features",
#'     repeats = "collect", label_layout = label_layout_repel(region = "inside")) +
#'   coord_circular()
geom_feature_label <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, layer = auto_layer(), pair_member = NULL, anchor = "auto",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL,
    repeats = "individual", na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  anchor <- ggchord_match_arg(anchor, c("auto", "center", "start", "end", "head", "tail"))
  if (anchor == "center") anchor <- "middle"
  repeats <- ggchord_match_arg(repeats, c("individual", "collect"))
  layer <- ggchord_domain_label(mapping, data, stat, layer, anchor, position,
    label_layout, leader, "feature", list(...), na.rm, show.legend, inherit.aes, id,
    outside_size = outside_size)
  layer$ggchord_params$repeats <- repeats
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- pair_member
  layer
}

#' Bind labels to a compatible target layer
#'
#' With the default anchor, gene, primer and site labels follow a single
#' gene, primer or site layer, respectively. Generic feature labels can
#' follow interval, site and cut layers, including genes, primers and regions.
#' Layer order is immaterial. When several targets qualify, give the intended
#' target an ID and pass that name as `layer`.
#' Label tables with their own coordinates, data callbacks, a non-identity
#' Stat or a Position make labels independent by default. A label table with
#' entity or source row keys can follow the unique compatible layer when it
#' omits coordinates. Use `layer = NULL` for independent labels.
#' @return A declaration resolved against the layers in the same plot.
#' @export
#' @examples
#' seqs <- data.frame(seq_id = "A", length = 1000)
#' genes <- data.frame(seq_id = "A", start = 100, end = 240,
#'   strand = "+", label = "g1")
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   geom_gene_label(aes(label = label)) +
#'   coord_collinear(fit = "labels")
auto_layer <- function() {

  structure(list(), class = "ggchord_auto_layer")
}

ggchord_resolve_auto_layers <- function(plot) {
  for (layer in plot$layers) {
    p <- layer$ggchord_params
    if (!inherits(p$anchor_layer, "ggchord_auto_layer")) next
    role <- p$anchor_role %||% p$label_kind
    input <- layer$ggchord_input_data
    fields <- names(layer$ggchord_input_mapping)
    coordinates <- (role %in% c("site", "feature") &&
        any(c("pos", ggchord_annotation_cut_columns) %in% fields)) ||
      (role != "site" && all(c("start", "end") %in% fields))
    independent <- "seq_id" %in% fields && coordinates
    if (!is.null(input)) {
      keyed <- !independent && NROW(input) > 0L && "seq_id" %in% fields &&
        (any(c("entity_id", "feature_id", "site_id") %in% fields) ||
          (any(c(".source_row", ".source_line", ".source_feature") %in% fields) &&
            any(!is.na(ggchord_annotation_source_files(input)))))
      if (!keyed) {
        layer$ggchord_params$anchor_layer <- NULL
        next
      }
    }
    candidates <- Filter(function(target) ggchord_is_label_target(target, role), plot$layers)
    ids <- vapply(candidates, function(target) target$ggchord_layer_id, character(1))
    if (length(ids) > 1L)
      ggchord_stop("Label layer '", layer$ggchord_layer_id, "' has multiple compatible ",
        role, " targets: ", paste(ids, collapse = ", "),
        ". Set layer to the intended ID, or supply data and layer = NULL.")
    if (!length(ids) && !independent && role != "sequence")
      ggchord_stop("Label layer '", layer$ggchord_layer_id, "' has no compatible ", role,
        " target. Add a target layer or supply independent label data.")
    layer$ggchord_params$anchor_layer <- if (length(ids)) ids[[1L]]
  }
  plot
}

ggchord_is_label_target <- function(layer, role) {
  if (role == "sequence") return(identical(layer$ggchord_type, "seq"))
  if (identical(layer$ggchord_type, "restriction_site"))
    return(role == "feature" || role == if (isTRUE(layer$ggchord_params$event)) "cuts" else "site")
  identical(layer$ggchord_type, "gene_poly") &&
    (role == "feature" || identical(layer$ggchord_params$feature_role, role))
}

# Bind to the requested layer's source/statistic before expanding either layer
# into display instances. The target geometry is joined after its own layout.
ggchord_bind_domain_labels <- function(plot) {
  ids <- vapply(plot$layers, function(layer) layer$ggchord_layer_id %||% "", character(1))
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    params <- layer$ggchord_params
    anchor <- params$anchor_layer
    if (!identical(params$type, "domain_label") || is.null(anchor)) next
    target <- match(anchor, ids)
    if (is.na(target) || !ggchord_is_label_target(plot$layers[[target]], params$anchor_role %||% params$label_kind))
      ggchord_stop("Label layer '", ids[i], "' requires a compatible anchor layer: ", anchor)
    if (!is.null(params$location_type))
      ggchord_stop("Bound labels inherit location_type from the target")
    original <- plot$layers[[target]]
    owner <- reconstruct_layer(original, original$data, mapping = original$mapping)
    owner$ggchord_input_transform <- NULL
    raw <- ggchord_layer_source(owner, ggchord_layer_fallback(owner, plot$ggchord$data))
    source <- ggchord_resolve_layer_input(owner, data = raw)
    layer$ggchord_params$anchor_data <- source
    layer$ggchord_params$anchor_component <- owner$ggchord_type
    layer$ggchord_params$anchor_role <- owner$ggchord_params$feature_role
    layer$ggchord_params$anchor_location <- owner$ggchord_params$annotation_location
    layer$ggchord_params$label_kind <- switch(owner$ggchord_type,
      seq = "sequence", restriction_site = "site", "feature")
    key <- owner$ggchord_params$annotation_source_key
    layer$ggchord_params$anchor_same_source <- is.null(layer$ggchord_input_data) ||
      (!is.null(key) && identical(key, params$annotation_source_key)) ||
      (!is.null(raw) && is_reference(layer$ggchord_input_data, raw))
    layer$ggchord_params$anchor_default_data <- is.null(layer$ggchord_input_data)
  }
  plot
}

ggchord_label_source_rows <- function(input, target, lhs, rhs) {
  fields <- intersect(c(".source_line", ".source_feature", ".source_row"),
    intersect(names(input), names(target)))
  declared <- function(data) {
    conversion <- attr(data, "ggchord_conversion", exact = TRUE)
    is.null(conversion) || isTRUE(conversion$source_row_declared)
  }
  if (!declared(input) || !declared(target)) fields <- setdiff(fields, ".source_row")
  key <- function(data, identity, field) {
    row <- data[[field]]
    if (!is.numeric(row)) return(rep(NA_character_, nrow(data)))
    id <- ggchord_annotation_key(data$seq_id, identity$namespace, row)
    id[is.na(identity$namespace) | !is.finite(row) | row < 1 | row != trunc(row)] <- NA_character_
    id
  }
  lapply(fields, function(field) {
    available <- key(target, rhs, field)
    list(query = key(input, lhs, field), index = split(seq_len(nrow(target)), available))
  })
}

ggchord_label_match <- function(input, target, kind, allow_row_match, location = NULL,
    cache = NULL) {
  location <- location %||% if (kind == "feature") "interval" else "site"
  # Anchor matching is entirely in source coordinates. Physical lane and
  # device refinements may reuse the same match, provided both complete
  # source tables and the matching contract are identical.
  entry <- if (!is.null(cache)) cache$label_match else NULL
  if (!is.null(entry) && identical(entry$input, input) &&
      identical(entry$target, target) && identical(entry$kind, kind) &&
      identical(entry$allow_row_match, allow_row_match) && identical(entry$location, location))
    return(entry$matched)
  lhs <- ggchord_annotation_identity(input, location, caller = "Label data")
  rhs <- ggchord_annotation_identity(target, location, caller = "Label target")
  keys <- ggchord_annotation_key(target$seq_id, rhs$key)
  reference_id <- ggchord_annotation_key(target$seq_id, rhs$id)
  by_id <- split(seq_len(nrow(target))[!is.na(rhs$id)], reference_id[!is.na(rhs$id)])
  alias_names <- intersect(unique(lhs$id_column), names(target))
  aliases <- setNames(vector("list", length(alias_names)), alias_names)
  for (column in alias_names) {
    value <- as.character(target[[column]])
    if (identical(value, rhs$id)) next
    present <- !is.na(value) & nzchar(value)
    if (!any(present)) next
    aliases[[column]] <- split(which(present),
      ggchord_annotation_key(target$seq_id[present], value[present]))
  }
  by_entity <- split(seq_len(nrow(target)), keys)
  by_source <- NULL
  source_rows <- function(i) {
    if (is.null(by_source)) by_source <<- ggchord_label_source_rows(input, target, lhs, rhs)
    all_matches <- lapply(by_source, function(source) {
      query <- source$query[i]
      if (!is.na(query)) source$index[[query]] %||% integer()
    })
    matches <- Filter(Negate(is.null), all_matches)
    if (length(matches)) Reduce(intersect, matches) else integer()
  }
  coordinates <- c("seq_id", ggchord_annotation_coordinates(location))
  numeric_coordinate <- function(value) {
    if (is.factor(value)) value <- as.character(value)
    suppressWarnings(as.numeric(value))
  }
  row_match <- allow_row_match && nrow(input) == nrow(target) &&
    all(coordinates %in% names(input)) &&
    identical(as.character(input$seq_id), as.character(target$seq_id)) &&
    all(vapply(coordinates[-1L], function(key) identical(
      numeric_coordinate(input[[key]]), numeric_coordinate(target[[key]])), logical(1)))
  matches <- lapply(seq_len(nrow(input)), function(i) {
    if (row_match && (is.na(lhs$id[i]) || lhs$ambiguous[i])) return(i)
    if (is.na(lhs$id[i])) {
      found <- source_rows(i)
      if (length(unique(keys[found])) == 1L) return(by_entity[[keys[found[1L]]]])
      if (length(found)) ggchord_stop("Ambiguous annotation source row for label row ", i)
      ggchord_stop("Supply a stable entity_id, feature_id, site_id or a matching source row to bind label row ", i)
    }
    key <- ggchord_annotation_key(input$seq_id[i], lhs$id[i])
    index <- aliases[[lhs$id_column[i]]] %||% by_id
    found <- index[[key]]
    if (!is.na(lhs$namespace[i])) {
      same <- found[rhs$namespace[found] %in% lhs$namespace[i]]
      found <- if (length(same)) same else found[is.na(rhs$namespace[found])]
    }
    if (!length(found)) ggchord_stop("No matching annotation entity for label row ", i, ": ", lhs$id[i])
    if (any(rhs$ambiguous[found]) || length(unique(keys[found])) != 1L) {
      specific <- intersect(found, source_rows(i))
      if (length(unique(keys[specific])) != 1L)
        ggchord_stop("Ambiguous annotation entity for label row ", i, ": ", lhs$id[i])
      found <- specific
    }
    by_entity[[keys[found[1L]]]]
  })
  matched <- vapply(matches, `[`, integer(1), 1L)
  if (any(lengths(matches) > 1L)) attr(matched, "entity_rows") <- matches
  attr(matched, "annotation_identity") <- rhs
  if (!is.null(cache)) cache$label_match <- list(input = input, target = target,
    kind = kind, allow_row_match = allow_row_match, location = location, matched = matched)
  matched
}

ggchord_label_kind <- function(params, input) {
  if (params$label_kind != "feature" || !is.null(params$anchor_component) || !NROW(input))
    return(params$label_kind)
  location <- ggchord_annotation_location(input, caller = "Feature label")
  if (location == "interval") "feature" else "site"
}

ggchord_feature_label_position <- function(source, lengths, anchor, strand, continuous = FALSE) {
  start <- source$start
  end <- source$end
  middle <- (start + end) / 2
  middle_on_seam <- logical(length(middle))
  wraps <- (source$cross_origin %||% source$crosses_origin) %in% TRUE
  cont_vec <- rep_len(as.logical(continuous), nrow(source))
  cell_vec <- ifelse(cont_vec, 0, 1)
  for (i in seq_len(nrow(source))) {
    segments <- source$segments[[i]]
    if (!is.data.frame(segments) || !nrow(segments)) next
    parts <- segments[!(segments$segment_type %||% "") %in% "gap", , drop = FALSE]
    if (!nrow(parts)) next
    cell_i <- cell_vec[i]; cont_i <- cont_vec[i]
    before <- which(parts$end == lengths[i])
    after <- which(parts$start == cell_i)
    circular_seam <- length(before) == 1L && length(after) == 1L && before != after &&
      (isTRUE(wraps[i]) || source$start[i] > source$end[i] ||
        ggchord_segments_cross_seam(parts, lengths[i], cont_i))
    order <- if (circular_seam) order(parts$segment_index %||% seq_len(nrow(parts))) else
      order(parts$start, parts$end)
    if (circular_seam && match(before, order) > match(after, order)) order <- rev(order)
    parts <- parts[order, , drop = FALSE]
    start[i] <- parts$start[1L]
    end[i] <- tail(parts$end, 1L)
    widths <- parts$end - parts$start + cell_i
    edges <- c(0, cumsum(widths))
    centre <- (tail(edges, 1L) - cell_i) / 2
    at <- min(nrow(parts), findInterval(centre, edges))
    halfway <- parts$start[at] + centre - edges[at]
    middle[i] <- min(parts$end[at], halfway)
    middle_on_seam[i] <- circular_seam && !cont_i && halfway == lengths[i] + 0.5
  }
  pos <- switch(anchor, start = start, end = end, middle = middle,
    head = ifelse(strand == "-", start, end),
    tail = ifelse(strand == "-", end, start))
  along <- ggchord_residue_center(pos, continuous = cont_vec)
  # Between the last and first residues, the physical midpoint is the seam.
  if (anchor == "middle") along[middle_on_seam] <- lengths[middle_on_seam]
  list(pos = pos, along = along)
}

ggchord_domain_leader_route <- function(attachment, box, units, elbow, shrink = 0) {
  if (!elbow) return(ggchord_inner_label_leader(attachment, box, units, shrink = shrink))
  # The text origin need not be the centre of the painted label. A bend
  # halfway to that origin can already cross the text, before the terminal
  # segment is clipped. Approach a visible face of the padded envelope.
  anchor <- c(attachment$anchor_x, attachment$anchor_y)
  lower <- c(min(box$xmin), min(box$ymin))
  upper <- c(max(box$xmax), max(box$ymax))
  gap <- pmax(lower - anchor, anchor - upper)
  if (all(gap <= 0)) {
    # Within a rotated envelope, clip to the actual oriented glyphs.
    return(ggchord_inner_label_leader(attachment, box, units, shrink = 0))
  }
  axis <- if (gap[1L] > 0) 1L else 2L
  bend <- (lower + upper) / 2
  sign <- if (anchor[axis] < lower[axis]) -1 else 1
  edge <- if (sign < 0) lower[axis] else upper[axis]
  bend[axis] <- edge + sign * min(gap[axis] / 2, .15 * units)
  first <- data.frame(x0 = anchor[1L], y0 = anchor[2L], x1 = bend[1L], y1 = bend[2L])
  attachment$anchor_x <- bend[1L]
  attachment$anchor_y <- bend[2L]
  attachment$text_x <- mean(c(lower[1L], upper[1L]))
  attachment$text_y <- mean(c(lower[2L], upper[2L]))
  rbind(first, ggchord_inner_label_leader(attachment, box, units, shrink = 0))
}
