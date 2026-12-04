#' Draw true aligned character cells
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param representation Draw text, filled tiles, or both.
#' @param overflow Hide text, use tile fallback, or report a failure if the character does not fit.
#' @param line_width Maximum number of displayed alignment columns per wrapped row.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Optional layer name for export. The native Cartesian character panel uses ordinary ggplot2 scales.
#' @return A ggplot2 layer for addition to a plot.
#' @section Coordinates:
#'   `ggchord(cells)` uses [ggplot2::coord_fixed()] with ratio 1. Columns run
#'   along x and sequences occupy rows on y. Add [ggplot2::coord_cartesian()]
#'   to let the panel stretch, or change the ratio with [ggplot2::coord_fixed()].
#'   The six ggchord sequence coordinates cannot draw this grid directly.
#'   For example, a gap occupies a column but has no position on a sequence
#'   path. Use [geom_site_label()] for a known letter at a source position.
#'   Use a separate registered alignment panel in Fusion to show consecutive
#'   letters alongside a sequence overview. A [coord_dotplot()] panel can be
#'   displayed alongside the alignment; its paired query and subject axes
#'   do not supply single-interval Fusion endpoints. For source queries and
#'   registration requirements, see [register_ggchord_alignment()].
#' @details A gap occupies one alignment column and has no source position.
#'   In a character panel started with [ggchord()], tiles use the declared
#'   alphabet palette when fill is unspecified and all rows share an alphabet.
#'   Default letters grow with the smaller cell dimension on the output device.
#'   Set or map `size` to choose a fixed physical size or a data-driven size.
#'   When a cell is too small for a legible letter, `overflow` controls the result.
#'   With a discrete colour or fill scale mapped directly to the label column,
#'   a visible legend displays the corresponding residue characters.
#' @examples
#' library(ggplot2)
#'
#' cells <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(cells) + geom_residue()
geom_residue <- function(mapping = NULL, data = NULL, representation = "tile_text",
    overflow = "tile", line_width = NULL, stat = "identity", position = "identity",
    ..., na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  representation <- ggchord_match_arg(representation, c("text", "tile", "tile_text"))
  overflow_supplied <- !missing(overflow)
  overflow <- ggchord_match_arg(overflow, c("tile", "hide", "error"))
  if (!ggchord_identity_stat(stat) || !ggchord_is_data_identity(position))
    ggchord_stop("geom_residue(): use identity Stat and Position")
  if (representation == "tile" && overflow_supplied)
    ggchord_stop("geom_residue(): overflow applies only when text is drawn")
  if (!is.null(line_width)) ggchord_label_integer(line_width, "line_width")
  dots <- ggchord_colour_dots(list(...), "geom_residue()")
  ggchord_residue_validate_styles(c(names(mapping), names(dots)), representation, overflow)
  ggchord_check_geom_params(dots, GeomResidue, "geom_residue()")
  layer <- ggplot2::layer(mapping = mapping, data = data, stat = "identity", geom = GeomResidue,
    position = "identity", show.legend = show.legend, inherit.aes = inherit.aes,
    params = c(list(representation = representation, overflow = overflow,
      line_width = line_width, na.rm = na.rm), dots))
  name <- ggchord_declared_id(id)
  if (!is.null(name)) layer <- layer_id(layer, name)
  ggproto("LayerResidue", layer,
    compute_aesthetics = function(self, data, plot) {
      coord <- plot$coordinates
      if (!inherits(coord, "CoordCartesian") || isTRUE(coord$ggchord_coord) ||
          isTRUE(coord$ggchord_dotplot))
        ggchord_stop("geom_residue(): aligned letters require a Cartesian character panel. ",
          "Start with ggchord(cells) + geom_residue(); put a sequence overview in a separate Fusion panel.")
      for (axis in c("x", "y")) {
        scale <- plot$scales$get_scales(axis)
        if (!is.null(scale) && !scale$is_discrete() &&
            !scale$get_transformation()$name %in% c("identity", "reverse"))
          ggchord_stop("geom_residue(): position scales must use identity or reverse transformations")
      }
      mapping <- self$computed_mapping
      fallback <- c(x = "alignment_column", y = "accver", label = "symbol")
      for (field in setdiff(names(fallback), names(mapping)))
        mapping[[field]] <- new_quosure(sym(fallback[[field]]), emptyenv())
      if (isTRUE(self$ggchord_default_residue_fill) && self$inherit.aes &&
          !is.null(plot$mapping$fill) && !is.null(mapping$fill))
        mapping$fill <- plot$mapping$fill
      if (!is.null(plot$ggchord_alignment) && is.null(self$aes_params$fill) &&
          !is.null(mapping$fill) && identical(ggchord_legend_variable(mapping$fill, "symbol"), "symbol") &&
          is.null(plot$scales$get_scales("fill"))) {
        alphabet <- unique(as.character(data$alphabet))
        if (length(alphabet) == 1L) plot$scales$add(scale_fill_residue(alphabet))
      }
      self$geom_params$auto_size <- !("size" %in% c(names(mapping), names(self$aes_params)))
      fixed <- intersect(names(self$aes_params), names(mapping))
      mapping[fixed] <- NULL
      ggchord_residue_validate_styles(c(names(mapping), names(self$aes_params)),
        representation, overflow)
      self$computed_mapping <- mapping
      value <- ggproto_parent(layer, self)$compute_aesthetics(data, plot)
      if (nrow(value)) {
        if (anyDuplicated(data.frame(PANEL = value$PANEL, x = value$x, y = value$y)))
          ggchord_stop("geom_residue(): one character is required per alignment cell")
        label <- as.character(value$label)
        bad <- !is.na(label) & (nchar(label) != 1L | grepl("[[:space:]]", label))
        if (any(bad))
          ggchord_stop("geom_residue(): each label must contain one residue or gap character")
        if (!is.null(data$is_gap) && !identical(as.logical(data$is_gap), label %in% c("-", ".")))
          ggchord_stop("geom_residue(): symbols conflict with gap metadata")
        if (!is.null(data$is_gap) && !is.null(data$source_position) &&
            any(data$is_gap & !is.na(data$source_position)))
          ggchord_stop("geom_residue(): gaps cannot have source positions")
      }
      if (!is.null(self$geom_params$line_width) && nrow(value)) {
        display <- ggchord_residue_wrap(value$x, value$y, self$geom_params$line_width)
        value$x <- display$column
        value$y <- display$row
        self$ggchord_residue_wrap <- list(origin = display$origin, width = self$geom_params$line_width)
      }
      value
    })
}

ggchord_residue_validate_styles <- function(styles, representation, overflow) {
  if (representation == "tile" &&
      any(c("colour", "size", "family", "fontface", "lineheight") %in% styles))
    ggchord_stop("geom_residue(): tile geometry does not use text styles")
  if (representation == "text" && overflow != "tile" &&
      any(c("fill", "cell_colour", "cell_linewidth") %in% styles))
    ggchord_stop("geom_residue(): text uses cell styles only with overflow = 'tile'")
}

#' Draw true alignment characters
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param overflow Hide text, use tile fallback, or report a failure if the character does not fit.
#' @param line_width Maximum number of displayed alignment columns per wrapped row.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Optional layer name for export. The native Cartesian character panel uses ordinary ggplot2 scales.
#' @return A ggplot2 layer for addition to a plot.
#' @inheritSection geom_residue Coordinates
#' @details Provide an aligned character table with source or alignment identity. Display wrapping does not change alignment columns, and a gap has no source position. Pair text and tiles explicitly with a residue fill scale when colour conveys alphabet symbols.
#'   With a discrete colour or fill scale mapped directly to the label column,
#'   a visible legend displays the corresponding residue characters.
#' @examples
#' library(ggplot2)
#'
#' cells <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(cells) + geom_residue_text()
geom_residue_text <- function(mapping = NULL, data = NULL, overflow = "hide",
    line_width = NULL, stat = "identity", position = "identity", ...,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  geom_residue(mapping, data, representation = "text", overflow = overflow,
    line_width = line_width, stat = stat, position = position, ...,
    na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
}

#' Draw true alignment cells as tiles
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param line_width Maximum number of displayed alignment columns per wrapped row.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position A compatible Position for placement of the layer geometry.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Optional layer name for export. The native Cartesian character panel uses ordinary ggplot2 scales.
#' @return A ggplot2 layer for addition to a plot.
#' @inheritSection geom_residue Coordinates
#' @details Provide an aligned character table with source or alignment identity. Display wrapping does not change alignment columns, and a gap has no source position. Pair text and tiles explicitly with a residue fill scale when colour conveys alphabet symbols.
#' @examples
#' library(ggplot2)
#'
#' cells <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(cells) + geom_residue_tile()
geom_residue_tile <- function(mapping = NULL, data = NULL, line_width = NULL,
    stat = "identity", position = "identity", ..., na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  if ("overflow" %in% names(list(...))) ggchord_stop("geom_residue_tile(): overflow applies to text")
  geom_residue(mapping, data, representation = "tile", line_width = line_width,
    stat = stat, position = position, ..., na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.LayerResidue <- function(object, plot, ...) {
  ggchord_local_console_errors()
  # Clone before supplying defaults: reusing a layer must not change its mapping.
  original <- object
  object <- ggproto(NULL, original)
  cells <- plot$ggchord_alignment
  if (!is.null(cells)) {
    styles <- c(names(object$mapping), names(object$aes_params),
      if (object$inherit.aes) names(plot$mapping))
    layer_data <- if (is_waiver(object$data)) cells else object$data
    paints_cells <- object$geom_params$representation != "text" || object$geom_params$overflow == "tile"
    if (paints_cells && !("fill" %in% styles) && is.data.frame(layer_data) &&
        "symbol" %in% names(layer_data) && length(unique(layer_data$alphabet)) == 1L) {
      object$mapping <- object$mapping %||% aes()
      object$mapping$fill <- aes(fill = symbol)$fill
      object$ggchord_default_residue_fill <- TRUE
    }
    if (is.null(object$geom_params$line_width)) {
      if (is.null(plot$labels$x)) plot <- plot + labs(x = "Alignment column")
      if (is.null(plot$scales$get_scales("x")))
        plot <- plot + scale_x_continuous(expand = expansion(add = .15))
    }
  }
  plot <- NextMethod()
  if (object$geom_params$representation != "tile" && !identical(object$show.legend, FALSE))
    plot$guides <- ggchord_residue_guides(plot$guides)
  if (!is.null(object$geom_params$line_width)) {
    y_scale <- plot$scales$get_scales("y")
    if (is.null(y_scale)) plot <- plot + ggplot2::scale_y_discrete() else
      if (!y_scale$is_discrete()) ggchord_stop("geom_residue(): line_width requires a discrete y scale")
    if (is.null(plot$scales$get_scales("x"))) {
      width <- object$geom_params$line_width
      plot <- plot + scale_x_continuous(expand = expansion(add = .5),
        breaks = function(limits) {
          breaks <- unique(c(1, pretty(c(1, min(width, limits[2L])))))
          breaks[breaks >= 1 & breaks <= width & breaks <= limits[2L]]
        })
    }
    if (is.null(plot$labels$x)) plot <- plot + labs(x = "Column within line")
    if (is.null(plot$labels$y)) plot <- plot + labs(y = NULL)
  }
  plot
}

ggchord_residue_guides <- function(guides) {
  if (isTRUE(guides$ggchord_residue_keys)) return(guides)
  ggproto(NULL, guides, ggchord_residue_keys = TRUE,
    merge = function(self) {
      # GuideLegend retains only the first scale's raw breaks after merging.
      breaks <- setNames(lapply(self$params, function(params) params$key$.value),
        self$aesthetics)
      self$guides <- lapply(self$guides, function(guide) {
        if (!inherits(guide, "GuideLegend")) return(guide)
        ggchord_residue_key_guide(guide, breaks)
      })
      ggproto_parent(guides, self)$merge()
    })
}

ggchord_residue_key_guide <- function(guide, breaks) {
  force(breaks)
  ggproto(NULL, guide, get_layer_key = function(params, layers, data, theme = NULL) {
    out <- guide$get_layer_key(params, layers, data, theme)
    channels <- intersect(params$aesthetic, c("colour", "fill"))
    if (!length(channels) || length(out$decor) != length(layers)) return(out)
    for (i in seq_along(out$decor)) {
      layer <- layers[[i]]
      if (!inherits(layer, "LayerResidue") || !is.null(out$decor[[i]]$data$label)) next
      mapping <- layer$computed_mapping
      label <- as_label(mapping$label)
      # Match the raw break to its source field, even when colours coincide.
      mapped <- Filter(function(expr) {
        identical(ggchord_legend_variable(expr, label), label)
      }, mapping[intersect(names(mapping), channels)])
      if (!length(mapped)) next
      raw <- breaks[[names(mapped)[1L]]]
      if (!(is.character(raw) || is.factor(raw)) || length(raw) != nrow(params$key)) next
      symbols <- as.character(raw)
      valid <- !is.na(symbols) & nchar(symbols) == 1L & !grepl("[[:space:]]", symbols)
      out$decor[[i]]$data$label <- ifelse(valid, symbols, "")
    }
    out
  })
}

# Display rows are separate from source/alignment coordinates.
ggchord_residue_wrap <- function(x, y, width, origin = NULL) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) ||
      any(x < 1 | x != floor(x) | x > 2^53 - 1) || length(y) != length(x) || anyNA(y))
    ggchord_stop("geom_residue(): wrapping requires positive integer x positions and nonmissing sequence rows")
  origin <- origin %||% min(x)
  block <- floor((x - origin) / width)
  start <- origin + block * width
  end <- pmin(start + width - 1, max(x))
  label <- paste0(as.character(y), " [", start, "-", end, "]")
  order <- order(block, if (is.factor(y)) as.integer(y) else match(y, unique(y)))
  list(column = x - start + 1, row = factor(label, levels = rev(unique(label[order]))), origin = origin)
}

GeomResidue <- ggproto("GeomResidue", ggplot2::Geom,
  required_aes = c("x", "y", "label"),
  default_aes = aes(colour = "black", fill = "grey95", alpha = 1,
    size = 3, family = "mono", fontface = 2, lineheight = 1.2,
    cell_colour = "#64566F", cell_linewidth = .24),
  extra_params = c("na.rm", "representation", "overflow", "line_width"),
  setup_data = function(data, params) {
    ggchord_local_console_errors()
    data$xmin <- data$x - .5; data$xmax <- data$x + .5
    data$ymin <- as.numeric(data$y) - .5; data$ymax <- as.numeric(data$y) + .5
    data
  },
  draw_key = function(data, params, size) {
    kind <- params$representation %||% "tile_text"
    letters <- if (kind != "tile") ggplot2::draw_key_text(data, params, size)
    if (kind == "text") return(letters)
    data$colour <- data$cell_colour
    data$linewidth <- data$cell_linewidth
    tile <- ggplot2::draw_key_polygon(data, params, size)
    if (kind == "tile") tile else grobTree(tile, letters)
  },
  draw_panel = function(data, panel_params, coord, representation = "tile_text",
      overflow = "tile", line_width = NULL, auto_size = FALSE, na.rm = FALSE) {
    ggchord_local_console_errors()
    if (!inherits(coord, "CoordCartesian") || isTRUE(coord$ggchord_coord))
      ggchord_stop("geom_residue(): Cartesian coordinates are required")
    for (axis in c("x", "y")) {
      scale <- panel_params[[axis]]$scale
      if (!is.null(scale) && !scale$is_discrete() &&
          !scale$get_transformation()$name %in% c("identity", "reverse"))
        ggchord_stop("geom_residue(): position scales must be identity or reverse")
    }
    if (!nrow(data)) return(nullGrob())
    grid::gTree(data = data, panel_params = panel_params, coord = coord,
      overflow = overflow, representation = representation, auto_size = auto_size,
      cl = "ggchord_residue_grob")
  })

ggchord_residue_glyph_metrics <- function(data) {
  key <- with(data, paste(label, size, family, fontface, lineheight, sep = "\r"))
  metrics <- lapply(which(!duplicated(key)), function(i) {
    glyph <- textGrob(as.character(data$label[i]), gp = gpar(
      fontsize = data$size[i] * 72.27 / 25.4, fontfamily = data$family[i],
      fontface = data$fontface[i], lineheight = data$lineheight[i]))
    c(width = convertWidth(grobWidth(glyph), "mm", valueOnly = TRUE),
      height = convertHeight(grobHeight(glyph), "mm", valueOnly = TRUE))
  })
  do.call(rbind, metrics)[match(key, unique(key)), , drop = FALSE]
}

ggchord_residue_glyph_fit <- function(data, width, height) {
  metrics <- ggchord_residue_glyph_metrics(data)
  width >= metrics[, "width"] * 1.15 & height >= metrics[, "height"] * 1.15
}

#' @export
#' @importFrom grid makeContent
makeContent.ggchord_residue_grob <- function(x) {
  ggchord_local_console_errors()
  d <- x$data
  center <- x$coord$transform(d, x$panel_params)
  corners <- function(sign) {
    value <- d; value$x <- as.numeric(d$x) + sign * .5
    value$y <- as.numeric(d$y) + sign * .5
    x$coord$transform(value, x$panel_params)
  }
  a <- corners(-1); b <- corners(1)
  widths <- abs(b$x - a$x); heights <- abs(b$y - a$y)
  panel_w <- convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE)
  panel_h <- convertHeight(unit(1, "npc"), "mm", valueOnly = TRUE)
  if (isTRUE(x$auto_size) && x$representation != "tile")
    d$size <- pmax(d$size, .86 * pmin(widths * panel_w, heights * panel_h))
  fit <- if (x$representation == "tile") rep(FALSE, nrow(d)) else
    ggchord_residue_glyph_fit(d, widths * panel_w, heights * panel_h)
  if (x$representation != "tile" && any(!fit) && x$overflow == "error")
    ggchord_stop("geom_residue(): characters do not fit on this device; increase the canvas or reduce text size")
  tile_rows <- if (x$representation %in% c("tile", "tile_text")) rep(TRUE, nrow(d)) else
    if (x$overflow == "tile") !fit else rep(FALSE, nrow(d))
  tiles <- if (!any(tile_rows)) nullGrob() else rectGrob(
    x = center$x[tile_rows], y = center$y[tile_rows],
    width = widths[tile_rows], height = heights[tile_rows], default.units = "native",
    gp = gpar(col = alpha(d$cell_colour[tile_rows], d$alpha[tile_rows]),
      lwd = d$cell_linewidth[tile_rows] * ggplot2::.pt,
      fill = alpha(d$fill[tile_rows], d$alpha[tile_rows])))
  letters <- if (!any(fit)) nullGrob() else textGrob(as.character(d$label[fit]),
    x = center$x[fit], y = center$y[fit], default.units = "native",
    gp = gpar(col = alpha(d$colour[fit], d$alpha[fit]),
      fontsize = d$size[fit] * 72.27 / 25.4, fontfamily = d$family[fit],
      fontface = d$fontface[fit], lineheight = d$lineheight[fit]))
  grid::setChildren(x, gList(tiles, letters))
}
