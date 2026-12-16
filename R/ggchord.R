# One S7 dispatch adapter avoids competing S3 arithmetic methods on older R.
# The existing S3 build/print tags still identify the domain-specific stages.
GGChordPlot <- S7::new_class("GGChordPlot", package = "ggchord",
  parent = ggplot2::class_ggplot,
  constructor = function(plot) S7::new_object(plot))

# ggchord.R - constructor
# Entry point of the layered ggplot2 API for chord diagrams
# v0.6.0: plot objects are self-contained. Data and parameters are stored on
# the plot object itself, and the layout is computed at build time so that
# print(), ggsave(), ggplot_build() and other ggplot2 workflows all work.

# Global variable declarations (to avoid R CMD check NOTEs)
globalVariables(c(
  "display_row", "display_col",
  ".axis_plotmath", ".data", ".label_glyphs", ".label_leaders", ".label_over_feature",
  ".label_renderer", ".perimeter_callout", ".track_domain", ".track_reference",
  "family", "fontface", "lineheight",
  ".flow_from", ".flow_tip", ".flow_to", ".fusion_row", ".fusion_x", ".fusion_y",
  ".q_n", ".s_n", ".track_group", ".track_input_index", ".track_width", ".track_x",
  ".coverage_start", ".coverage_end", "coverage", "pos", "track_value", "key",
  "x", "y", "letter", "group", "identity_pct", "fill", "colour", "strand", "anno", "seq_id",
  "text_x", "text_y", "text", "text_angle", "hjust", "vjust",
  "x0", "y0", "x1", "y1", "xend", "yend", ".component", ".shape_spec", ".block_size",
  ".shape_part", ".shape_paint",
  "label", "label_x", "label_y", "size", "angle",
  "fill_col", "alpha", "label_hjust", "label_vjust", "label_angle",
  "linetype", "zcolour", "zregionfill", "zoutline", "zlinetype",
  "outline_col", "linetype_val", "value", "source_row", "direction",
  "seq_colour", "ribbon_fill", "ribbon_alpha",
  "ribbon_colour", "ribbon_linetype", ".ggchord_ribbon_linewidth", "gene_fill", "feature_fill",
  "feature_shape", "seq_ring", "bundle_n", "bundle_weight", "density",
  "region_fill", ".bundle_n", ".bundle_weight", ".bundle_density",
  ".feature_shape_raw", ".feature_boundaries", ".feature_internal_exit", "feature_label_colour",
  "feature_label_fill", "feature_label_mode",
  "feature_label_orientation", "plotmath_label", "combined_label",
  "enzyme_label", "coordinate_label", "label_order", "enzyme_fontface", ".ggchord_composite_label",
  ".arc_units", ".leader_crosses_backbone", ".leader_crosses_text",
  ".draw_as_arc", "annotation_class", "annotation_side", "primer_name", "primer_start",
  "primer_end", "primer_show_location"
))

#' Layered sequence comparisons, circular maps and dot plots
#'
#' Compare multiple sequences with [coord_chord()], [coord_collinear()],
#' [coord_spokes()] or [coord_sankey()]. Use [coord_circular()] for
#' one sequence, [coord_dotplot()] for matching positions or alignment segments and [ggchord_fusion()]
#' to compose independent panels. Add geometry with `geom_*()`, and use
#' mappings/scales for data-driven styles and themes for non-data appearance.
#' The layout is computed lazily when the plot is built (e.g. via \code{print()},
#' \code{ggsave()}, or \code{ggplot_build()}).
#'
#' @param data A complete reference table with `seq_id` and `length`.
#'   Omitted units default to bp. An explicit reference table supplied to
#'   [geom_seq()] can also define the reference when the plot has no data.
#'   Provide grid cells separately through `grid`; a data frame is never
#'   classified as a grid by its columns. An empty call starts with [coord_chord()].
#'   `ggplot2::add_gg(p, table)` replaces the plot-level reference or, for a
#'   Grid plot, the registered cell table. Explicit layer tables and any
#'   separate Grid reference are unchanged.
#' @param grid Optional explicitly prepared grid cell table.
#' @param mapping Default aesthetic mapping, constructed with [`aes()`][ggplot2::aes] from ggplot2.
#'   Evaluate inherited mappings on the data of each layer.
#' @param ... Must be empty.
#'
#' @return An editable ggchord plot. Without `grid` it starts with
#'   [coord_chord()]; a prepared cell table in `grid` starts a [coord_grid()]
#'   plot. Both accept layers with `+`.
#' @seealso [ggchord_api_contract], [ggchord_data_contract],
#'   [ggchord_layout_contract], [view_ggchord()]
#' @importFrom utils head
#' @importFrom grDevices as.raster
#' @export
#'
#' @importFrom ggplot2 ggplot_build
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' ggchord(data = seqs) +
#'   geom_seq() + geom_gene(data = genes) + coord_collinear()
#'
#' ggchord() +
#'   geom_seq(data = seqs) + geom_gene(data = genes) + coord_chord()
#'
#' ggchord(data = seqs) + geom_gene(data = genes) + coord_collinear()
#'
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(grid = alignment_cells(aln)) + geom_grid()
ggchord <- function(data = NULL, mapping = aes(), ..., grid = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("ggchord(): `...` must be empty")
  if (!ggplot2::is_mapping(mapping)) ggchord_stop("ggchord(): mapping must be aes()")
  if (!is.null(data)) data <- ggchord_reference_table(data, "ggchord()")
  mapping <- ggchord_normalize_mapping(mapping)
  ggchord_record_plot({
    if (!is.null(grid)) {
      cells <- ggchord_alignment_cells(grid, "ggchord(grid = ...)")
      plot <- ggplot(cells, mapping) + coord_grid() + theme_ggchord() +
        theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.title.y = element_blank())
      plot$ggchord_alignment <- cells
      tags <- c("ggchord_grid_plot", "ggchord_alignment_plot")
    } else {
      plot <- ggplot(data = data, mapping = mapping) + coord_chord() + theme_ggchord()
      tags <- "ggchord"
    }
    plot$coordinates$default <- TRUE
    plot$ggchord <- list(data = list(seq_data = data), global = list(rotation = 0, debug = FALSE),
      ref = new.env(parent = emptyenv()))
    plot <- GGChordPlot(plot)
    class(plot) <- c(tags, class(plot))
    plot
  })
}

#' Assign an identifier to a ggplot2 layer
#'
#' @param layer An existing ggplot2 layer.
#' @param id A nonempty identifier, unique within the plot.
#' @return A layer with the specified identity.
#' @export
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' ggchord(seqs) + geom_seq() +
#'   layer_id(geom_point(data = data.frame(x = 0, y = 0),
#'     aes(x, y), inherit.aes = FALSE), "canvas_points")
layer_id <- function(layer, id) {

  if (!inherits(layer, "Layer")) ggchord_stop("layer_id(): layer must be a ggplot2 Layer")
  ggchord_check_layer_id(id)
  copy <- ggproto(NULL, layer)
  copy$ggchord_layer_id <- id
  if (!is.null(layer$ggchord_type)) copy$ggchord_params$id <- id
  copy
}

# ====================================================================
# +.ggchord method
# ====================================================================

# Only a complete user plot belongs in ggsave()'s default slot. An error
# while evaluating expr (including a list of additions) leaves the previous
# value in target, even if an intermediate ggplot registered itself.
ggchord_record_plot <- function(expr) {
  target <- last_plot()
  on.exit(set_last_plot(target), add = TRUE)
  target <- force(expr)
  target
}

S7::method(`+`, list(GGChordPlot, S7::class_any)) <- function(e1, e2) {
  if (is.null(e2)) return(e1)
  # Geometry preparation drops the domain build tag before native drawing.
  if (!inherits(e1, c("ggchord", "ggchord_grid_plot")))
    return(ggchord_add_native(e1, e2))
  ggchord_record_plot(ggchord_add(e1, e2))
}

ggchord_add_native <- function(plot, object) {
  plot$scales <- plot$scales$clone()
  ggplot2::ggplot_add(object, plot, deparse(substitute(object)))
}

# ggplot2's default method replaces only plot$data. Keep the registration
# used by geometry, queries and Fusion in step, without guessing the domain
# from columns. This method also handles add_gg() on pre-4.3 versions of R.
S7::method(update_ggplot, list(S7::class_data.frame, GGChordPlot)) <- function(object, plot, ...) {
  if (!is.null(plot$ggchord_alignment)) {
    data <- ggchord_alignment_cells(object, "ggchord() Grid replacement")
    plot$ggchord_alignment <- data
  } else {
    data <- ggchord_reference_table(object, "ggchord() reference replacement")
    plot$ggchord$data$seq_data <- data
    plot$ggchord$reference_resolved <- NULL
  }
  plot$data <- data
  ggchord_reset_plot_cache(plot)
}

ggchord_add <- function(e1, e2) {
  # Compose ordinary lists through the same per-component bookkeeping as +.
  if (identical(class(e2), "list")) return(Reduce(function(plot, component) {
    # Older R cannot dispatch + between a plot and an Ops.data.frame.
    if (is.data.frame(component)) ggchord_add(plot, component) else plot + component
  }, e2, init = e1))

  if (inherits(e2, "ggchord_grid_layout")) {
    e1$ggchord$grid_layout <- e2
    return(ggchord_reset_plot_cache(e1))
  }
  scope <- e1$ggchord$active_scope
  if (inherits(e2, "ggchord_track_layout")) {
    id <- e2$id
    if (is.null(id)) {
      if (!identical(scope$selector, "tracks"))
        ggchord_stop("layout_track(): add a track first or supply an id to declare its layout")
      id <- scope$id
      # A positional patch does not validate an otherwise undeclared named reference.
      if (is.null(e1$ggchord$track_entries[[id]]$layout))
        ggchord_stop("layout_track(): supply id = '", id, "' to declare the named track")
    }
    return(ggchord_reset_plot_cache(ggchord_patch_track_layout(e1, id, e2$patch)))
  }

  if (inherits(e2, "ggchord_add_track")) {
    id <- e2$id
    if (inherits(id, "ggchord_auto_id")) {
      automatic <- ggchord_next_track_id(e1)
      e1 <- automatic$plot
      id <- automatic$id
    }
    if (length(e1$ggchord$track_entries[[id]]$members))
      ggchord_stop("add_track(): track '", id, "' already has layers")
    p <- ggchord_patch_track_layout(e1, id, e2$patch)
    for (layer in e2$layers) {
      declared <- layer$ggchord_params$track_id
      if (!is.null(declared) && !identical(declared, id))
        ggchord_stop("add_track(): member track '", declared, "' conflicts with track '", id, "'")
      layer <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
      layer$ggchord_params$track_id <- id
      p <- p + layer
    }
    return(p)
  }

  if (inherits(e2, "ggchord_scoped_scale")) {
    if (is.data.frame(e2$layers))
      ggchord_stop("scale_for(): structured panel_path selectors apply to Fusion")
    if (is.null(e2$layers) && is.null(e2$tracks)) {
      if (is.null(scope)) ggchord_stop("scale_for(): add a target first or supply layers or tracks")
      e2[[scope$selector]] <- scope$id
    }
    e1$ggchord$scoped_scales <- c(e1$ggchord$scoped_scales, list(e2))
    return(ggchord_reset_plot_cache(e1))
  }
  if (inherits(e2, "ggchord_palette_preset")) {
    e1$ggchord$palette_preset <- e2
    return(ggchord_reset_plot_cache(e1))
  }
  if (inherits(e2, "Scale") && any(e2$aesthetics %in% c("x", "y"))) {
    owner <- if (identical(scope$selector, "tracks") && "y" %in% e2$aesthetics) scope$id
    e1$ggchord$position_scales <- c(e1$ggchord$position_scales,
      list(list(scale = e2, track = owner)))
    return(ggchord_reset_plot_cache(e1))
  }

  if (inherits(e2, "Layer")) {
    if (isTRUE(e2$ggchord_type %in% c("ribbon", "link")) &&
        length(intersect(c("panel_path", "panel_path2", "facet", "facet2"),
          union(names(e2$ggchord_input_mapping), union(names(e2$ggchord_input_data), names(e1$mapping))))))
      ggchord_stop("View selectors in Link aes() require a Fusion root")
    occupied <- vapply(e1$layers, function(layer) layer$ggchord_layer_id %||% "", character(1))
    e2 <- ggchord_assign_layer_id(e2, occupied, length(e1$layers) + 1L)
    scope <- list(selector = "layers", id = e2$ggchord_layer_id)
    if (identical(e2$ggchord_type, "track")) {
      id <- e2$ggchord_params$track_id
      if (is.null(id)) {
        automatic <- ggchord_next_track_id(e1)
        id <- automatic$id
        e1 <- ggchord_patch_track_layout(automatic$plot, id, list())
      }
      e1 <- ggchord_register_track_member(e1, id, e2$ggchord_layer_id)
      e2$ggchord_params$track_id <- id
      scope <- list(selector = "tracks", id = id)
    }
  }

  if (inherits(e2, "theme")) ggchord_check_theme_elements(e2)
  p <- ggchord_add_native(e1, e2)
  if (length(p$layers) > length(e1$layers)) {
    p <- ggchord_register_annotation_sources(p, length(e1$layers))
    p$ggchord$active_scope <- scope
  }
  if (inherits(e2, "theme")) {
    incoming <- attr(e2, "ggchord.explicit_theme") %||% as.list(e2)
    # A precomposed theme retains its preset metadata. Only a changed
    # fontsize is distinguishable from an untouched inherited default.
    preset <- attr(incoming, "ggchord.base_fontsize")
    if (!is.null(preset) && inherits(e2$geom, "ggplot2::element_geom") &&
        !is.null(e2$geom$fontsize) && !identical(e2$geom$fontsize, preset)) {
      incoming$geom <- ggplot2::element_geom()
      incoming$geom$fontsize <- e2$geom$fontsize
    }
    p$ggchord$theme_explicit <- ggchord_merge_theme_constraints(
      e1$ggchord$theme_explicit %||% list(), incoming, isTRUE(attr(e2, "complete")))
    p$ggchord$native_theme <- if (is.null(e1$ggchord$native_theme)) e2 else e1$ggchord$native_theme + e2
  }
  if (!inherits(p$coordinates, "CoordGrid") && !is.null(e1$ggchord_alignment))
    ggchord_stop("Declared grid cells require coord_grid(); start a reference plot for a path coordinate")
  if (inherits(p$coordinates, "CoordGrid")) {
    class(p) <- unique(c("ggchord_grid_plot", "ggchord_alignment_plot",
      setdiff(class(p), "ggchord")))
  } else class(p) <- unique(c("ggchord", setdiff(class(p), c("ggchord_grid_plot", "ggchord_alignment_plot"))))
  ggchord_reset_plot_cache(p)
}

# Composed plots own their lazy caches, including sibling plots.
ggchord_reset_plot_cache <- function(plot) {
  plot$ggchord$ref <- new.env(parent = emptyenv())
  plot$ggchord$layout <- NULL
  plot$ggchord$position_scales_prepared <- NULL
  plot$ggchord$track_bands <- NULL
  plot
}
