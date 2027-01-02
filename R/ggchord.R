#' @useDynLib ggchord, .registration = TRUE
#' @keywords internal
"_PACKAGE"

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
  "feature_shape", "ring_id", "bundle_n", "bundle_weight", "density",
  "region_fill", ".bundle_n", ".bundle_weight", ".bundle_density",
  ".feature_shape_raw", ".feature_boundaries", ".feature_internal_exit", "feature_label_colour",
  "feature_label_fill", "feature_label_mode",
  "feature_label_orientation", "plotmath_label", "combined_label",
  "enzyme_label", "coordinate_label", "label_order", "enzyme_fontface", ".ggchord_composite_label",
  ".arc_units", ".leader_crosses_backbone", ".leader_crosses_text",
  ".draw_as_arc", "annotation_class", "annotation_side", "primer_name", "primer_start",
  "primer_end", "primer_show_location",
  ".grid_xmin", ".grid_xmax", ".grid_ymin", ".grid_ymax",
  ".marker_width", ".marker_fill", ".marker_colour",
  "anchor_x", "anchor_y", "row_id", "column", "alphabet"
))

#' Layered sequence comparisons, circular maps and dot plots
#'
#' Compare multiple sequences with [coord_chord()], [coord_collinear()],
#' [coord_spokes()] or [coord_sankey()]. Use [coord_circular()] for
#' one sequence, [coord_matrix()] for paired positions, alignment segments, or interval matrices and [ggchord_fusion()]
#' to compose independent panels. Add geometry with `geom_*()`, and use
#' mappings/scales for data-driven styles and themes for non-data appearance.
#' The layout is computed lazily when the plot is built (e.g. via \code{print()},
#' \code{ggsave()}, or \code{ggplot_build()}).
#'
#' @param data The default table for the plot, validated at build time
#'   according to the final coordinate system. Map both `seq_id` and `length`
#'   to register a reference, or use an independent [geom_seq()] layer
#'   when this table contains observations. With [coord_grid()], map
#'   `seq_id`, `pos` (display column), and `letter`. Use `instance_id`
#'   for additional rows of the same sequence and `source_pos` to declare
#'   original ungapped positions separately. Supply `alphabet` as a layer
#'   parameter or in a prepared character table.
#'   `ggplot2::add_gg(p, table)` replaces the default table and preserves
#'   explicit layer tables.
#' @param mapping Default aesthetic mapping, constructed with [aes()] using named roles.
#'   Evaluate inherited mappings on the data of each layer.
#' @param ... Must be empty.
#'
#' @return An editable ggchord plot that starts with [coord_chord()]
#'   and accepts layers and a different coordinate system with `+`.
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
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes
#'   ) +
#'   coord_collinear()
#'
#' ggchord() +
#'   geom_seq(aes(seq_id = seq_id, length = length), data = seqs) +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_chord()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   coord_collinear()
#'
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(aln) +
#'   geom_grid() + coord_grid()
ggchord <- function(data = NULL, mapping = aes(), ...) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("ggchord(): `...` must be empty")
  if (!ggplot2::is_mapping(mapping)) ggchord_stop("ggchord(): mapping must be aes()")
  if (inherits(data, "ggchord_alignment")) data <- alignment_cells(data)
  if (!is.null(data) && !is.data.frame(data))
    ggchord_stop("ggchord(): data must be a prepared data frame or ggchord_alignment")
  n_pos <- sum(attr(mapping, "ggchord_positions", exact = TRUE)$raw == "")
  slots <- if (n_pos == 3L) ggchord_slots$geom_grid else c("seq_id", "length")
  mapping <- ggchord_local_mapping(mapping, slots, "ggchord()", axes = TRUE)
  ggchord_record_plot({
    plot <- ggplot(data = data, mapping = mapping) + coord_chord() + theme_ggchord()
    plot$coordinates$default <- TRUE
    plot$ggchord <- list(data = list(), global = list(rotation = 0, debug = FALSE),
      ref = new.env(parent = emptyenv()))
    plot <- GGChordPlot(plot)
    class(plot) <- c("ggchord", class(plot))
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
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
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
# Plot addition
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

ggchord_plot_plus <- function(e1, e2) {
  if (is.null(e2)) return(e1)
  # Like ggplot2's + method, take the expression from the Ops dispatch frame.
  # Forward it without evaluating the user's addition a second time.
  addition <- substitute(e2, env = rlang::caller_env(2))
  if (!inherits(e1, "ggchord"))
    return(ggchord_add_native(e1, e2, addition))
  ggchord_record_plot(ggchord_add(e1, e2, addition))
}

ggchord_add_native <- function(plot, object, addition) {
  plot$scales <- plot$scales$clone()
  ggplot2::ggplot_add(object, plot, deparse(addition))
}

# Resolve the replacement against the final coordinate, just like the
# constructor. This also handles add_gg() on pre-4.3 versions of R.
ggchord_replace_data <- function(object, plot, ...) {
  if (inherits(object, "ggchord_alignment")) object <- alignment_cells(object)
  plot$data <- object
  plot$ggchord$data$seq_data <- NULL
  plot$ggchord$reference_resolved <- NULL
  ggchord_reset_plot_cache(plot)
}

ggchord_add <- function(e1, e2, addition) {
  # Compose ordinary lists through the same per-component bookkeeping as +.
  if (identical(class(e2), "list")) return(Reduce(function(plot, component) {
    # Older R cannot dispatch + between a plot and an Ops.data.frame.
    if (is.data.frame(component)) ggchord_add(plot, component, addition) else plot + component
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
    if (!is.null(e1$ggchord$track_entries[[id]]))
      ggchord_stop("add_track(): track '", id, "' already has layers")
    p <- ggchord_patch_track_layout(e1, id, e2$patch)
    p$ggchord$track_entries[[id]]$selected_rings <- e2$patch$rings
    for (layer in e2$layers) {
      declared <- layer$ggchord_params$track_id
      if (!is.null(declared) && !identical(declared, id))
        ggchord_stop("add_track(): member track '", declared, "' conflicts with track '", id, "'")
      layer <- reconstruct_layer(layer, layer$data, mapping = layer$mapping)
      layer$ggchord_params$track_id <- id
      p <- p + layer
    }
    p$ggchord$track_entries[[id]]$combined <- TRUE
    for (scale in e2$scales) {
      if ("y" %in% scale$aesthetics) {
        p <- p + scale_for(scale, tracks = id)
      } else {
        use <- vapply(e2$layers, function(layer) {
          params <- layer$ggchord_params
          mapping <- params$native_mapping %||% layer$ggchord_input_mapping
          channels <- names(mapping)
          if (isTRUE(params$native_inherit %||% layer$inherit.aes))
            channels <- union(channels, names(p$mapping))
          any(scale$aesthetics %in% setdiff(channels, c(params$fixed_aesthetics, names(layer$aes_params))))
        }, logical(1))
        if (!any(use)) ggchord_stop("add_track(): no member maps the scale channel")
        ids <- p$ggchord$track_entries[[id]]$members
        p <- p + scale_for(scale, layers = ids[use])
      }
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
          union(names(e2$ggchord_input_mapping), names(e1$mapping)))))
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
      if (isTRUE(e1$ggchord$track_entries[[id]]$combined))
        ggchord_stop("Track '", id, "' already belongs to add_track()")
      e1 <- ggchord_register_track_member(e1, id, e2$ggchord_layer_id)
      e2$ggchord_params$track_id <- id
      scope <- list(selector = "tracks", id = id)
    }
  }

  if (inherits(e2, "theme")) ggchord_check_theme_elements(e2)
  p <- ggchord_add_native(e1, e2, addition)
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
  # Grid is a projection, not a replacement for the plot's build class.
  class(p) <- setdiff(class(p), "ggchord_grid_plot")
  if (inherits(p$coordinates, "CoordGrid"))
    class(p) <- c("ggchord_grid_plot", class(p))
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
