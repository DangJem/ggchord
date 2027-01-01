# geom-gene.R - gene arrow layer and gene label layer
# The gene shortcut shares feature construction; layer-owned inputs and
# parameters are resolved by the plot-owned layout calculation at build time.

#' Draw directional sequence features
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param shape Preset name or [shape_spec()] specification. A fixed shape takes priority over its mapping.
#' @param thickness Interval thickness in mm or absolute grid units. Named values select
#'   references or biological strands, e.g. `c("+" = 2, "-" = 5)`. A missing
#'   strand uses 2 mm.
#' @param stat A compatible ggplot2 Stat or its name. See [geom_feature()] for
#'   source grouping and reuse during rendering.
#' @param position A local [Position][position_offset]. By default, genes
#'   avoid overlaps on their biological strand side, or occupy the inside in
#'   the plasmid scenario.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical controlling legend participation
#'   as in ggplot2. The default `NA` uses the layer's mappings, and `FALSE`
#'   omits the layer from guides. `TRUE` can include a fixed-style gene key in
#'   an existing discrete guide trained by another layer. A fixed-style arrow
#'   can float above the backbone when it joins one compatible legend group.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Provide one-based closed intervals with `seq_id`, `start` and `end`. A strand or disjoint segments can be supplied where appropriate. The gene shortcut uses strand placement and a shoulderless arrow by default.
#' Set `shape = "arrow"` to use a wider, shouldered arrowhead.
#' This shortcut uses the interval shapes listed in [geom_feature()].
#' Gene arrows use `"arrow_flush"` by default.
#' @param location_type Source cell position, one of `"start"`, `"center"` or
#'   `"end"`. Intervals can specify two values. Leave unset for true boundaries.
#' @param coord_space Interpret coordinates in source or alignment column space.
#' @param pair_member Select a displayed member of a paired sequence.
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
#' gene_colours <- c(CDS = "#187B77", tRNA = "#CC7D3A")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = type),
#'     data = genes, id = "genes", location_type = c("start", "end")
#'   ) +
#'   scale_fill_manual(values = gene_colours) +
#'   coord_collinear(fit = "labels")
geom_gene <- function(mapping = NULL, data = NULL, stat = "identity", position = ggplot2::waiver(),
    ..., pair_member = NULL, location_type = NULL, coord_space = "auto",
    shape = "arrow_flush", thickness = 2, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_annotation_layer(mapping, data, "interval", shape, !missing(shape), thickness,
    stat, position, list(...), na.rm, show.legend, inherit.aes, id,
    feature_role = "gene")
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$space <- ggchord_match_choice(coord_space, c("auto", "source", "column"), "coord_space")
  layer$ggchord_params$pair_member <- ggchord_validate_pair_member_arg(pair_member)
  layer
}

#' Label gene intervals
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional label table or function. With a bound anchor, the default data consists of the target entities.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param location_type Address convention for an independent label.
#' @param pair_member Select the first or second member of a pair.
#' @param layer Use [auto_layer()] to follow the unique compatible layer, a layer ID to select a target, or `NULL` for independent labels.
#' @param anchor Position on the entity or reference path that anchors the text.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param outside_size Optional initial size for outside labels, in millimetres.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details The source entities have `seq_id`, `start`, `end` and a label or label mapping. A bound label follows the target layer by identity. Text size, collision handling and leader placement are independent of the underlying feature geometry.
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
#'   geom_gene_label(aes(label = label), layer = "genes") +
#'   coord_collinear(fit = "labels")
geom_gene_label <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, layer = auto_layer(), pair_member = NULL, anchor = "center",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- geom_feature_label(mapping, data, stat, position, ..., layer = layer, anchor = anchor,
    label_layout = label_layout, leader = leader, outside_size = outside_size, na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
  layer$ggchord_params$anchor_role <- "gene"
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- pair_member
  layer
}

#' Label primer intervals
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional label table or function. With a bound anchor, the default data consists of the target entities.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param location_type Address convention for an independent label.
#' @param pair_member Select the first or second member of a pair.
#' @param layer Use [auto_layer()] to follow the unique compatible layer, a layer ID to select a target, or `NULL` for independent labels.
#' @param anchor Position on the entity or reference path that anchors the text.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param outside_size Optional initial size for outside labels, in millimetres.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details The source entities have `seq_id`, `start`, `end` and a label or label mapping. A bound label follows the target layer by identity. Text size, collision handling and leader placement are independent of the underlying feature geometry.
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
#' primers <- transform(genes, label = paste0("primer_", feature_id))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_primer(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = primers, id = "primers"
#'   ) +
#'   geom_primer_label(aes(label = label), layer = "primers") +
#'   coord_collinear(fit = "labels")
geom_primer_label <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, layer = auto_layer(), pair_member = NULL, anchor = "head",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- geom_feature_label(mapping, data, stat, position, ..., layer = layer, anchor = anchor,
    label_layout = label_layout, leader = leader, outside_size = outside_size, na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
  layer$ggchord_params$anchor_role <- "primer"
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- pair_member
  layer
}
