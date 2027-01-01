#' Label reference sequences
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional reference table or function selecting from the registered reference.
#' @param layer Layer ID or automatic target selection.
#' @param pair_member Member selection for paired references.
#' @param anchor Position on the entity or reference path that anchors the text.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Labels read the registered reference. Use
#'   `label_layout_fixed(orientation = "tangent")` to align each label with
#'   its own backbone while keeping the text upright after a rotation or
#'   direction reversal. Set `angle` for a fixed text angle.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_seq_label(
#'     aes(label = seq_id), anchor = "start",
#'     label_layout = label_layout_fixed(orientation = "horizontal", offset = 6, offset_along = 4)
#'   ) +
#'   coord_collinear(fit = "labels")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_seq_label(
#'     aes(label = seq_id),
#'     label_layout = label_layout_fixed(orientation = "tangent", offset = 4)
#'   ) +
#'   coord_chord(start_angle = 40)
geom_seq_label <- function(mapping = NULL, data = NULL, position = "identity", ...,
    layer = auto_layer(), pair_member = NULL, anchor = "center",
    label_layout = ggplot2::waiver(), leader = "auto", na.rm = FALSE, show.legend = FALSE,
    inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  anchor <- ggchord_match_choice(anchor, c("start", "center", "end", "circle_center"), "anchor")
  internal_anchor <- switch(anchor, center = "middle", circle_center = "center", anchor)
  if (ggchord_is_data_identity(position)) position <- NULL
  out <- ggchord_domain_label(mapping, data, "identity", layer, internal_anchor, position,
    label_layout, leader, "sequence", list(...), na.rm, show.legend, inherit.aes, id)
  out$ggchord_params$pair_member <- pair_member
  out
}
