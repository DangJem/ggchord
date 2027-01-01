#' Label the centre of a circular reference
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional reference table or function selecting from the registered reference.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param layer Reference layer ID or automatic selection.
#' @param pair_member Member selection.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details The source is the complete reference table with `seq_id` and `length`. A backbone can select an authoritative subset. An explicit complete table in geom_seq() can register a reference when the plot has no global data.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_seq_label_circle_center(aes(label = seq_id), size = 5) +
#'   coord_circular()
geom_seq_label_circle_center <- function(mapping = NULL, data = NULL, position = "identity",
    ..., layer = auto_layer(), pair_member = NULL,
    label_layout = label_layout_fixed(orientation = "horizontal", offset = 0), na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  geom_seq_label(mapping, data, position, ..., layer = layer, pair_member = pair_member,
    anchor = "circle_center", label_layout = label_layout, leader = "none",
    na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
}
