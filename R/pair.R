#' Align paired members by source position
#'
#' @param sequences Source IDs. The default selects all references.
#' @param gap Physical gap between visible rows in mm or absolute grid units.
#' @param order Display order of the two members.
#' @param orientation Polarity of first and second, independent of display order.
#' @param align Alignment by source position.
#' @return A paired sequence layout.
#' @examples
#' refs <- data.frame(chr = "A", n = 4)
#' bases <- as_ggchord_residues(c(A = "ATGC"), "DNA", pair = "complement")
#' ggchord(refs, aes(seq_id = chr, length = n)) +
#'   layout_pair(order = c("second", "first")) +
#'   geom_seq(shape = "none") +
#'   geom_residue_text(aes(seq_id, pos, letter, alphabet = alphabet,
#'     pair_member = pair_member), data = bases, inherit.aes = FALSE) +
#'   coord_collinear()
#' @export
layout_pair <- function(sequences = NULL, gap = 2, order = c("first", "second"),
    orientation = c(1, -1), align = "position") {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(sequences) && (!is.character(sequences) || anyNA(sequences) ||
      !length(sequences) || any(!nzchar(sequences)) || anyDuplicated(sequences)))
    ggchord_stop("Select unique source sequences")
  gap <- ggchord_physical_mm(gap, "gap", TRUE)
  members <- c("first", "second")
  if (length(gap) != 1L || length(order) != 2L || !setequal(order, members) ||
      !is.numeric(orientation) || length(orientation) != 2L ||
      any(!orientation %in% c(1, -1)) || !identical(align, "position"))
    ggchord_stop("Invalid pair gap, member order, orientation or alignment")
  structure(list(sequences = sequences, gap = gap, order = order,
    orientation = setNames(orientation, members), align = align), class = "ggchord_pair_layout")
}

#' @export
ggplot_add.ggchord_pair_layout <- function(object, plot, ...) {
  if (!inherits(plot, "ggchord") || inherits(plot, "ggchord_fusion"))
    ggchord_stop("Add layout_pair() to an individual sequence view")
  if (!is.null(plot$ggchord$pair_layout)) ggchord_stop("Duplicate layout_pair()")
  plot$ggchord$pair_layout <- object
  plot$ggchord$ref <- new.env(parent = emptyenv())
  plot
}

ggchord_pair_paths <- function(plot) {
  pair <- plot$ggchord$pair_layout
  if (is.null(pair)) return(NULL)
  refs <- plot$ggchord$data$seq_data
  ids <- ggchord_focus_source(refs)$seq_id
  selected <- pair$sequences %||% ids
  if (any(!selected %in% c(ids, plot$ggchord$complete_reference_ids)))
    ggchord_stop("Unknown source in layout_pair()")
  keys <- refs$seq_id[ids %in% selected]
  setNames(lapply(keys, function(key) {
    heights <- setNames(c(0, 0), pair$order)
    for (layer in plot$layers) {
      p <- layer$ggchord_params
      if (isTRUE(layer$ggchord_backbone_residue)) {
        rows <- layer$data$seq_id == ids[match(key, refs$seq_id)]
        if (!any(rows)) next
        members <- unique(layer$data$pair_member[rows])
        size <- layer$aes_params$size %||% 3.88
        heights[members] <- pmax(heights[members], max(size))
      } else if (identical(layer$ggchord_type, "seq") && !identical(p$seq_style, "none")) {
        stroke <- layer$aes_params$linewidth %||% .9
        thick <- if (p$seq_style %in% c("band", "double")) max(p$seq_thickness_mm) else 0
        heights[] <- pmax(heights, max(stroke) + thick)
      }
    }
    side <- setNames(c(1, -1), pair$order)
    list(offset = side * (heights + pair$gap) / 2, side = side,
      extent = side * (heights + pair$gap / 2), orientation = pair$orientation)
  }), keys)
}
