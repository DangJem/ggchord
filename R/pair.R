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
#'   geom_residue_text(aes(seq_id = seq_id, pos = pos, letter = letter,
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

ggchord_validate_pair_member_arg <- function(pair_member) {
  if (is.null(pair_member)) return(NULL)
  ggchord_match_choice(pair_member, c("first", "second", "both"), "pair_member")
}

ggchord_apply_pair_member <- function(input, layer, pair_paths) {
  if (!NROW(input)) return(list(data = input, rows = seq_len(NROW(input))))
  params <- layer$ggchord_params
  caller <- paste0("Layer '", layer$ggchord_layer_id %||% params$id %||% params$type, "'")
  param_member <- ggchord_validate_pair_member_arg(params$pair_member)
  has_col <- "pair_member" %in% names(layer$ggchord_input_mapping) ||
    (isTRUE(params$instance_input) && !is.null(input$pair_member))
  ids <- as.character(input$seq_id)
  if (is.null(pair_paths) || !length(pair_paths)) {
    if (!is.null(param_member) || (has_col && any(!is.na(input$pair_member))))
      ggchord_stop(caller, ": pair_member requires layout_pair()")
    return(list(data = input, rows = seq_len(nrow(input))))
  }
  out_rows <- integer()
  out_member <- character()
  out_offset <- numeric()
  out_side <- numeric()
  out_extent <- numeric()
  for (i in seq_len(nrow(input))) {
    paths <- pair_paths[[ids[i]]]
    if (is.null(paths)) {
      if (!is.null(param_member) || (has_col && !is.na(input$pair_member[i])))
        ggchord_stop(caller, ": pair_member requires layout_pair() on reference '", ids[i], "'")
      out_rows <- c(out_rows, i)
      out_member <- c(out_member, NA_character_)
      out_offset <- c(out_offset, 0)
      out_side <- c(out_side, 0)
      out_extent <- c(out_extent, 0)
      next
    }
    if (has_col) {
      m <- as.character(input$pair_member[i])
      if (is.na(m) || !m %in% c("first", "second"))
        ggchord_stop(caller, ": pair_member must be 'first' or 'second'")
      if (!is.null(param_member) && param_member != "both" && m != param_member) next
      members <- m
    } else {
      if (is.null(param_member))
        ggchord_stop(caller, ": paired reference '", ids[i],
          "' requires explicit pair_member ('first', 'second', or 'both') or aes(pair_member = ...)")
      members <- if (param_member == "both") names(paths$offset) else param_member
    }
    for (m in members) {
      out_rows <- c(out_rows, i)
      out_member <- c(out_member, m)
      out_offset <- c(out_offset, paths$offset[[m]])
      out_side <- c(out_side, paths$side[[m]])
      out_extent <- c(out_extent, paths$extent[[m]])
    }
  }
  res <- input[out_rows, , drop = FALSE]
  rownames(res) <- NULL
  res$.pair_member <- out_member
  res$.pair_offset_mm <- out_offset
  res$.pair_side <- out_side
  res$.pair_extent_mm <- out_extent
  res$.pair_source_row <- out_rows
  if (length(out_rows) && any(!is.na(out_member)))
    res$pair_member <- out_member
  list(data = res, rows = out_rows)
}
