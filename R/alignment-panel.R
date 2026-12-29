#' Register an independent character plot for genomic composition
#'
#' Attaches an explicit source/column map to an ordinary Cartesian ggplot.
#' It remains editable and independently printable. Fusion and magnify rebuild
#' the plot at its final physical size, check registered cells against actual
#' geom_grid positions/labels, and project exact source boundaries. No HSP
#' interpolation or implicit alignment is performed. For a ggchord Grid,
#' supply prepared [alignment_cells()] as `data` and add [coord_grid()].
#'
#' @param plot A single-panel Cartesian ggplot with geom_grid layers mapping
#'   x = column, y = row_id, label = letter. Identity/reverse x scales
#'   and a discrete y scale are supported. Additional independent annotations
#'   are allowed. Both [ggplot2::coord_fixed()] and [ggplot2::coord_cartesian()]
#'   can retain this map. All registered cell centres must stay visible, along
#'   with both outer cell edges of an interval used for a Fusion connection.
#'   Facets, nonlinear scales, flipped coordinates and position
#'   adjustments moving registered cells are rejected.
#'   Grids created with [ggchord()] use [layout_grid()] for wrapping. Each selected source interval
#'   must lie within one displayed line; split cross-line selections explicitly.
#' @param data A prepared cell table from [alignment_cells()] with explicit source positions.
#'   One cell per row_id/column; source coordinates must be unique
#'   within each row. Keep original columns when filtering a window. Every
#'   selected source base must be present; split spliced regions explicitly.
#'   Origin-wrapping magnify regions require explicit circular source metadata. Gap columns remain visible but have no source coordinate.
#' @return The ordinary editable plot with a source registration suitable for
#'   [ggchord_fusion()]. Select a display instance if several alignment rows
#'   represent the same source interval.
#'   Registrations assert supplied provenance; source_verified is not an
#'   independent biological validation. Exported source layouts retain data.
#' @export
#' @examples
#' library(ggplot2)
#'
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' p <- ggplot(alignment_cells(aln), aes(column, row_id, label = letter)) +
#'   geom_grid(aes(fill = letter)) + scale_fill_residue("DNA")
#' registered <- register_ggchord_alignment(p, alignment_cells(aln))
register_ggchord_alignment <- function(plot, data) {
  caller <- "register_ggchord_alignment()"
  if (!ggplot2::is_ggplot(plot) || inherits(plot, c("ggchord", "ggchord_grid_plot", "ggchord_fusion")) ||
      !inherits(plot$coordinates, "CoordCartesian") || inherits(plot$coordinates, "CoordFlip") ||
      !inherits(plot$facet, "FacetNull"))
    ggchord_stop(caller, ": use an ordinary single-panel Cartesian character plot")
  plot$ggchord_alignment <- ggchord_alignment_cells(data, caller)
  if (!inherits(plot, "ggchord_alignment_plot"))
    class(plot) <- c("ggchord_alignment_plot", class(plot))
  # Check the existing layers now, then check again if the plot is edited.
  ggchord_alignment_layout(ggplot_build(plot), plot$ggchord_alignment)
  plot
}

ggchord_alignment_columns <- c("seq_id", "row_id", "column", "pos", "letter")

ggchord_is_grid_char_layer <- function(layer) {
  (identical(layer$ggchord_character_space, "alignment") ||
    (identical(layer$ggchord_character_space, "backbone") && is.null(layer$ggchord_pair_member))) &&
    !isTRUE(layer$grid_consensus)
}

ggchord_sequence_plot <- function(plot) {
  inherits(plot, "ggchord") && !inherits(plot$coordinates, "CoordGrid")
}

ggchord_character_plot <- function(plot) {
  inherits(plot, "ggchord_grid_plot") || !is.null(plot$ggchord_alignment)
}

ggchord_character_data <- function(plot, details = FALSE) {
  if (!inherits(plot, "ggchord_grid_plot") || !is.null(plot$ggchord_alignment)) {
    cells <- plot$ggchord_alignment
    if (details) return(list(cells = cells, source = cells))
    return(cells)
  }
  char_layers <- Filter(ggchord_is_grid_char_layer, plot$layers)
  alphabet <- NULL
  gap_chars <- c("-", ".")
  aligned <- NULL
  for (layer in char_layers) {
    if (is.null(alphabet) && !is.null(layer$ggchord_alphabet)) alphabet <- layer$ggchord_alphabet
    if (!is.null(layer$ggchord_gap_chars)) {
      gap_chars <- layer$ggchord_gap_chars
      break
    }
  }
  for (layer in char_layers) {
    if (is.null(alphabet) && !is.null(layer$ggchord_alphabet)) alphabet <- layer$ggchord_alphabet
    if (is.null(aligned) && !is.null(layer$ggchord_aligned)) aligned <- layer$ggchord_aligned
  }
  raw_plot_data <- if (!is.null(plot$data) && !is_waiver(plot$data) && nrow(plot$data)) plot$data else NULL
  plot_mapping <- plot$mapping %||% aes()
  plot_is_grid <- !is.null(raw_plot_data) && (
    inherits(raw_plot_data, "ggchord_grid_df") ||
      all(c("seq_id", "pos", "letter") %in% names(plot_mapping))
  )
  source_data <- if (plot_is_grid) raw_plot_data else NULL
  mapping <- if (plot_is_grid) plot_mapping else aes()
  claim_layer <- NULL
  if (is.null(source_data)) {
    for (layer in char_layers) {
      ld <- layer$data
      if (is.function(ld)) {
        ld <- ld(raw_plot_data %||% data.frame())
      }
      if (!is.null(ld) && !is_waiver(ld) && is.data.frame(ld) && nrow(ld)) {
        source_data <- ld
        mapping <- ggchord_character_mapping(layer, plot)
        claim_layer <- layer$ggchord_layer_id
        break
      }
    }
  }
  if (is.null(source_data) && !is.null(raw_plot_data)) {
    source_data <- raw_plot_data
    mapping <- plot_mapping
  }
  if (is.null(source_data) || !nrow(source_data))
    ggchord_stop("coord_grid(): supply a nonempty cell table in ggchord(data = ...) or geom_grid(data = ...)")
  if (!inherits(source_data, "ggchord_grid_df") &&
      !all(c("seq_id", "pos", "letter") %in% names(mapping))) {
    for (layer in char_layers) {
      cand <- ggchord_character_mapping(layer, plot)
      if (all(c("seq_id", "pos", "letter") %in% names(cand))) {
        mapping <- cand
        claim_layer <- layer$ggchord_layer_id
        break
      }
    }
  }
  cells <- ggchord_character_table(source_data, mapping, "coord_grid() plot data",
    alphabet = alphabet, gap_chars = gap_chars, aligned = aligned)
  if (details) return(list(cells = cells, source = source_data, mapping = mapping,
    layer_id = claim_layer, gap_chars = gap_chars, aligned = aligned))
  cells
}

ggchord_character_mapping <- function(layer, plot) {
  mapping <- layer$ggchord_address %||% aes()
  if (isTRUE(layer$inherit.aes))
    for (key in setdiff(names(plot$mapping), names(mapping))) mapping[[key]] <- plot$mapping[[key]]
  mapping
}

ggchord_check_grid_role_names <- function(mapping, caller) {
  if ("alphabet" %in% names(mapping))
    ggchord_stop(caller, ": pass alphabet as a layer parameter (alphabet = ...), not inside aes()")
  if ("alignment_id" %in% names(mapping))
    ggchord_stop(caller, ": alignment_id is not an aesthetic; use as_ggchord_alignment() or aligned = TRUE")
  if ("row_id" %in% names(mapping))
    ggchord_stop(caller, ": derive rows from seq_id (use instance_id when one seq_id appears on multiple rows)")
  if ("column" %in% names(mapping))
    ggchord_stop(caller, ": use pos for grid positions (use source_pos for separate ungapped source coordinates)")
  invisible(NULL)
}

ggchord_character_table <- function(data, mapping, caller, alphabet = NULL,
    gap_chars = c("-", "."), aligned = NULL) {
  mapping <- mapping %||% aes()
  ggchord_check_grid_role_names(mapping, caller)
  prepared <- inherits(data, "ggchord_grid_df")
  role_keys <- c("seq_id", "pos", "letter", "instance_id", "source_pos")
  if (prepared && !any(role_keys %in% names(mapping))) {
    out <- as.data.frame(data)
    if ("strand" %in% names(mapping)) {
      orig_strand <- as.character(data$strand)
      out <- ggchord_map_roles(out, mapping, "strand", caller)
      if ("source_verified" %in% names(out) && !identical(as.character(out$strand), orig_strand))
        out$source_verified <- rep(FALSE, nrow(out))
    }
    if (!is.null(alphabet)) {
      existing <- unique(as.character(out$alphabet))
      existing <- existing[!is.na(existing) & nzchar(existing)]
      if (length(existing) && any(existing != alphabet))
        ggchord_stop(caller, ": alphabet parameter conflicts with prepared cell table")
      out$alphabet <- rep(alphabet, nrow(out))
    }
    if (isTRUE(aligned) && is.null(out[["alignment_id"]]))
      out$alignment_id <- rep("grid", nrow(out))
    return(ggchord_alignment_cells(out, caller, gap_chars = gap_chars))
  }
  if (prepared) {
    if (!"seq_id" %in% names(mapping) && "seq_id" %in% names(data))
      mapping$seq_id <- rlang::new_quosure(rlang::sym("seq_id"), emptyenv())
    if (!"letter" %in% names(mapping) && "letter" %in% names(data))
      mapping$letter <- rlang::new_quosure(rlang::sym("letter"), emptyenv())
    if (!"pos" %in% names(mapping) && "column" %in% names(data))
      mapping$pos <- rlang::new_quosure(rlang::sym("column"), emptyenv())
    if (!"strand" %in% names(mapping) && "strand" %in% names(data))
      mapping$strand <- rlang::new_quosure(rlang::sym("strand"), emptyenv())
  }
  ggchord_required_mapping(mapping, c("seq_id", "pos", "letter"), caller)
  mapped <- ggchord_map_roles(data, mapping,
    c("seq_id", "pos", "letter", "instance_id", "source_pos", "strand"), caller)
  mapped <- as.data.frame(mapped)
  if (!prepared) {
    # Never let unmapped source-assertion columns in a plain table masquerade
    # as verified provenance or reference metadata.
    strip <- c("source_verified", "source_length", "source_circular",
      "source_scope", "alignment_id", "seq_unit", "locus_id", "local_position")
    if (!"strand" %in% names(mapping)) strip <- c(strip, "strand")
    for (col in strip) mapped[[col]] <- NULL
  }
  grid_col <- mapped$pos
  ggchord_project_integer(grid_col, "pos", caller)
  letter_chr <- as.character(mapped$letter)
  is_gap <- letter_chr %in% gap_chars
  row_id <- if ("instance_id" %in% names(mapping)) as.character(mapped$instance_id) else
    if (prepared && "row_id" %in% names(data)) as.character(data$row_id) else as.character(mapped$seq_id)
  # A source registration belongs to a row, not to the entire grid.
  # Recalculate only rows whose coordinate correspondence has changed.
  rederive <- rep(!prepared, nrow(mapped))
  if (prepared) {
    changed_rows <- function(changed) row_id %in% row_id[is.na(changed) | changed]
    seq_changed <- changed_rows(as.character(mapped$seq_id) != as.character(data$seq_id))
    gap_changed <- changed_rows(is_gap != (data$is_gap %||% (as.character(data$letter) %in% gap_chars)))
    letter_changed <- changed_rows(toupper(letter_chr) != toupper(as.character(data$letter)))
    strand_changed <- changed_rows(as.character(mapped$strand) != as.character(data$strand))
    pos_changed <- rep(FALSE, nrow(mapped))
    if ("source_pos" %in% names(mapping)) {
      supplied <- mapped$source_pos
      pos_changed <- changed_rows(is.na(supplied) != is.na(data$pos) |
        (!is.na(supplied) & !is.na(data$pos) & supplied != data$pos))
    }
    rederive <- seq_changed | gap_changed
    if (is.null(data$pos)) rederive[] <- TRUE
    if (any(seq_changed)) {
      # A new accession does not inherit the old sequence's length or topology.
      for (field in intersect(c("source_length", "source_circular"), names(mapped)))
        mapped[[field]][seq_changed] <- NA
    }
    invalid <- rederive | letter_changed | strand_changed | pos_changed
    if (!is.null(mapped$source_verified)) mapped$source_verified[invalid] <- FALSE
    # A window's old source-to-local transform is no longer meaningful
    # after changing its reference or the actual source correspondence.
    transformed <- rederive | pos_changed
    for (field in intersect(c("locus_id", "local_position"), names(mapped)))
      mapped[[field]][transformed] <- NA
  }
  if ("source_pos" %in% names(mapping)) {
    bio_pos <- mapped$source_pos
    # Providing an explicit source coordinate is an assertion of provenance,
    # even when the input previously represented a local fragment.
    mapped$source_scope <- rep("source", nrow(mapped))
    if (is.null(mapped$source_verified))
      mapped$source_verified <- rep(FALSE, nrow(mapped))
  } else {
    bio_pos <- if (prepared) data$pos else rep(NA_real_, nrow(mapped))
    if (is.null(bio_pos)) bio_pos <- rep(NA_real_, nrow(mapped))
    if (any(rederive)) {
      mapped$source_scope <- mapped$source_scope %||% rep("source", nrow(mapped))
      mapped$source_scope[rederive] <- "fragment"
      mapped$source_verified <- mapped$source_verified %||% rep(FALSE, nrow(mapped))
      mapped$source_verified[rederive] <- FALSE
      # Recomputed local positions cannot assert the extent of the old source.
      for (field in intersect(c("source_length", "source_circular"), names(mapped)))
        mapped[[field]][rederive] <- NA
      bio_pos[rederive] <- NA_real_
      rows <- split(which(rederive), row_id[rederive])
      for (idx in rows) {
        ord <- idx[order(grid_col[idx], method = "radix")]
        present <- !is_gap[ord]
        if (!any(present)) next
        if (any(is_gap[ord])) {
          bio_pos[ord[present]] <- seq_len(sum(present))
        } else {
          bio_pos[ord] <- grid_col[ord]
        }
      }
    }
  }
  mapped$row_id <- row_id
  mapped$column <- grid_col
  mapped$pos <- bio_pos
  mapped$is_gap <- is_gap
  if (!is.null(alphabet)) {
    if (prepared && "alphabet" %in% names(data)) {
      existing <- unique(as.character(data$alphabet))
      existing <- existing[!is.na(existing) & nzchar(existing)]
      if (length(existing) && any(existing != alphabet))
        ggchord_stop(caller, ": alphabet parameter conflicts with prepared cell table")
    }
    mapped$alphabet <- rep(alphabet, nrow(mapped))
  } else if (prepared && "alphabet" %in% names(data)) {
    mapped$alphabet <- as.character(data$alphabet)
  } else {
    mapped$alphabet <- rep(NA_character_, nrow(mapped))
  }
  mapped$seq_unit <- as.character(ifelse(!is.na(mapped$alphabet) & mapped$alphabet == "AA", "aa", "bp"))
  if (isTRUE(aligned) && is.null(mapped[["alignment_id"]]))
    mapped$alignment_id <- rep("grid", nrow(mapped))
  ggchord_alignment_cells(mapped, caller, gap_chars = gap_chars)
}

ggchord_alignment_cells <- function(data, caller, gap_chars = c("-", ".")) {
  ggchord_require_columns(data, ggchord_alignment_columns, caller)
  if (anyDuplicated(names(data))) ggchord_stop(caller, ": duplicate column names")
  if (any(c("display_col", "display_row") %in% names(data)))
    ggchord_stop(caller, ": display_col and display_row are reserved geometry fields")
  data <- as.data.frame(data)
  for (field in intersect(c("seq_id", "row_id", "letter", "alignment_id"), names(data))) {
    v <- data[[field]]
    if (!(is.character(v) || is.factor(v)) || !is.null(dim(v)) ||
        anyNA(v) || any(!nzchar(trimws(v))))
      ggchord_stop(caller, ": ", field, " must contain nonempty strings")
    data[[field]] <- as.character(v)
  }
  if (!"alphabet" %in% names(data)) {
    data$alphabet <- rep(NA_character_, nrow(data))
  } else {
    v <- data[["alphabet"]]
    if (is.logical(v) && all(is.na(v))) v <- rep(NA_character_, length(v))
    if (!(is.character(v) || is.factor(v)) || !is.null(dim(v)) ||
        any(!is.na(v) & !nzchar(trimws(as.character(v)))))
      ggchord_stop(caller, ": alphabet must contain nonempty strings or NA")
    data$alphabet <- as.character(v)
  }
  if ("alignment_id" %in% names(data) && length(unique(data$alignment_id)) > 1L)
    ggchord_stop(caller, ": select one alignment_id")
  if (is.logical(data$pos) && all(is.na(data$pos))) data$pos <- as.numeric(data$pos)
  if (!is.numeric(data$pos) || !is.null(dim(data$pos)) || any(is.nan(data$pos)))
    ggchord_stop(caller, ": pos must be a numeric vector; use NA for gaps")
  if (is.null(data[["is_gap"]])) data$is_gap <- data$letter %in% gap_chars
  if (is.null(data[["source_scope"]]))
    data$source_scope <- rep("source", nrow(data))
  scope <- data[["source_scope"]]
  if (!(is.character(scope) || is.factor(scope)) || !is.null(dim(scope)) ||
      any(!scope %in% c("source", "fragment")))
    ggchord_stop(caller, ": source_scope must be 'source' or 'fragment'")
  data$source_scope <- as.character(scope)
  if (is.null(data[["strand"]])) data$strand <- rep("+", nrow(data))
  if (is.null(data[["seq_unit"]]))
    data$seq_unit <- as.character(ifelse(!is.na(data$alphabet) & data$alphabet == "AA", "aa", "bp"))
  for (name in c("row_id", "seq_id", "letter", "strand", "seq_unit"))
    if (anyNA(data[[name]]) || any(!nzchar(as.character(data[[name]]))))
      ggchord_stop(caller, ": missing cell metadata: ", name)
  ggchord_project_integer(data$column, "column", caller)
  if (!is.logical(data$is_gap) || anyNA(data$is_gap) ||
      any(data$is_gap != is.na(data$pos)) || any(!data$strand %in% c("+", "-")) ||
      any(!data$seq_unit %in% c("bp", "aa")) ||
      any(nchar(as.character(data$letter)) != 1L | grepl("[[:space:]]", as.character(data$letter))) ||
      any(data$is_gap != (data$letter %in% gap_chars)))
    ggchord_stop(caller, ": inconsistent gap, strand, unit or character metadata")
  ggchord_project_integer(data$pos[!data$is_gap], "pos", caller)
  if (any(c(data$column, data$pos[!data$is_gap]) > 2^53 - 1))
    ggchord_stop(caller, ": coordinates must be exact positive integers")
  size <- data[["source_length"]]
  if (!is.null(size) && (!is.null(dim(size)) || any(ggchord_alignment_invalid_length(size)) ||
      any(data$pos > size, na.rm = TRUE)))
    ggchord_stop(caller, ": source_length must be a positive exact integer covering every known position")
  circular <- data[["source_circular"]]
  if (!is.null(circular) && (!is.logical(circular) || !is.null(dim(circular))))
    ggchord_stop(caller, ": source_circular must be logical")
  for (field in intersect(c("seq_unit", "source_length", "source_circular"), names(data))) {
    value <- data[[field]]
    known <- which(data$source_scope == "source" & !is.na(value))
    first <- known[match(data$seq_id[known], data$seq_id[known])]
    if (any(value[known] != value[first]))
      ggchord_stop(caller, ": conflicting ", field, " declarations for one source sequence")
  }
  # Index row membership once. Preserve the first-occurrence validation
  # order so malformed rows still identify the same offending row.
  ids <- unique(data$row_id)
  rows <- split(seq_len(nrow(data)), factor(data$row_id, levels = ids))
  for (i in seq_along(ids)) {
    id <- ids[i]
    d <- data[rows[[i]], , drop = FALSE]
    if (length(unique(d$source_scope)) != 1L)
      ggchord_stop(caller, ": conflicting source_scope declarations for row '", id, "'")
    alphabet <- unique(as.character(d$alphabet))
    alphabet <- alphabet[!is.na(alphabet) & nzchar(alphabet)]
    if (length(alphabet) > 1L)
      ggchord_stop(caller, ": inconsistent declared alphabet for '", id, "'")
    if (length(alphabet) == 1L) {
      allowed <- ggchord_alphabet_letters(alphabet)
      if (is.null(allowed) || any(!toupper(d$letter[!d$is_gap]) %in% allowed) ||
          any(d$seq_unit != if (alphabet == "AA") "aa" else "bp"))
        ggchord_stop(caller, ": inconsistent declared alphabet for '", id, "'")
    }
    if (anyDuplicated(d$column) || anyDuplicated(d$pos[!d$is_gap]) ||
        length(unique(d$seq_id)) != 1L || length(unique(d$strand)) != 1L ||
        length(unique(d$seq_unit)) != 1L)
      ggchord_stop(caller, ": ambiguous source/column registration for '", id, "'")
  }
  out <- ggchord_mark_table(as.data.frame(data), "grid")
  attr(out, "ggchord_gap_chars") <- gap_chars
  out
}

# Focus keeps source IDs and positions on cells, not the local ruler's ID
# and coordinates. Compare declared full lengths only with full lengths.
ggchord_grid_check_reference <- function(cells, reference) {
  root <- ggchord_focus_source(reference)
  source <- cells$source_scope == "source"
  at <- match(cells$seq_id, root$seq_id)
  at[!source] <- match(cells$seq_id[!source], reference$seq_id)
  selected <- rep(FALSE, nrow(cells))
  if (all(c("locus_id", "local_position") %in% names(cells))) {
    locus <- match(cells$locus_id, reference$seq_id)
    selected <- source & !is.na(locus)
    at[selected] <- locus[selected]
  }
  if (anyNA(at) || any(cells$seq_id[source] != root$seq_id[at[source]]))
    ggchord_stop("Grid observations conflict with the declared sequence references: unknown source or locus")
  repeated <- duplicated(root$seq_id) | duplicated(root$seq_id, fromLast = TRUE)
  if (any(source & repeated[at] & !selected))
    ggchord_stop("Grid observations match multiple reference windows; use cells with an explicit locus_id and local_position")
  local <- cells$pos - ifelse(source, root$origin[at] - 1, 0)
  if (any(local < 1 | local > reference$length[at], na.rm = TRUE) ||
      any(cells$seq_unit != reference$seq_unit[at]))
    ggchord_stop("Grid observations conflict with the declared sequence references: position or unit")
  if (any(selected) && (!is.numeric(cells$local_position) ||
      !isTRUE(all.equal(local[selected], cells$local_position[selected], tolerance = 0, check.attributes = FALSE))))
    ggchord_stop("Grid local_position disagrees with the selected source window")
  full <- root$length[at]
  size <- cells[["source_length"]]
  if (!is.null(size) && any(source & !is.na(size) & !is.na(full) & size != full))
    ggchord_stop("Grid source_length disagrees with the declared full reference length")
  circular <- cells[["source_circular"]]
  # A cropped window is linear even when its original source is circular.
  whole <- source & root$origin[at] == 1 & !is.na(full) & reference$length[at] == full
  topology <- reference$topology[at]
  if (!is.null(circular) && any(whole & !is.na(topology) & !is.na(circular) &
      circular != (topology == "circular")))
    ggchord_stop("Grid source_circular disagrees with the declared reference topology")
  invisible(NULL)
}

ggchord_alignment_layout <- function(built, data) {
  caller <- "Registered character panel"
  coord <- built$layout$coord
  if (!inherits(coord, "CoordCartesian") || inherits(coord, "CoordFlip") ||
      !inherits(built$plot$facet, "FacetNull")) ggchord_stop(caller, ": requires single-panel Cartesian coordinates")
  xs <- built$layout$panel_scales_x[[1L]]; ys <- built$layout$panel_scales_y[[1L]]
  frame <- coord$grid_frame
  if (xs$is_discrete() || !xs$get_transformation()$name %in% c("identity", "reverse") ||
      (is.null(frame) && !ys$is_discrete()))
    ggchord_stop(caller, ": use identity/reverse x and discrete accession y scales")
  layers <- which(vapply(built$plot$layers, function(l) inherits(l$geom, "GeomResidue") &&
    !inherits(l$geom, "GeomGridConsensus"), logical(1)))
  if (!length(layers)) ggchord_stop(caller, ": geom_grid is required")
  if (any(!vapply(built$plot$layers[layers], function(layer)
      inherits(layer$position, "PositionIdentity"), logical(1))))
    ggchord_stop(caller, ": residue Position must be identity")
  data$display_column <- data$column
  data$display_row <- as.character(data$row_id)
  data$display_y <- if (ys$is_discrete()) ys$map(data$display_row) else rep(NA_real_, nrow(data))
  if (!is.null(frame)) {
    data <- ggchord_grid_cells(data, frame)
    slots <- frame$blocks
    addresses <- match(paste(data$row_id, data$column, sep = "\r"),
      paste(slots$row_id, slots$column, sep = "\r"))
    data$display_y <- data$display_row
    data$display_row <- slots$instance[addresses]
    data$display_column <- data$display_col
  }
  native_grid <- !is.null(frame) && inherits(coord, "CoordGrid")
  if (native_grid) {
    # Restrict the registry to the union of the actual, already validated
    # observation layers. An optional overlay must not duplicate hit targets.
    registry <- ggchord_grid_cell_key(data)
    visible <- lapply(layers, function(i) {
      chosen <- built$plot$layers[[i]]$data
      if (!is.data.frame(chosen) || !all(c("row_id", "column") %in% names(chosen)))
        ggchord_stop(caller, ": missing registered cell identity")
      at <- match(ggchord_grid_cell_key(chosen), registry)
      ink <- built$data[[i]]
      if (anyNA(at) || anyDuplicated(at) || length(at) != nrow(ink) ||
          (length(at) && (!isTRUE(all(ink$x == xs$transform(data$display_column[at]))) ||
           !isTRUE(all(ink$y == data$display_y[at])) ||
           !identical(as.character(ink$label), data$letter[at]))))
        ggchord_stop(caller, ": displayed rows conflict with the registered cells")
      at
    })
    data <- data[sort(unique(unlist(visible, use.names = FALSE))), , drop = FALSE]
  }
  observed <- do.call(rbind, lapply(built$data[layers], function(d) {
    if (!nrow(d)) return(data.frame(x = numeric(), y = numeric(), label = character()))
    d[c("x", "y", "label")]
  }))
  key <- function(x, y, label) paste(x, y, label, sep = "\r")
  expected <- key(xs$transform(data$display_column), data$display_y, data$letter)
  positions <- coord$transform(observed, built$layout$panel_params[[1L]])
  # An explicit native Grid viewport crops paint, not the registered cells.
  # Ordinary registered Cartesian plots still require every centre in view.
  outside <- function(value, centre, limits) {
    off <- value < 0 | value > 1
    if (!any(off)) return(FALSE)
    if (!native_grid || !is.numeric(limits) || length(limits) != 2L ||
        any(is.infinite(limits) | is.nan(limits))) return(TRUE)
    if (!anyNA(limits)) limits <- sort(limits)
    cropped <- (!is.na(limits[1L]) & centre < limits[1L]) |
      (!is.na(limits[2L]) & centre > limits[2L])
    any(off & !cropped)
  }
  if (!setequal(expected, key(observed$x, observed$y, observed$label)) ||
      any(!is.finite(positions$x) | !is.finite(positions$y)) ||
      outside(positions$x, observed$x, coord$limits$x) ||
      outside(positions$y, observed$y, coord$limits$y))
    ggchord_stop(caller, ": registered cells no longer match rendered residue positions/labels")
  ids <- unique(data$display_row)
  list(character = TRUE, seqs = ids, character_data = data,
    display_instances = data.frame(instance_id = ids,
      row_id = as.character(data$row_id[match(ids, data$display_row)]),
      seq_id = as.character(data$seq_id[match(ids, data$display_row)]), key = ids),
    seq_unit = unique(data$seq_unit))
}

ggchord_alignment_interval_index <- function(panel) {
  d <- panel$layout$character_data
  membership <- unique(d[c("seq_id", "display_row")])
  list(by_entity = split(membership$display_row, membership$seq_id),
    rows = split(seq_len(nrow(d)), d$display_row), observed = new.env(parent = emptyenv()))
}

ggchord_alignment_interval <- function(panel, id, entity, start, end, instance, point = FALSE,
    location_type = NULL, index = NULL) {
  d <- panel$layout$character_data
  candidates <- list()
  rows <- if (is.null(index)) unique(d$display_row[d$seq_id == entity]) else
    index$by_entity[[as.character(entity)]]
  for (row in rows) {
    if (!is.null(instance) && row != instance) next
    if (is.null(index)) {
      a <- d[d$display_row == row, , drop = FALSE]
    } else {
      # A registered display row can serve many endpoint queries. Keep only
      # the columns needed for exact interval validation and source address.
      key <- as.character(row)
      cached <- index$observed[[key]]
      if (is.null(cached)) {
        fields <- c("pos", "column", "is_gap", "strand", "display_column", "display_y",
          "seq_unit", "source_length", "reference_namespace", "source_scope")
        a <- d[index$rows[[key]], intersect(fields, names(d)), drop = FALSE]
        ordered <- a[order(a$column), , drop = FALSE]
        spans <- ggchord_grid_span_index(ordered)
        if (!is.null(spans)) a <- ordered
        # Endpoint metadata is normally constant within one displayed row.
        # If not, retain the complete interval when deriving its unique values.
        constant <- all(vapply(a[intersect(c("source_length", "reference_namespace",
          "source_scope"), names(a))], function(x) length(unique(x[!a$is_gap])) <= 1L,
          logical(1)))
        cached <- list(cells = a, spans = spans,
          slots = ggchord_grid_slot_runs(a$display_column), constant = constant)
        index$observed[[key]] <- cached
      }
      a <- cached$cells
    }
    if (!is.null(index) && !is.null(cached$spans)) {
      limits <- range(start, end)
      span <- ggchord_grid_indexed_span(cached$spans, limits[1L], limits[2L], "source")
      first <- span[1L, 1L]
      last <- span[1L, 2L]
      if (is.na(first) || is.na(a$display_column[first]) ||
          is.na(a$display_column[last]) ||
          !ggchord_grid_indexed_slots(cached$slots, first, last)) next
      span <- if (cached$constant) unique(c(first, last)) else seq.int(first, last)
    } else {
      span <- ggchord_grid_source_span(a, c(start, end))
      if (is.null(span) || !ggchord_grid_consecutive_slots(a$display_column[span])) next
    }
    a <- a[span[!a$is_gap[span]], , drop = FALSE]
    strand_sign <- if (a$strand[1L] == "+") 1 else -1
    col_dir <- if (nrow(cached$cells) > 1L) {
      dcol <- diff(cached$cells$display_column[1:2])
      if (is.finite(dcol) && dcol != 0) sign(dcol) else 1
    } else 1
    display_sign <- strand_sign * col_dir
    ends <- match(c(start, end), a$pos)
    # Source boundaries flank exact endpoint cells; interior gap columns are retained.
    type <- location_type %||% ggchord_location_type(NULL, interval = !point)
    x <- if (point) a$display_column[ends[1L]] +
      (ggchord_cell_edge(1, type)-.5)*display_sign else {
      if (start > end) type <- rev(type)
      a$display_column[ends] + (ggchord_cell_edge(rep(1,2),type)-.5)*display_sign
    }
    candidates[[length(candidates) + 1L]] <- list(panel = id, key = row, instance = row,
      entity = entity, origin = 1, start = start, end = end, unit = a$seq_unit[1L],
      character_x = x, character_y = a$display_y[1L], point = point, facet = 1L, facet_key = list(),
      reference_length = if (length(unique(a$source_length)) == 1L) unique(a$source_length),
      reference_namespace = if (length(unique(a$reference_namespace)) == 1L) unique(a$reference_namespace),
      fragment = identical(unique(a$source_scope), "fragment"))
  }
  candidates
}

ggchord_alignment_front <- function(panel, endpoint) {
  built <- panel$built
  xs <- built$layout$panel_scales_x[[1L]]
  xy <- data.frame(x = xs$transform(endpoint$character_x), y = endpoint$character_y)
  projected <- built$layout$coord$transform(xy, built$layout$panel_params[[1L]])
  lower <- upper <- xy
  lower$y <- lower$y - .5; upper$y <- upper$y + .5
  lower <- built$layout$coord$transform(lower, built$layout$panel_params[[1L]])
  upper <- built$layout$coord$transform(upper, built$layout$panel_params[[1L]])
  if (any(!is.finite(c(projected$x, projected$y))) ||
      any(projected$x < 0 | projected$x > 1 | projected$y < 0 | projected$y > 1))
    ggchord_stop("Registered character panel: selected source boundary is outside visible limits")
  bounds <- panel$context$panel_bounds_mm
  data.frame(position_boundary = if (isTRUE(endpoint$point)) NA_real_ else
      if (endpoint$end >= endpoint$start) c(endpoint$start - 1, endpoint$end) else
        c(endpoint$start, endpoint$end - 1),
    source_position = if (isTRUE(endpoint$point)) endpoint$start else NA_real_, facet_panel = 1L,
    local_x = endpoint$character_x, local_y = as.numeric(xy$y),
    x = bounds[1] + projected$x * diff(bounds[1:2]), y = bounds[3] + projected$y * diff(bounds[3:4]),
    normal_x = 0, normal_y = 1, tangent_x = -1, tangent_y = 0,
    cell_half_height_mm = abs(upper$y - lower$y) * diff(bounds[3:4]) / 2)
}

ggchord_alignment_facing_front <- function(front, other, panel) {
  if (is.null(front$cell_half_height_mm)) return(front)
  bounds <- panel$context$panel_bounds_mm
  point <- !all(is.na(front$source_position))
  dy <- mean(other$y) - mean(front$y)
  dx <- mean(other$x) - mean(front$x)
  x_step <- 0
  if (point) {
    layout <- panel$built$layout
    scale <- layout$panel_scales_x[[1L]]
    sides <- data.frame(x = scale$transform(front$local_x + c(-.5, .5)), y = front$local_y)
    edges <- layout$coord$transform(sides, layout$panel_params[[1L]])
    x_step <- diff(edges$x) * diff(bounds[1:2]) / 2
  }
  if (point && abs(dx) * front$cell_half_height_mm > abs(dy * x_step)) {
    direction <- sign(dx)
    front$local_x <- front$local_x + direction * sign(x_step) * .5
    front$x <- front$x + direction * abs(x_step)
    front$normal_x <- front$tangent_y <- direction
    front$normal_y <- front$tangent_x <- 0
  } else {
    direction <- if (dy < 0) -1 else 1
    front$local_y <- front$local_y + direction * .5
    front$y <- front$y + direction * front$cell_half_height_mm
    front$normal_y <- direction
    front$tangent_x <- -direction
  }
  if (any(front$x < bounds[1L] - 1e-7 | front$x > bounds[2L] + 1e-7 |
          front$y < bounds[3L] - 1e-7 | front$y > bounds[4L] + 1e-7)) {
    kind <- if (point) "point" else "interval"
    ggchord_stop("Fusion: the facing edge of a registered Grid ", kind, " is outside visible limits")
  }
  front
}

ggchord_check_character_origin <- function(q, s, caller) {
  for (endpoint in list(q, s)) {
    if (isTRUE(endpoint$fragment))
      ggchord_stop(caller, ": fragment-local coordinates require an explicit source mapping before linking")
  }
}
