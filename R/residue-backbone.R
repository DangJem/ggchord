# Resolve real letters before faceting, while the registered references still
# carry their biological IDs. Keep the data for mappings and per-panel reuse.
ggchord_backbone_residues <- function(layer, plot) {
  caller <- "geom_residue()"
  if (isTRUE(plot$coordinates$ggchord_dotplot))
    ggchord_stop(caller, ": a dotplot uses paired query and subject positions; use a separate character panel")
  if (!is.null(layer$geom_params$line_width))
    ggchord_stop(caller, ": line_width wraps a Cartesian alignment, not a sequence path")
  seqs <- ggchord_magnify_reference_strings(plot, plot$ggchord$data$seq_data)
  roots <- ggchord_focus_source(seqs)
  windows <- plot$ggchord$sequence_layout$windows
  cells <- if (!is_waiver(layer$data)) layer$layer_data(seqs)
  if (!is.null(cells)) {
    if (!is.data.frame(cells)) ggchord_stop(caller, ": data must supply a source-registered character table")
    cells <- ggchord_alignment_cells(cells, caller, register_grid = FALSE)
    cells <- cells[!cells$is_gap, , drop = FALSE]
    if (any(!cells$source_accver %in% roots$accver))
      ggchord_stop(caller, ": a character names an unknown source reference")
    if (nrow(cells) && (is.null(cells$source_scope) || any(!cells$source_scope %in% "source")))
      ggchord_stop(caller, ": supply source_data to as_ggchord_alignment() to locate a fragment on a backbone")
    if (!is.null(cells$instance_id)) {
      ids <- windows$instance_id %||% seqs$accver
      if (isTRUE(plot$coordinates$ggchord_sankey)) ids <- c(paste0("left:", ids), paste0("right:", ids))
      if (any(!is.na(cells$instance_id) & !cells$instance_id %in% ids))
        ggchord_stop(caller, ": unknown residue display instance")
    }
  }
  per_reference <- lapply(seq_len(nrow(seqs)), function(i) {
    ref <- seqs[i, , drop = FALSE]
    if (is.null(cells)) {
      spans <- if (is.null(windows)) data.frame(start = 1, end = ref$length) else
        windows[windows$accver == ref$accver, c("start", "end"), drop = FALSE]
      if (!nrow(spans)) return(NULL)
      spans$accver <- ref$accver
      spans$sequence_unit <- ref$sequence_unit
      # Validate the complete string just once, irrespective of repeated windows.
      recipe <- ggchord_magnify_residue_reference(ref, spans[1L, , drop = FALSE])
      if (!is.null(recipe$reason)) ggchord_stop(caller,
        ": supply a reference sequence and its alphabet, or data from as_ggchord_alignment(): ", recipe$reason)
      positions <- unlist(Map(seq.int, spans$start, spans$end), use.names = FALSE)
      first <- !duplicated(positions)
      pos <- positions[first]
      d <- ref[rep(1L, length(pos)), setdiff(names(ref), "sequence"), drop = FALSE]
      letters <- strsplit(substring(recipe$strings, spans$start, spans$end), "", fixed = TRUE)
      d$symbol <- unlist(letters, use.names = FALSE)[first]
      d$alphabet <- recipe$alphabet
      d$source_accver <- roots$accver[i]
      d$source_position <- roots$origin[i] + pos - 1
    } else {
      keep <- cells$source_accver == roots$accver[i]
      if (all(c("locus_id", "local_position") %in% names(cells)))
        keep <- keep & cells$locus_id == ref$accver
      d <- cells[keep, , drop = FALSE]
      if (any(d$sequence_unit != ref$sequence_unit))
        ggchord_stop(caller, ": character and reference units differ for ", ref$accver)
      alphabet <- ref[["alphabet"]]
      if (length(alphabet) && !is.na(alphabet) && any(d$alphabet != toupper(alphabet)))
        ggchord_stop(caller, ": character and reference alphabets differ for ", ref$accver)
      if (is.finite(roots$length[i]) &&
          any(d$source_length != roots$length[i], na.rm = TRUE))
        ggchord_stop(caller, ": character and reference source lengths differ for ", ref$accver)
      if (is.finite(roots$length[i]) && any(d$source_position > roots$length[i]))
        ggchord_stop(caller, ": character outside the source reference ", roots$accver[i])
      pos <- d$source_position - roots$origin[i] + 1
      keep <- pos >= 1 & pos <= ref$length
      pos <- pos[keep]
      d <- d[keep, , drop = FALSE]
      d$alignment_row <- as.character(d$alignment_row %||% d$accver)
      d$accver <- rep(ref$accver, nrow(d))
      for (field in setdiff(names(ref), c(names(d), "sequence"))) d[[field]] <- rep(ref[[field]], nrow(d))
    }
    d$.residue_pos <- pos
    d
  })
  data <- do.call(rbind, per_reference)
  out <- ggproto(NULL, layer, data = data, ggchord_backbone_residue = TRUE,
    geom = GeomBackboneResidue)
  styles <- c(names(layer$mapping), names(layer$aes_params), if (layer$inherit.aes) names(plot$mapping))
  paints <- layer$geom_params$representation != "text" || layer$geom_params$overflow == "tile"
  if (paints && !"fill" %in% styles && length(unique(data$alphabet)) == 1L) {
    out$mapping <- out$mapping %||% aes()
    out$mapping$fill <- aes(fill = symbol)$fill
    out$ggchord_default_residue_fill <- TRUE
  }
  out
}

# Use the same origin, oriented backbone and panel frames as source-position
# queries and Fusion. Probe a short tangent on both sides of the base centre.
ggchord_project_residues <- function(data, layout) {
  data$.residue_x <- data$.residue_y <- data$.residue_dx <- data$.residue_dy <- numeric(nrow(data))
  panels <- split(data, data$PANEL, drop = TRUE)
  step <- .025
  project <- function(panel) {
    frame <- layout$panel_references[[as.integer(panel$PANEL[1L])]] %||% layout
    instances <- frame$display_instances
    pieces <- lapply(frame$seqs, function(key) {
      row <- if (!is.null(instances)) instances[match(key, instances$key), , drop = FALSE]
      id <- row$accver %||% key
      lo <- row$window_start %||% 1
      hi <- row$window_end %||% Inf
      keep <- panel$accver == id & panel$.residue_pos >= lo & panel$.residue_pos <= hi
      if (!is.null(panel$instance_id))
        keep <- keep & (is.na(panel$instance_id) | panel$instance_id == (row$instance_id %||% key))
      d <- panel[keep, , drop = FALSE]
      if (!nrow(d)) return(NULL)
      pos <- ggchord_residue_center(d$.residue_pos - lo + 1)
      if (anyDuplicated(pos)) ggchord_stop("geom_residue(): multiple letters at one backbone position; select one alignment row per layer")
      xy <- function(p) ggchord_panel_backbone_frame(frame, key, p)$xy
      centre <- xy(pos)
      delta <- (xy(pos + step) - xy(pos - step)) / (2 * step)
      d$.residue_x <- centre[, 1L]
      d$.residue_y <- centre[, 2L]
      d$.residue_dx <- centre[, 1L] + delta[, 1L]
      d$.residue_dy <- centre[, 2L] + delta[, 2L]
      d
    })
    do.call(rbind, pieces)
  }
  do.call(rbind, lapply(panels, project)) %||% data[FALSE, , drop = FALSE]
}
