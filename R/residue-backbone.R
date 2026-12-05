# Resolve real letters before faceting, while the registered references still
# carry their biological IDs. Keep the data for mappings and per-panel reuse.
ggchord_backbone_residues <- function(layer, plot) {
  caller <- "geom_residue()"
  if (isTRUE(plot$coordinates$ggchord_dotplot))
    ggchord_stop(caller, ": a dotplot uses paired query and subject positions; use a separate character panel")
  seqs <- plot$ggchord$data$seq_data
  roots <- ggchord_focus_source(seqs)
  if (is_waiver(layer$data)) ggchord_stop(caller,
    ": supply a residue table in data with accver, pos, letter and alphabet")
  bases <- layer$layer_data(seqs)
  ggchord_require_columns(bases, c("accver", "pos", "letter", "alphabet"), caller)
  if (anyNA(bases$accver) || any(!bases$accver %in% roots$accver))
    ggchord_stop(caller, ": a residue names an unknown source reference")
  ggchord_project_integer(bases$pos, "pos", caller)
  if (any(bases$pos > 2^53 - 1))
    ggchord_stop(caller, ": pos must be an exact source coordinate")
  if (!is.null(bases$instance_id)) {
    ids <- plot$ggchord$sequence_layout$windows$instance_id %||% seqs$accver
    if (isTRUE(plot$coordinates$ggchord_sankey))
      ids <- c(paste0("left:", ids), paste0("right:", ids))
    if (any(!is.na(bases$instance_id) & !bases$instance_id %in% ids))
      ggchord_stop(caller, ": unknown residue display instance")
  }
  per_reference <- lapply(seq_len(nrow(seqs)), function(i) {
    ref <- seqs[i, , drop = FALSE]
    d <- bases[bases$accver == roots$accver[i], , drop = FALSE]
    if (nrow(d)) {
      alphabet <- unique(as.character(d$alphabet))
      allowed <- if (length(alphabet) == 1L && !is.na(alphabet))
        switch(alphabet, DNA = "ACGTRYSWKMBDHVN", RNA = "ACGURYSWKMBDHVN",
          AA = "ACDEFGHIKLMNPQRSTVWYBXZJUO*")
      if (is.null(allowed) || any(!toupper(d$letter) %in% strsplit(allowed, "", fixed = TRUE)[[1L]]))
        ggchord_stop(caller, ": supply one observed letter per position in the declared alphabet for ", ref$accver)
      if (ref$sequence_unit != if (alphabet == "AA") "aa" else "bp")
        ggchord_stop(caller, ": residue alphabet and reference units differ for ", ref$accver)
      if (is.finite(roots$length[i]) && any(d$pos > roots$length[i]))
        ggchord_stop(caller, ": residue outside the source reference ", roots$accver[i])
    }
    d$.residue_pos <- d$pos - roots$origin[i] + 1
    d <- d[d$.residue_pos >= 1 & d$.residue_pos <= ref$length, , drop = FALSE]
    d$accver <- rep(ref$accver, nrow(d))
    for (field in setdiff(names(ref), c(names(d), "sequence"))) d[[field]] <- rep(ref[[field]], nrow(d))
    d
  })
  data <- do.call(rbind, per_reference)
  out <- ggproto(NULL, layer, data = data, ggchord_backbone_residue = TRUE,
    geom = GeomBackboneResidue)
  styles <- c(names(layer$mapping), names(layer$aes_params), if (layer$inherit.aes) names(plot$mapping))
  paints <- layer$geom_params$representation != "text" || layer$geom_params$overflow == "tile"
  if (paints && !"fill" %in% styles && length(unique(data$alphabet)) == 1L) {
    out$mapping <- out$mapping %||% aes()
    out$mapping$fill <- aes(fill = letter)$fill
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
      if (anyDuplicated(pos)) ggchord_stop("geom_residue(): multiple letters at one backbone position in the same layer")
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
