# Read named strings without guessing the alphabet, strand or reference.
ggchord_character_records <- function(sequences, alphabet, caller) {
  if (is.data.frame(sequences)) {
    ggchord_require_columns(sequences, c("seq_id", "sequence"), caller)
    ids <- as.character(sequences$seq_id)
    text <- sequences$sequence
  } else {
    ids <- names(sequences)
    text <- sequences
  }
  if (!is.character(text) || !length(text) || anyNA(text) || any(!nzchar(text)) ||
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    ggchord_stop(caller, ": supply nonempty strings with unique accession IDs")
  letters <- strsplit(unname(text), "", fixed = TRUE)
  valid <- ggchord_alphabet_letters(alphabet)
  if (any(!toupper(unlist(letters, use.names = FALSE)) %in% valid))
    ggchord_stop(caller, ": character outside the declared alphabet")
  setNames(letters, ids)
}

ggchord_alphabet_letters <- function(alphabet) {
  symbols <- switch(alphabet, DNA = "ACGTRYSWKMBDHVN", RNA = "ACGURYSWKMBDHVN",
    AA = "ACDEFGHIKLMNPQRSTVWYBXZJUO*")
  if (length(symbols)) strsplit(symbols, "", fixed = TRUE)[[1L]]
}

ggchord_residue_records <- function(sequences, alphabet, caller) {
  letters <- ggchord_character_records(sequences, alphabet, caller)
  widths <- lengths(letters)
  starts <- if (is.data.frame(sequences)) sequences[["start"]]
  starts <- starts %||% rep(1, length(letters))
  ggchord_project_integer(starts, "start", caller)
  if (any(starts > (2^53 - 1) - (widths - 1)))
    ggchord_stop(caller, ": residue interval exceeds the range of exact source coordinates")
  list(letters = letters, widths = widths, starts = starts)
}

#' Turn ungapped sequence strings into observations for a backbone
#'
#' @param sequences Named character vector, or a table with `seq_id` and
#'   `sequence`. Strings may have different lengths. For a fragment, the table
#'   may include `start`, the one-based position of its first letter.
#' @param pair Optional second strings with the same IDs and ranges, or
#'   `"complement"` for column-wise DNA or RNA complements.
#' @param pair_order Use aligned input or reverse the second input once.
#' @param alphabet One of `"DNA"`, `"RNA"` or `"AA"`, shared by these strings.
#' @return A data frame with `seq_id`, `pos`, `letter` and `alphabet` for
#'   [geom_residue()]. Letters retain their case and occupy successive
#'   positions from one, or from the supplied start. To draw gaps in aligned
#'   strings, use [as_ggchord_alignment()] and [geom_grid()].
#' @export
#' @examples
#' bases <- as_ggchord_residues(c(A = "ACTGACAG", B = "GATTACA"), "DNA")
#' head(bases)
#' as_ggchord_residues(c(A = "aTRy"), "DNA", pair = "complement")
as_ggchord_residues <- function(sequences, alphabet, pair = NULL, pair_order = "aligned") {
  caller <- "as_ggchord_residues()"
  alphabet <- ggchord_match_arg(alphabet, c("DNA", "RNA", "AA"))
  input <- ggchord_residue_records(sequences, alphabet, caller)
  records <- input$letters
  widths <- input$widths
  starts <- input$starts
  first <- data.frame(seq_id = rep(names(records), widths),
    pos = rep(starts, widths) + (sequence(widths) - 1),
    letter = unlist(records, use.names = FALSE), alphabet = alphabet,
    stringsAsFactors = FALSE)
  pair_order <- ggchord_match_choice(pair_order, c("aligned", "reverse"), "pair_order")
  if (is.null(pair)) {
    if (pair_order != "aligned") ggchord_stop("pair_order requires second input")
    return(ggchord_mark_table(first, "residue"))
  }
  derived <- identical(pair, "complement")
  second <- first
  if (derived) {
    if (alphabet == "AA" || pair_order != "aligned")
      ggchord_stop("Complement requires aligned DNA or RNA input")
    from <- paste(ggchord_alphabet_letters(alphabet), collapse = "")
    to <- if (alphabet == "DNA") "TGCAYRSWMKVHDBN" else "UGCAYRSWMKVHDBN"
    second$letter <- chartr(paste0(from, tolower(from)), paste0(to, tolower(to)), first$letter)
  } else {
    other <- ggchord_character_records(pair, alphabet, caller)
    if (!setequal(names(other), names(records))) ggchord_stop("Paired sequence IDs differ")
    index <- match(names(records), names(other))
    origins <- if (is.data.frame(pair)) pair[["start"]]
    origins <- origins %||% rep(1, length(other))
    ggchord_project_integer(origins, "start", caller)
    bad <- widths != lengths(other)[index] | starts != origins[index]
    if (any(bad)) ggchord_stop("Paired ranges differ for ", paste(names(records)[bad], collapse = ", "))
    other <- other[index]
    if (pair_order == "reverse") other <- lapply(other, rev)
    second$letter <- unlist(other, use.names = FALSE)
  }
  first$pair_member <- "first"
  second$pair_member <- "second"
  first$derived <- FALSE
  second$derived <- derived
  first$input_index <- sequence(widths)
  second$input_index <- if (pair_order == "reverse") rep(widths, widths) + 1 -
    first$input_index else first$input_index
  first$transform <- "identity"
  second$transform <- if (derived) "complement" else if (pair_order == "reverse") "reverse" else "identity"
  ggchord_mark_table(rbind(first, second), "residue")
}

# Resolve real letters before faceting, while the registered references still
# carry their biological IDs. Keep the data for mappings and per-panel reuse.
ggchord_backbone_residues <- function(layer, plot) {
  caller <- "geom_residue()"
  if (isTRUE(plot$coordinates$ggchord_matrix))
    ggchord_stop(caller, ": coord_matrix() uses paired query and subject positions; use a separate character panel")
  seqs <- plot$ggchord$data$seq_data
  roots <- ggchord_focus_source(seqs)
  raw <- layer$layer_data(plot$data)
  mapping <- ggchord_character_mapping(layer, plot)
  if ("alphabet" %in% names(mapping))
    ggchord_stop(caller, ": pass alphabet as a layer parameter (alphabet = ...), not inside aes()")
  mapping <- ggchord_apply_canonical_mapping(mapping, raw, "residue")
  ggchord_required_mapping(mapping, ggchord_schema$residue$required, caller)
  bases <- ggchord_map_roles(raw, mapping,
    c(ggchord_schema$residue$required, "instance_id", "strand", "pair_member"), caller)
  if (!"pair_member" %in% names(mapping)) bases$pair_member <- NULL
  member <- layer$ggchord_pair_member
  if (!is.null(member) && member != "both") {
    if (is.null(bases$pair_member)) bases$pair_member <- member else
      bases <- bases[bases$pair_member %in% member, , drop = FALSE]
  }
  if (!is.null(bases$pair_member) && any(!bases$pair_member %in% c("first", "second")))
    ggchord_stop("Unknown residue pair_member")
  ggchord_require_columns(bases, ggchord_schema$residue$required, caller)
  declared_alphabet <- layer$ggchord_alphabet
  prepared_alphabet <- if (inherits(raw, "ggchord_residue_df") && "alphabet" %in% names(bases))
    as.character(bases$alphabet) else NULL
  if (!is.null(declared_alphabet) && !is.null(prepared_alphabet) &&
      any(!is.na(prepared_alphabet) & prepared_alphabet != declared_alphabet))
    ggchord_stop(caller, ": alphabet parameter conflicts with prepared residue table")
  if (!is.null(declared_alphabet)) {
    bases$alphabet <- rep(declared_alphabet, nrow(bases))
  } else if (is.null(prepared_alphabet)) {
    bases$alphabet <- rep(NA_character_, nrow(bases))
  }
  if (anyNA(bases$seq_id) || any(!bases$seq_id %in% roots$seq_id))
    ggchord_stop(caller, ": a residue names an unknown source reference")
  ggchord_project_integer(bases$pos, "pos", caller)
  if (any(bases$pos > 2^53 - 1))
    ggchord_stop(caller, ": pos must be an exact source coordinate")
  if (!is.null(bases$instance_id)) {
    ids <- plot$ggchord$sequence_layout$windows$instance_id %||% seqs$seq_id
    if (isTRUE(plot$coordinates$ggchord_sankey))
      ids <- c(paste0("left:", ids), paste0("right:", ids))
    if (any(!is.na(bases$instance_id) & !bases$instance_id %in% ids))
      ggchord_stop(caller, ": unknown residue display instance")
  }
  per_reference <- lapply(seq_len(nrow(seqs)), function(i) {
    ref <- seqs[i, , drop = FALSE]
    d <- bases[bases$seq_id == roots$seq_id[i], , drop = FALSE]
    if (nrow(d)) {
      letters_chr <- as.character(d$letter)
      if (anyNA(letters_chr) || any(nchar(letters_chr) != 1L | grepl("[[:space:]]", letters_chr)))
        ggchord_stop(caller, ": supply one non-whitespace letter per position for ", ref$seq_id)
      d$letter <- letters_chr
      alphabet <- unique(as.character(d$alphabet))
      alphabet <- alphabet[!is.na(alphabet) & nzchar(alphabet)]
      if (length(alphabet) > 1L)
        ggchord_stop(caller, ": conflicting alphabets for ", ref$seq_id)
      if (length(alphabet) == 1L) {
        allowed <- ggchord_alphabet_letters(alphabet)
        if (is.null(allowed) || any(!toupper(d$letter) %in% allowed))
          ggchord_stop(caller, ": supply one observed letter per position in the declared alphabet for ", ref$seq_id)
        if (ggchord_is_point_domain(ref$domain_type))
          ggchord_stop(caller, ": residue letters require domain_type = 'cell' for ", ref$seq_id)
        if (!is.null(ref$alphabet) && !is.na(ref$alphabet) && !identical(as.character(ref$alphabet), alphabet))
          ggchord_stop(caller, ": residue alphabet and reference alphabet differ for ", ref$seq_id)
      }
      if (is.finite(roots$length[i]) && any(d$pos > roots$length[i]))
        ggchord_stop(caller, ": residue outside the source reference ", roots$seq_id[i])
    }
    d$.residue_pos <- d$pos - roots$origin[i] + 1
    d <- d[d$.residue_pos >= 1 & d$.residue_pos <= ref$length, , drop = FALSE]
    d$seq_id <- rep(ref$seq_id, nrow(d))
    for (field in setdiff(names(ref), c(names(d), "sequence"))) d[[field]] <- rep(ref[[field]], nrow(d))
    d
  })
  data <- do.call(rbind, per_reference)
  ggproto(NULL, layer, data = data, ggchord_backbone_residue = TRUE,
    geom = ggproto(NULL, GeomBackboneResidue, draw_key = layer$geom$draw_key))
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
      id <- row$seq_id %||% key
      lo <- row$window_start %||% 1
      hi <- row$window_end %||% Inf
      keep <- panel$seq_id == id & panel$.residue_pos >= lo & panel$.residue_pos <= hi
      if (!is.null(panel$instance_id))
        keep <- keep & (is.na(panel$instance_id) | panel$instance_id == (row$instance_id %||% key))
      d <- panel[keep, , drop = FALSE]
      if (!nrow(d)) return(NULL)
      pos <- ggchord_residue_center(d$.residue_pos - lo + 1)
      pair <- frame$pair_paths[[key]]
      if (!is.null(pair) && is.null(d$pair_member)) ggchord_stop("Paired residues require pair_member")
      if (is.null(pair) && !is.null(d$pair_member)) ggchord_stop("Member-specific residues require layout_pair()")
      if (anyDuplicated(data.frame(pos, member = d$pair_member %||% "single"))) ggchord_stop("geom_residue(): multiple letters at one backbone position in the same layer")
      xy <- function(p) {
        f <- ggchord_panel_backbone_frame(frame, key, p)
        if (is.null(pair)) return(f$xy)
        f$xy + f$normal * (pair$offset[d$pair_member] * ggchord_track_units(f$normal, frame))
      }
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
