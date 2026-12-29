#' Annotate physical ends of a sequence
#'
#' @param sequence,instance Optional source and display instance selectors.
#' @param pair_member First, second or both members of the reference.
#' @param ends Source start, end or both.
#' @param labels Automatic nucleotide polarity, a named start/end vector or NULL.
#' @param line Whether to draw terminal extensions.
#' @param line_length,length Extension length in mm.
#' @param line_gap,label_gap,gap Clearance in mm.
#' @param linewidth,linetype,colour Extension width, line style and colour.
#' @param text_size,size Text size in mm.
#' @param text_colour Optional separate colour for text.
#' @param family,fontface Text font and face.
#' @param orientation Auto, horizontal or along the path.
#' @param id Layer identifier.
#' @return An annotation layer.
#' @examples
#' refs <- data.frame(chr = "A", n = 8)
#' ggchord(refs, aes(seq_id = chr, length = n)) +
#'   geom_seq() +
#'   annotation_seq_ends(labels = c(start = "N", end = "C")) +
#'   coord_collinear(fit = "labels")
#' @export
annotation_seq_ends <- function(sequence = NULL, instance = NULL, pair_member = NULL,
    ends = "both", labels = "auto", line = TRUE, line_length = 4, line_gap = 0.5,
    label_gap = 1, linewidth = 0.4, linetype = "solid", colour = "black", text_size = 3,
    text_colour = NULL, family = "", fontface = "plain", orientation = "auto", id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  for (key in list(sequence, instance)) if (!is.null(key)) ggchord_check_layer_id(key)
  if (!is.null(pair_member))
    pair_member <- ggchord_match_choice(pair_member, c("first", "second", "both"), "pair_member")
  ends <- ggchord_match_choice(ends, c("start", "end", "both"), "ends")
  orientation <- ggchord_match_choice(orientation, c("auto", "horizontal", "along"), "orientation")
  if (ends == "both") ends <- c("start", "end")
  if (!is.null(labels) && !identical(labels, "auto") &&
      (!is.character(labels) || !all(ends %in% names(labels)) || anyDuplicated(names(labels))))
    ggchord_stop("Name terminal labels by source start and end")
  if (!is.logical(line) || length(line) != 1L || is.na(line) || (!line && is.null(labels)))
    ggchord_stop("Select a line or terminal labels")
  distance <- function(x, name, positive = FALSE) {
    x <- ggchord_physical_mm(x, name, TRUE)
    if (length(x) != 1L || (positive && x <= 0)) ggchord_stop("Invalid ", name)
    x
  }
  layer <- ggplot2::layer(geom = GeomChordAxis, stat = "identity", position = "identity",
    data = ggchord_empty_seq_scale_geometry(), inherit.aes = FALSE, show.legend = FALSE,
    mapping = aes(x = x, y = y, xend = xend, yend = yend, label = label,
      group = group, .component = .component, angle = I(angle)),
    params = list(linewidth = linewidth, linetype = linetype, colour = colour,
      size = distance(text_size, "text_size", TRUE), family = family, fontface = fontface,
      text_params = list(colour = text_colour %||% colour)))
  layer$ggchord_type <- "seq_ends"
  layer$ggchord_params <- list(type = "seq_ends", id = id, sequence = sequence,
    instance = instance, pair_member = pair_member, ends = ends, labels = labels,
    line = line, line_length = distance(line_length, "line_length", TRUE),
    line_gap = distance(line_gap, "line_gap"), label_gap = distance(label_gap, "label_gap"),
    orientation = orientation, physical_layout = TRUE)
  ggchord_capture_layer_input(layer, data.frame(.row = 1L), NULL, character())
}

#' @rdname annotation_seq_ends
#' @export
annotation_seq_end_line <- function(sequence = NULL, instance = NULL, pair_member = NULL,
    ends = "both", length = 4, gap = 0.5, linewidth = 0.4, linetype = "solid",
    colour = "black", id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  annotation_seq_ends(sequence, instance, pair_member, ends, labels = NULL,
    line_length = length, line_gap = gap, linewidth = linewidth, linetype = linetype,
    colour = colour, id = id)
}

#' @rdname annotation_seq_ends
#' @export
annotation_seq_end_label <- function(sequence = NULL, instance = NULL, pair_member = NULL,
    ends = "both", labels = "auto", gap = 1, size = 3, colour = "black", family = "",
    fontface = "plain", orientation = "auto", id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  annotation_seq_ends(sequence, instance, pair_member, ends, labels, line = FALSE,
    label_gap = gap, text_size = size, colour = colour, family = family,
    fontface = fontface, orientation = orientation, id = id)
}

ggchord_terminal_geometry <- function(p, layout, plot) {
  refs <- plot$ggchord$data$seq_data
  provenance <- ggchord_focus_source(refs)
  extensions <- Filter(function(x) identical(x$ggchord_type, "seq_ends") &&
    isTRUE(x$ggchord_params$line), plot$layers)
  matches <- function(params, source, id, member, end) {
    (is.null(params$sequence) || source == params$sequence) &&
      (is.null(params$instance) || id == params$instance) &&
      (is.null(params$pair_member) || params$pair_member %in% c("both", member)) &&
      end %in% params$ends
  }
  out <- list()
  for (id in layout$seqs) {
    i <- match(id, refs$seq_id)
    source <- provenance$seq_id[i]
    limit <- refs$length[i]
    pair <- layout$pair_paths[[id]]
    members <- names(pair$offset) %||% "single"
    path <- ggchord_reference_path(layout, id)
    edges <- path$project_boundary(c(0, limit))
    if (sum((edges[1, ] - edges[2, ])^2) < 1e-16) next
    for (member in members) for (end in p$ends) {
      if (!matches(p, source, id, member, end)) next
      start <- end == "start"
      if (start && provenance$origin[i] != 1) next
      if (!start && !isTRUE(provenance$origin[i] + limit - 1 == provenance$length[i])) next
      pos <- if (start) 0 else limit
      offset <- pair$offset[[member]] %||% 0
      origin <- path$offset(pos, offset)
      tangent <- path$tangent(pos) * if (start) -1 else 1
      step <- tangent * ggchord_track_units(tangent, layout)
      row <- function(a, b, label, component, angle = 0) {
        from <- origin + a * step
        to <- origin + b * step
        data.frame(x = from[1], y = from[2], xend = to[1], yend = to[2],
          label = label, angle = angle, seq_id = id, pair_member = member, end = end,
          group = length(out) + 1L, source_row = 1L, .component = component)
      }
      edge <- if (is.null(pair)) 0 else abs(pair$extent[[member]] - offset)
      # Keep the extension clear of the terminal glyph.
      gap <- edge
      if (p$line) {
        gap <- edge + p$line_gap + p$line_length
        out[[length(out) + 1L]] <- row(edge + p$line_gap, gap, NA_character_, "major_tick")
      }
      if (is.null(p$labels)) next
      if (!p$line) {
        lines <- Filter(function(x) matches(x$ggchord_params, source, id, member, end), extensions)
        if (length(lines) > 1L) ggchord_stop("Ambiguous end extension, use annotation_seq_ends()")
        if (length(lines)) gap <- edge + with(lines[[1L]]$ggchord_params, line_gap + line_length)
      }
      labels <- p$labels
      if (identical(labels, "auto")) {
        alphabet <- unique(unlist(lapply(plot$layers, function(x) {
          if (isTRUE(x$ggchord_backbone_residue))
            as.character(x$data$alphabet[x$data$seq_id == id | x$data$seq_id == source])
        })))
        if (length(alphabet) != 1L || !alphabet %in% c("DNA", "RNA"))
          ggchord_stop("Auto end labels require a known nucleotide alphabet")
        polarity <- pair$orientation[[member]] %||% 1
        labels <- setNames(if (polarity > 0) c("5\u2032", "3\u2032") else c("3\u2032", "5\u2032"), c("start", "end"))
      }
      angle <- if (p$orientation == "along") atan2(tangent[2], tangent[1]) * 180 / pi else 0
      distance <- gap + p$label_gap
      out[[length(out) + 1L]] <- row(distance, distance, labels[[end]], "text", angle)
    }
  }
  if (length(out)) do.call(rbind, out) else transform(ggchord_empty_seq_scale_geometry(), angle = numeric())
}
