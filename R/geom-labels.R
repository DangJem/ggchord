#' Label a sequence or an observation on its reference path
#'
#' @inheritParams geom_feature_label
#' @param geom Geometry family: auto, seq, seq_group, interval, site or cuts.
#' @param side Side of a group label.
#' @param axis Dotplot axis of a group label.
#' @param bracket Add a group bracket.
#' @param repeat_labels Repeat group labels on displayed copies.
#' @return A ggchord label layer.
#' @examples
#' refs <- data.frame(seq_id = "A", length = 100)
#' features <- data.frame(seq_id = "A", start = 10, end = 40, name = "one")
#' ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_feature(
#'     aes(seq_id = seq_id, start = start, end = end),
#'     data = features, id = "region"
#'   ) +
#'   geom_labels(aes(label = name), layer = "region") + coord_collinear()
#' @export
geom_labels <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL, ...,
    geom = "auto", layer = auto_layer(), location_type = NULL, anchor = "auto", side = "auto",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL, repeats = NULL,
    repeat_labels = NULL, axis = NULL, bracket = FALSE, pair_member = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  geom <- ggchord_match_choice(geom, c("auto", "seq", "seq_group", "interval", "site", "cuts"), "geom")
  args <- list(mapping = mapping, data = data, stat = stat, position = position,
    layer = layer, location_type = location_type, anchor = anchor, side = side,
    label_layout = label_layout, leader = leader, outside_size = outside_size,
    repeats = repeats, repeat_labels = repeat_labels, axis = axis, bracket = bracket,
    pair_member = pair_member, na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
  explicit_inherit <- !missing(inherit.aes)
  if (geom != "auto") return(ggchord_dispatch_labels(geom, args, list(...), explicit_inherit))
  pending <- ggchord_domain_label(mapping, data, stat, NULL, "auto", position,
    label_layout, leader, "feature", list(...), na.rm, show.legend, inherit.aes, id,
    outside_size)
  pending$ggchord_type <- "pending_label"
  pending$ggchord_params$type <- "pending_label"
  pending$ggchord_params$anchor_layer <- layer
  pending$ggchord_params$label_args <- args
  pending$ggchord_params$label_dots <- list(...)
  pending$ggchord_params$explicit_inherit <- explicit_inherit
  pending
}

ggchord_dispatch_labels <- function(geom, args, dots, explicit_inherit = TRUE, preset = NULL) {
  group <- geom == "seq_group"
  if (!group && (!identical(args$side, "auto") || !is.null(args$axis) ||
      isTRUE(args$bracket) || !is.null(args$repeat_labels)))
    ggchord_stop("side, axis, bracket and repeat_labels belong to seq_group labels")
  if (!geom %in% c("interval", "site", "cuts") &&
      (!ggchord_identity_stat(args$stat) || !is.null(args$location_type) ||
        !is.null(args$outside_size))) ggchord_stop("Address and Stat options do not apply to ", geom)
  if (geom != "interval" && !is.null(args$repeats)) ggchord_stop("repeats requires an interval label")
  if (group) {
    if (!inherits(args$layer, "ggchord_auto_layer") || !is.null(args$pair_member) ||
        args$leader != "auto") ggchord_stop("Group labels read group summaries directly")
    args$anchor <- if (args$anchor == "auto") "center" else args$anchor
    args$position <- args$position %||% "identity"
    if (!explicit_inherit) args$inherit.aes <- FALSE
    fn <- geom_seq_group_label
  } else if (geom == "seq") {
    args$anchor <- if (args$anchor == "auto") "center" else args$anchor
    args$position <- args$position %||% "identity"
    fn <- geom_seq_label
  } else {
    fn <- switch(geom, interval = if (is.null(args$repeats) && identical(preset, "gene"))
      geom_gene_label else if (is.null(args$repeats) && identical(preset, "primer"))
      geom_primer_label else geom_feature_label, site = geom_site_label, cuts = geom_cuts_label)
    if (args$anchor == "auto" && !is.null(preset))
      args$anchor <- switch(preset, gene = "center", primer = "head", "auto")
    if (geom == "interval" && is.null(args$repeats)) args$repeats <- "individual"
  }
  do.call(fn, c(args[intersect(names(args), names(formals(fn)))], dots))
}

ggchord_materialize_labels <- function(plot) {
  category <- function(target) switch(target$ggchord_type %||% "",
    seq = "seq", gene_poly = "interval", restriction_site =
      if (isTRUE(target$ggchord_params$event)) "cuts" else "site", NA_character_)
  ids <- vapply(plot$layers, function(l) l$ggchord_layer_id %||%
    ggchord_declared_id(l$ggchord_params$id %||% auto_id()) %||% "", character(1))
  types <- vapply(plot$layers, category, character(1))
  for (i in seq_along(plot$layers)) {
    pending <- plot$layers[[i]]
    if (!identical(pending$ggchord_type, "pending_label")) next
    params <- pending$ggchord_params
    args <- params$label_args
    target <- NULL
    if (is.character(args$layer)) {
      at <- match(args$layer, ids)
      if (is.na(at) || is.na(types[at])) ggchord_stop("Unknown or incompatible label target ", args$layer)
      geom <- types[at]
      target <- plot$layers[[at]]
    } else {
      fields <- names(args$mapping)
      point <- any(c("pos", "boundary") %in% fields)
      interval <- all(c("start", "end") %in% fields)
      if (point && interval) ggchord_stop("Ambiguous independent label address")
      if (!is.null(args$data) && (point || interval || "boundary2" %in% fields)) {
        geom <- if ("boundary2" %in% fields) "cuts" else if (point) "site" else "interval"
        args$layer <- NULL
      } else {
        candidates <- which(!is.na(types))
        if (length(candidates) != 1L)
          ggchord_stop("Select a label geometry or layer ID; candidates: ",
            paste(paste(ids[candidates], types[candidates]), collapse = ", "))
        geom <- types[candidates]
        target <- plot$layers[[candidates]]
        args$layer <- ids[candidates]
      }
    }
    args$id <- pending$ggchord_layer_id %||% params$id
    resolved <- ggchord_dispatch_labels(geom, args, params$label_dots,
      params$explicit_inherit, target$ggchord_params$feature_role)
    resolved$ggchord_layer_id <- pending$ggchord_layer_id
    plot$layers[[i]] <- resolved
  }
  plot
}
