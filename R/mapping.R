#' Map source roles and visual properties
#'
#' @param ... Named expressions or a leading sequence of unnamed expressions
#'   followed by named mappings. Use named roles for global mappings.
#' @details Ordinary layers use the standard x and y positions. For ggchord
#'   layers, the local prefix follows the layer's role order. Explicit x and y
#'   always denote axes. Fully named [ggplot2::aes()] mappings also work.
#' @return A ggplot2 mapping with positional provenance for local layers.
#' @examples
#' refs <- data.frame(chr = "A", n = 120)
#' genes <- data.frame(chr = "A", lo = 8, hi = 36, dir = "+")
#' ggchord() +
#'   geom_seq(ggchord::aes(chr, n), data = refs) +
#'   geom_gene(ggchord::aes(chr, lo, hi, dir), data = genes) +
#'   coord_collinear()
#' @export
aes <- function(...) {
  args <- rlang::enquos(..., .ignore_empty = "trailing")
  raw <- names(args)
  if (any(startsWith(raw, ".ggchord_slot_")))
    ggchord_stop("aes(): reserved positional name")
  index <- which(!nzchar(raw))
  axes <- setdiff(c("x", "y"), raw)
  extra <- index[seq_along(index) > length(axes)]
  if (length(extra)) names(args)[extra] <- paste0(".ggchord_slot_", extra)
  result <- rlang::inject(ggplot2::aes(!!!args))
  result <- ggchord_normalize_mapping(result)
  if (length(index)) attr(result, "ggchord_positions") <- list(
    args = args, raw = raw, snapshot = as.list(result))
  result
}

ggchord_slots <- list(
  geom_consensus = character(),
  geom_cuts = c("seq_id", "start", "end"),
  geom_cuts_label = c("label"),
  geom_dotplot_point = c("seq_id", "pos", "seq_id2", "pos2"),
  geom_dotplot_rect = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
  geom_dotplot_segment = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
  geom_feature_label = c("label"),
  geom_gene = c("seq_id", "start", "end", "strand"),
  geom_gene_label = c("label"),
  geom_grid = c("seq_id", "pos", "letter"),
  geom_labels = c("label"),
  geom_link_line = c("seq_id", "pos", "seq_id2", "pos2"),
  geom_link_ribbon = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
  geom_logo = character(),
  geom_primer = c("seq_id", "start", "end", "strand"),
  geom_primer_label = c("label"),
  geom_residue = c("seq_id", "pos", "letter"),
  geom_residue_text = c("seq_id", "pos", "letter"),
  geom_residue_tile = c("seq_id", "pos", "letter"),
  geom_seq = c("seq_id", "length"),
  geom_seq_arrow = c("seq_id", "length"),
  geom_seq_break = c("seq_id"),
  geom_seq_group_label = c("label"),
  geom_seq_label = c("label"),
  geom_seq_label_circle_center = c("label"),
  geom_seq_region = c("seq_id", "start", "end", "strand"),
  geom_site = c("seq_id", "pos"),
  geom_site_label = c("label"),
  geom_track_area = c("seq_id", "pos", "y"),
  geom_track_bar = c("seq_id", "pos"),
  geom_track_col = c("seq_id", "pos", "y"),
  geom_track_errorbar = c("seq_id", "pos", "ymin", "ymax"),
  geom_track_interval = c("seq_id", "start", "end"),
  geom_track_line = c("seq_id", "pos", "y"),
  geom_track_linerange = c("seq_id", "pos", "ymin", "ymax"),
  geom_track_path = c("seq_id", "pos", "y"),
  geom_track_point = c("seq_id", "pos", "y"),
  geom_track_rect = c("seq_id", "start", "end", "ymin", "ymax"),
  geom_track_ribbon = c("seq_id", "pos", "ymin", "ymax"),
  geom_track_segment = c("seq_id", "start", "end", "y", "yend"),
  geom_track_step = c("seq_id", "pos", "y"),
  geom_track_text = c("seq_id", "pos", "y", "label"),
  geom_track_tile = c("seq_id", "pos", "y"),
  stat_coverage = c("seq_id", "start", "end"),
  stat_link_bundle = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
  stat_link_density = c("seq_id", "start", "end", "seq_id2", "start2", "end2")
)

ggchord_local_mapping <- function(mapping, slots, caller, axes = FALSE) {
  if (is.null(mapping)) return(mapping)
  if (!ggplot2::is_mapping(mapping)) ggchord_stop(caller, ": supply an aes() mapping")
  meta <- attr(mapping, "ggchord_positions", exact = TRUE)
  if (!is.null(meta)) {
    attr(mapping, "ggchord_positions") <- NULL
    if (!identical(meta$snapshot, as.list(mapping)))
      ggchord_stop(caller, ": modified positional mapping, rebuild with named roles")
    index <- which(!nzchar(meta$raw))
    if (!identical(index, seq_along(index)) || length(index) > length(slots))
      ggchord_stop(caller, ": supply a leading positional prefix or named roles")
    args <- meta$args
    names(args)[index] <- slots[index]
    if (anyDuplicated(names(args))) ggchord_stop(caller, ": duplicated role in aes()")
    mapping <- rlang::inject(ggplot2::aes(!!!args))
  }
  if (any(!nzchar(names(mapping))) || any(startsWith(names(mapping), ".ggchord_slot_")) ||
      (!axes && any(names(mapping) %in% c("x", "y"))))
    ggchord_stop(caller, ": use named roles in ggplot2::aes() or a ggchord::aes() prefix")
  ggchord_normalize_mapping(mapping)
}

ggchord_fixed_conflict <- function(mapping, fixed, caller) {
  clash <- intersect(names(mapping), fixed)
  if (length(clash)) ggchord_stop(caller, ": both mapped and fixed: ", paste(clash, collapse = ", "))
}

ggchord_required_mapping <- function(mapping, required, caller) {
  absent <- setdiff(required, names(mapping))
  if (length(absent)) ggchord_stop(caller, ": missing required mapping: ", paste(absent, collapse = ", "))
}

ggchord_canonical_role_map <- function(data, target, params = NULL) {
  if (!is.data.frame(data) || !inherits(data, "ggchord_table")) return(character())
  cols <- names(data)
  present <- function(fields) {
    hit <- intersect(fields, cols)
    stats::setNames(hit, hit)
  }
  roles <- switch(target,
    reference = if (inherits(data, "ggchord_seq_df"))
      present(c("seq_id", "length", "start", "end", "domain_type", "topology", "ring_id")) else character(),
    grid = if (inherits(data, "ggchord_grid_df"))
      present(c("seq_id", "row_id", "column", "pos", "letter", "strand")) else character(),
    residue = if (inherits(data, "ggchord_residue_df"))
      present(c("seq_id", "pos", "letter", "pair_member", "strand", "instance_id")) else character(),
    gene_poly = if (inherits(data, "ggchord_feature_df"))
      present(c("seq_id", "start", "end", "strand", "feature_id", "pair_member", "ring_id", "instance_id")) else character(),
    site = if (inherits(data, "ggchord_site_df"))
      present(c("seq_id", "pos", "strand", "feature_id", "pair_member", "ring_id", "instance_id")) else character(),
    cuts = if (inherits(data, "ggchord_cut_df")) {
      base <- present(c("seq_id", "feature_id", "pair_member", "ring_id", "instance_id"))
      if (all(c("cut_top", "cut_bottom") %in% cols)) c(base, boundary = "cut_top", boundary2 = "cut_bottom")
      else c(base, present(c("start", "end")))
    } else if (inherits(data, "ggchord_feature_df")) {
      present(c("seq_id", "start", "end", "feature_id", "pair_member", "ring_id", "instance_id"))
    } else character(),
    ribbon = if (inherits(data, "ggchord_link_df"))
      present(c("seq_id", "start", "end", "seq_id2", "start2", "end2",
        "strand", "strand2", "direction",
        "instance_id", "instance_id2", "ring_id", "ring_id2", "row_id", "row_id2",
        "panel_path", "panel_path2")) else character(),
    link = if (inherits(data, "ggchord_point_link_df"))
      present(c("seq_id", "pos", "seq_id2", "pos2",
        "strand", "strand2", "direction",
        "instance_id", "instance_id2", "ring_id", "ring_id2", "row_id", "row_id2",
        "panel_path", "panel_path2")) else character(),
    dotplot_segment = if (inherits(data, "ggchord_link_df"))
      present(c("seq_id", "start", "end", "seq_id2", "start2", "end2",
        "strand", "strand2", "direction")) else character(),
    dotplot_point = if (inherits(data, "ggchord_point_link_df"))
      present(c("seq_id", "pos", "seq_id2", "pos2")) else character(),
    track_interval = if (inherits(data, c("ggchord_signal_df", "ggchord_feature_df")))
      present(c("seq_id", "start", "end")) else character(),
    track_numeric = if (inherits(data, "ggchord_signal_df")) {
      out <- present("seq_id")
      if ("pos" %in% cols) out["pos"] <- "pos"
      else if (identical(params$native_stat, "coverage") && all(c("start", "end") %in% cols))
        out <- c(out, present(c("start", "end")))
      if ("value" %in% cols && !identical(params$native_stat, "count")) out["y"] <- "value"
      out
    } else if (identical(params$native_stat, "coverage") && inherits(data, "ggchord_feature_df")) {
      present(c("seq_id", "start", "end"))
    } else character(),
    character()
  )
  if (isTRUE(params$anchor_roles_needed) && length(roles)) {
    identifiers <- switch(target,
      gene_poly = c("feature_id", "entity_id"),
      site = c("feature_id", "site_id", "entity_id"),
      cuts = c("feature_id", "site_id", "entity_id"),
      link = ggchord_anchor_identifier_roles,
      track_interval = c("feature_id", "site_id", "entity_id"),
      track_numeric = c("feature_id", "site_id", "entity_id"),
      character())
    roles <- c(roles, present(setdiff(identifiers, names(roles))))
  }
  roles
}

ggchord_layer_canonical_target <- function(ggchord_type, params = NULL) {
  switch(ggchord_type %||% "",
    seq = "reference",
    gene_poly = "gene_poly",
    restriction_site = if (isTRUE(params$event)) "cuts" else "site",
    ribbon = "ribbon",
    link = "link",
    alignment = if (identical(params$dotplot_mark, "point")) "dotplot_point" else
      if (identical(params$dotplot_mark, "rect")) "dotplot_rect" else "dotplot_segment",
    track = if (is.null(params$native_geom)) "track_interval" else "track_numeric",
    character()
  )
}

ggchord_apply_canonical_mapping <- function(mapping, data, target, params = NULL) {
  if (is.null(mapping)) mapping <- aes()
  if (!length(target) || !nzchar(target)) return(mapping)
  defaults <- ggchord_canonical_role_map(data, target, params)
  if (!length(defaults)) return(mapping)
  if (target == "cuts" && any(c("boundary", "boundary2", "start", "end") %in% names(mapping))) {
    defaults <- defaults[!names(defaults) %in% c("boundary", "boundary2", "start", "end")]
  }
  if (target == "site" && any(c("pos", "boundary") %in% names(mapping))) {
    defaults <- defaults[!names(defaults) %in% c("pos", "boundary")]
  }
  if (target %in% c("ribbon", "link", "dotplot_segment") &&
      any(c("strand", "strand2", "direction") %in% names(mapping))) {
    if ("direction" %in% names(mapping)) {
      defaults <- defaults[!names(defaults) %in% c("strand", "strand2", "direction")]
    } else {
      # Overriding one endpoint strand preserves the canonical opposite strand
      # and drops the stale relative direction so the new pair defines it.
      defaults <- defaults[names(defaults) != "direction"]
    }
  }
  if (target == "track_numeric" && any(c("pos", "start", "end") %in% names(mapping))) {
    defaults <- defaults[!names(defaults) %in% c("pos", "start", "end")]
  }
  if (target == "track_numeric" && isTRUE(params$native_stat %in% c("coverage", "count", "bin", "density", "ecdf"))) {
    defaults <- defaults[names(defaults) != "y"]
  }
  if (target == "link" && isTRUE(params$anchor_roles_needed)) {
    # Explicit endpoint identifiers replace any canonical identifier for
    # that endpoint, just as explicit direction replaces strand defaults.
    for (roles in list(c("feature_id", "site_id", "entity_id"),
        c("feature_id2", "site_id2", "entity_id2"))) {
      if (any(roles %in% names(mapping))) defaults <- defaults[!names(defaults) %in% roles]
    }
  }
  for (role in setdiff(names(defaults), names(mapping))) {
    mapping[[role]] <- rlang::new_quosure(rlang::sym(defaults[[role]]), emptyenv())
  }
  mapping
}

ggchord_map_roles <- function(data, mapping, roles, caller) {
  input <- data
  for (role in intersect(roles, names(mapping))) {
    expr <- mapping[[role]]
    if (ggchord_has_stage(expr)) ggchord_stop(caller, ": ", role, " requires a source mapping")
    value <- ggchord_eval_input_mapping(role, expr, input, caller)
    if (is.null(value) || !is.null(dim(value)) || !length(value) %in% c(1L, nrow(data)))
      ggchord_stop(caller, ": mapped ", role, " must return one value per input row")
    data[[role]] <- if (length(value) == nrow(data)) value else rep(value, nrow(data))
  }
  data
}

# A stage expression may participate in several passes. Keep its quosure
# intact so ggplot2 still evaluates the visual parts in their own masks.
ggchord_mapping_spec <- function(mapping, roles) {
  stages <- lapply(mapping, function(expr) {
    c(if (!is.null(ggchord_start_mapping(expr))) "source",
      if (ggchord_has_stage(expr, "after_stat")) "stat",
      if (ggchord_has_stage(expr, "after_scale")) "scale")
  })
  list(expressions = mapping, roles = intersect(names(mapping), roles),
    visuals = setdiff(names(mapping), roles), stages = stages)
}

ggchord_layer_spec <- function(layer) {
  p <- layer$ggchord_params
  mapping <- p$native_mapping %||% layer$ggchord_input_mapping %||% layer$mapping
  roles <- layer$ggchord_role_aes
  if (!is.null(layer$ggchord_address)) {
    roles <- names(layer$ggchord_address)
    for (key in roles) mapping[[key]] <- layer$ggchord_address[[key]]
  }
  position <- p$feature_position %||% p$annotation_args$position
  depends <- c(if (is.character(p$anchor_layer)) p$anchor_layer,
    if (is.character(p$link_anchor_layer)) p$link_anchor_layer,
    if (is.character(p$link_anchor_layer2)) p$link_anchor_layer2,
    if (ggchord_local_position(position) && identical(position$strategy, "feature_follow")) position$settings$layer)
  list(id = layer$ggchord_layer_id, type = layer$ggchord_type %||% "native",
    mapping = ggchord_mapping_spec(mapping, roles), depends = unique(depends),
    track = p$track_id, data = layer$ggchord_input_data %||% layer$data)
}
