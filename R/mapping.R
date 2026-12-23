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
#'   geom_seq(aes(chr, n), data = refs) +
#'   geom_gene(aes(chr, lo, hi, dir), data = genes) +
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
  geom_dotplot_segment = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
  geom_feature_label = c("label"),
  geom_gene = c("seq_id", "start", "end", "strand"),
  geom_gene_label = c("label"),
  geom_grid = c("column", "row_id", "letter"),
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
  geom_track_area = c("x", "y"),
  geom_track_bar = c("x"),
  geom_track_col = c("x", "y"),
  geom_track_interval = c("seq_id", "start", "end"),
  geom_track_line = c("x", "y"),
  geom_track_path = c("x", "y"),
  geom_track_point = c("x", "y"),
  geom_track_step = c("x", "y"),
  geom_track_tile = c("x", "y"),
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
  if (any(startsWith(names(mapping), ".ggchord_slot_")) ||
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
    if (ggchord_local_position(position) && identical(position$strategy, "feature_follow")) position$settings$layer)
  list(id = layer$ggchord_layer_id, type = layer$ggchord_type %||% "native",
    mapping = ggchord_mapping_spec(mapping, roles), depends = unique(depends),
    track = p$track_id, data = layer$ggchord_input_data %||% layer$data)
}
