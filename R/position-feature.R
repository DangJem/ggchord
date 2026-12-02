# Physical positions are consumed before the geometry is projected. At the
# ggplot2 position stage the resulting Cartesian coordinates pass unchanged.
PositionGgchordLocal <- ggproto("PositionGgchordLocal", ggplot2::PositionIdentity)

ggchord_local_position <- function(position) inherits(position, "PositionGgchordLocal")

ggchord_is_data_identity <- function(position) {
  identical(position, "identity") ||
    (inherits(position, "PositionIdentity") && !ggchord_local_position(position))
}

ggchord_position_controls <- paste0("position_",
  c("unit", "category", "lane", "offset", "priority", "frame"))

ggchord_position_names <- c("feature_offset", "feature_avoid_overlap",
  "feature_by_category", "feature_manual_lanes", "feature_follow",
  "feature_by_strand", "plasmid_inside", "plasmid_outside",
  "transcript_lanes", "reading_frames", "site_spread", "link_endpoints")

ggchord_as_feature_position <- function(position, caller = "feature layer",
    allowed = ggchord_position_names) {
  if (ggchord_is_data_identity(position)) return(position_identity())
  if (is.character(position) && length(position) == 1L &&
      position %in% setdiff(allowed, "feature_follow"))
    position <- get(paste0("position_", position), envir = environment(ggchord_as_feature_position))()
  if (ggchord_local_position(position) && position$strategy %in% allowed) return(position)
  ggchord_stop(caller, ": incompatible Position; use identity or a supported ggchord Position")
}

ggchord_position_keys <- function(x, field) {
  keys <- names(x)
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))
    ggchord_stop(field, ": expected unique, nonempty keys")
  keys
}

ggchord_position_mm <- function(value, field, default,
    signed = FALSE, positive = FALSE) {
  scalar <- function(x) {
    x <- ggchord_physical_mm(x, field, nonnegative = !signed)
    if (!is.numeric(x) || length(x) != 1L || (positive && x <= 0))
      ggchord_stop(field, ": expected one ", if (positive) "positive ",
        "physical length per key")
    unname(x)
  }
  keyed <- function(x) {
    if (!length(x)) return(numeric())
    keys <- ggchord_position_keys(x, field)
    if (inherits(x, "unit")) x <- ggchord_physical_mm(x, field, !signed)
    setNames(vapply(x, scalar, numeric(1)), keys)
  }
  levels <- c("default", "sequence", "instance")
  structured <- is.list(value) && any(names(value) %in% levels)
  if (structured && !all(ggchord_position_keys(value, field) %in% levels))
    ggchord_stop(field, ": use only default, sequence and instance in a structured setting")
  if (structured) return(list(default = if (is.null(value$default)) default else scalar(value$default),
    sequence = keyed(value$sequence), instance = keyed(value$instance)))
  if (!is.null(names(value))) return(list(default = default, sequence = keyed(value)))
  list(default = scalar(value))
}

ggchord_position_value <- function(position, field, accver, instance,
    seqs = accver, instances = instance) {
  spec <- position$physical[[field]]
  if (is.null(spec)) return(if (field == "lane_pitch") NA_real_ else 0)
  for (domain in c("sequence", "instance")) {
    keys <- setdiff(names(spec[[domain]]), if (domain == "sequence") seqs else instances)
    if (length(keys)) ggchord_stop("position_", position$strategy, "(): unknown ", domain,
      " key in ", field, ": ", paste(keys, collapse = ", "))
  }
  local <- unname(spec$instance[match(instance, names(spec$instance))])
  source <- unname(spec$sequence[match(accver, names(spec$sequence))])
  if (length(local) && !is.na(local)) return(local)
  if (length(source) && !is.na(source)) return(source)
  spec$default
}

ggchord_position_references <- function(layout, refs) {
  table <- layout$display_instances
  complete <- layout$complete_display_instances %||% table
  at <- match(refs, table$key)
  source <- table$accver[at] %||% as.character(refs)
  instance <- table$instance_id[at] %||% as.character(refs)
  parent <- table$source_instance_id[at] %||% instance
  list(source = source, instance = instance, parent = parent,
    sources = unique(c(layout$complete_reference_ids, complete$accver, source)),
    instances = unique(c(complete$instance_id, table$source_instance_id, instance)))
}

ggchord_position_values <- function(position, field, data, layout) {
  refs <- ggchord_position_references(layout, as.character(data$accver))
  vapply(seq_along(refs$source), function(i) {
    instance <- refs$instance[i]
    keys <- names(position$physical[[field]]$instance)
    if (!instance %in% keys && refs$parent[i] %in% keys) instance <- refs$parent[i]
    ggchord_position_value(position, field, refs$source[i], instance,
      refs$sources, refs$instances)
  }, numeric(1))
}

ggchord_position <- function(strategy, ..., physical = list()) {
  ggproto(NULL, PositionGgchordLocal, strategy = strategy,
    settings = list(...), physical = physical)
}

ggchord_position_enum <- function(value, choices) {
  ggchord_match_arg(value, choices)
}

ggchord_position_flag <- function(value, field) {
  if (!is.logical(value) || length(value) != 1L || is.na(value))
    ggchord_stop(field, " must be TRUE or FALSE")
  value
}

ggchord_allocator_position <- function(strategy, clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, ..., physical = list()) {
  collision <- ggchord_position_enum(collision, c("geometry", "segments", "span"))
  order <- ggchord_position_enum(order, c("source", "priority"))
  if (!is.numeric(max_lanes) || length(max_lanes) != 1L || is.na(max_lanes) ||
      max_lanes < 1 || max_lanes != floor(max_lanes) ||
      (is.finite(max_lanes) && max_lanes > .Machine$integer.max))
    ggchord_stop("max_lanes must be a positive integer or Inf")
  if (!is.null(collision_scope) && (!is.character(collision_scope) ||
      length(collision_scope) != 1L || is.na(collision_scope) || !nzchar(collision_scope)))
    ggchord_stop("collision_scope must be NULL or a nonempty name")
  physical <- c(list(
    clearance = ggchord_position_mm(clearance, "clearance", 1),
    lane_gap = ggchord_position_mm(lane_gap, "lane_gap",
      if (strategy == "plasmid_inside") 7 else 1),
    padding = ggchord_position_mm(padding, "padding", 0)), physical)
  ggchord_position(strategy, collision = collision, order = order,
    max_lanes = max_lanes, collision_scope = collision_scope, ..., physical = physical)
}

#' Place sequence annotations in physical positions
#'
#' Use offsets to move annotations in the reference normal. Automatic lanes
#' use visible thickness and clearance. Use categories, prescribed lanes,
#' biological strand, transcripts or reading frames to select the layout
#' according to the meaning of the annotations.
#'
#' @param offset Signed normal distance in mm. For follow, this is added to
#'   the matched target's placement.
#' @param side Local positive or negative side. Site spread also accepts
#'   `"both"`.
#' @param clearance Minimum clearance from the visible reference backbone.
#' @param lane_gap Minimum gap between automatic lanes. For manual lanes and
#'   reading frames it determines pitch only when `lane_pitch = NULL`.
#' @param padding Additional padding along the reference path.
#' @param collision Along-path occupancy based on `"geometry"`,
#'   `"segments"` or the complete `"span"`.
#' @param order Allocate in `"source"` order or by decreasing `"priority"`.
#' @param max_lanes Positive integer limit per partition, or `Inf`.
#' @param collision_scope Optional name for a shared compatible allocation pool.
#' @param levels Explicit category order, otherwise use factor levels or sorted labels.
#' @param band_gap Minimum physical gap between category bands.
#' @param overlap Use `"separate"` to allocate within a band or `"keep"` to retain overlaps.
#' @param domain Train the category domain in the `"plot"` or independently by `"panel"`.
#' @param drop Whether to omit unused categories from the trained domain.
#' @param lane_pitch Uniform positive centre distance, or `NULL` to derive it
#'   from maximum body thickness and `lane_gap`.
#' @param layer ID of the target layer.
#' @param by Matching column names, or named current-to-target column names.
#'   With `NULL` use the canonical entity identity.
#' @param neutral,bidirectional Placement of neutral and bidirectional features,
#'   one of `"center"`, `"positive"`, `"negative"`, or `"error"`.
#' @param compact Reuse transcript lanes when their occupancy does not conflict.
#' @param direction Spread site symbols along the `"normal"` or `"tangent"`.
#' @param max_displacement Maximum physical site symbol displacement.
#' @param query_offset,subject_offset Independent signed normal endpoint offsets.
#' @return A ggplot2 Position for a compatible ggchord layer.
#' @details Physical lengths accept mm or absolute grid units and can be
#'   supplied by named reference or by a list with `default`, `sequence`
#'   and `instance` entries. Instance settings take precedence over sequence
#'   settings. Use `aes(position_unit = ...)` for co-placed parts,
#'   `position_category` for category bands, `position_lane` for one-based
#'   fixed lanes (NA for automatic), `position_offset` for a signed unit
#'   adjustment, `position_priority` for priority order, and `position_frame`
#'   for a signed biological frame from -3 to 3 excluding 0.
#'
#'   The plasmid positions constrain the body to the specified side of a
#'   circular reference. Inside lanes reserve a 7 mm gap by default, even
#'   without labels. On a closed plasmid, local competition among inward
#'   callouts sets the initial gap. If the measured labels still do not fit,
#'   the body layout widens that gap and retries placement within the
#'   available area. For a body with another lane inside it,
#'   an inward callout must fit between the two lanes. An explicit outside
#'   label starts in the exterior queue.
#'   On a closed circular path, inside interval glyphs allow for the end
#'   stroke within their span. Geometry collision checks use the painted
#'   outlines. Sites keep their true anchor while a spread symbol can move.
#'   Link endpoint positions preserve the coordinates and lineage of the
#'   original connection.
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(accver = "A", length = 1000, topology = "linear")
#' features <- data.frame(accver = "A", start = c(80, 120),
#'   end = c(230, 300), feature_id = c("one", "two"))
#' ggchord(seqs) +
#'   geom_seq() +
#'   geom_feature(data = features, position = position_feature_avoid_overlap()) +
#'   coord_collinear()
#' @export
position_feature_offset <- function(offset = 0) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_position("feature_offset",
    physical = list(offset = ggchord_position_mm(offset, "offset", 0, signed = TRUE)))
}

#' @rdname position_feature_offset
#' @export
position_feature_avoid_overlap <- function(side = "positive", clearance = 1,
    lane_gap = 1, padding = 0, collision = "geometry", order = "source",
    max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative"))
  ggchord_allocator_position("feature_avoid_overlap", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = side)
}

#' @rdname position_feature_offset
#' @export
position_feature_by_category <- function(levels = NULL, side = "positive",
    clearance = 1, band_gap = 1, lane_gap = 1, padding = 0, overlap = "separate",
    collision = "geometry", order = "source", domain = "plot", drop = FALSE,
    max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(levels) && (!is.character(levels) || anyNA(levels) ||
      any(!nzchar(levels)) || anyDuplicated(levels)))
    ggchord_stop("levels must contain unique, nonempty categories")
  side <- ggchord_position_enum(side, c("positive", "negative"))
  overlap <- ggchord_position_enum(overlap, c("separate", "keep"))
  domain <- ggchord_position_enum(domain, c("plot", "panel"))
  drop <- ggchord_position_flag(drop, "drop")
  ggchord_allocator_position("feature_by_category", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = side, levels = levels,
    overlap = overlap, domain = domain, drop = drop,
    physical = list(band_gap = ggchord_position_mm(band_gap, "band_gap", 1)))
}

ggchord_fixed_lane_position <- function(strategy, clearance, lane_pitch, lane_gap, ...) {
  ggchord_position(strategy, ..., physical = list(
    clearance = ggchord_position_mm(clearance, "clearance", 1),
    lane_gap = ggchord_position_mm(lane_gap, "lane_gap", 1),
    lane_pitch = if (!is.null(lane_pitch)) ggchord_position_mm(
      lane_pitch, "lane_pitch", NA_real_, positive = TRUE)))
}

#' @rdname position_feature_offset
#' @export
position_feature_manual_lanes <- function(side = "positive", lane_pitch = NULL,
    clearance = 1, lane_gap = 1) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative"))
  ggchord_fixed_lane_position("feature_manual_lanes", clearance, lane_pitch, lane_gap, side = side)
}

#' @rdname position_feature_offset
#' @export
position_feature_follow <- function(layer, by = NULL, offset = 0) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.character(layer) || length(layer) != 1L || is.na(layer) || !nzchar(layer))
    ggchord_stop("layer must be one nonempty layer ID")
  if (!is.null(by)) {
    if (!is.character(by) || !length(by) || anyNA(by) || any(!nzchar(by)) || anyDuplicated(by))
      ggchord_stop("by must identify unique matching columns")
    if (!is.null(names(by))) ggchord_position_keys(by, "by")
  }
  ggchord_position("feature_follow", layer = layer, by = by,
    physical = list(offset = ggchord_position_mm(offset, "offset", 0, signed = TRUE)))
}

#' @rdname position_feature_offset
#' @export
position_feature_by_strand <- function(clearance = 1, lane_gap = 1, padding = 0,
    overlap = "separate", neutral = "center", bidirectional = "center",
    collision = "geometry", order = "source", max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  overlap <- ggchord_position_enum(overlap, c("separate", "keep"))
  options <- c("center", "positive", "negative", "error")
  neutral <- ggchord_position_enum(neutral, options)
  bidirectional <- ggchord_position_enum(bidirectional, options)
  ggchord_allocator_position("feature_by_strand", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, overlap = overlap,
    neutral = neutral, bidirectional = bidirectional)
}

#' @rdname position_feature_offset
#' @export
position_plasmid_inside <- function(clearance = 1, lane_gap = 7, padding = 0,
    collision = "geometry", order = "source", max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_allocator_position("plasmid_inside", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = "negative", body_region = "inside")
}

#' @rdname position_feature_offset
#' @export
position_plasmid_outside <- function(clearance = 1, lane_gap = 1, padding = 0,
    collision = "geometry", order = "source", max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_allocator_position("plasmid_outside", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = "positive", body_region = "outside")
}

#' @rdname position_feature_offset
#' @export
position_transcript_lanes <- function(side = "positive", compact = FALSE,
    clearance = 1, lane_gap = 1, padding = 0, collision = "span", order = "source",
    max_lanes = Inf, collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative"))
  compact <- ggchord_position_flag(compact, "compact")
  ggchord_allocator_position("transcript_lanes", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = side, compact = compact)
}

#' @rdname position_feature_offset
#' @export
position_reading_frames <- function(clearance = 1, lane_pitch = NULL, lane_gap = 1) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_fixed_lane_position("reading_frames", clearance, lane_pitch, lane_gap)
}

#' @rdname position_feature_offset
#' @export
position_site_spread <- function(direction = "normal", side = "positive",
    max_displacement = 5, padding = 0, order = "source", collision_scope = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  direction <- ggchord_position_enum(direction, c("normal", "tangent"))
  side <- ggchord_position_enum(side, c("positive", "negative", "both"))
  order <- ggchord_position_enum(order, c("source", "priority"))
  if (!is.null(collision_scope) && (!is.character(collision_scope) ||
      length(collision_scope) != 1L || is.na(collision_scope) || !nzchar(collision_scope)))
    ggchord_stop("collision_scope must be NULL or a nonempty name")
  ggchord_position("site_spread", direction = direction, side = side,
    order = order, collision_scope = collision_scope, physical = list(
      max_displacement = ggchord_position_mm(max_displacement, "max_displacement", 5),
      padding = ggchord_position_mm(padding, "padding", 0)))
}

#' @rdname position_feature_offset
#' @export
position_link_endpoints <- function(query_offset = 0, subject_offset = 0) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_position("link_endpoints", physical = list(
    query_offset = ggchord_position_mm(query_offset, "query_offset", 0, signed = TRUE),
    subject_offset = ggchord_position_mm(subject_offset, "subject_offset", 0, signed = TRUE)))
}

ggchord_position_control_value <- function(mapping, data, name, caller) {
  value <- ggchord_eval_input_mapping(name, mapping, data, caller)
  if (!is.atomic(value) || !is.null(dim(value)) ||
      !length(value) %in% c(1L, nrow(data)))
    ggchord_stop(caller, ": ", name, " must supply one value per observation")
  rep_len(value, nrow(data))
}

ggchord_position_input_mappings <- function(layer, mapping, data) {
  keys <- intersect(ggchord_position_controls, names(mapping))
  caller <- ggchord_layer_input_context(layer)
  stat <- list()
  for (name in keys) {
    q <- mapping[[name]]
    if (ggchord_has_stage(q, "after_scale"))
      ggchord_stop(caller, ": ", name, " cannot use after_scale()")
    if (ggchord_has_stage(q, "after_stat")) {
      expr <- get_expr(q)
      if (is_call(expr, "stage")) expr <- match.call(stage, expr)$after_stat
      rewrite <- function(x) {
        if (is_symbol(x) && grepl("^\\.\\.[[:alnum:]_.]+\\.\\.$", as.character(x)))
          return(sym(substring(as.character(x), 3L, nchar(as.character(x)) - 2L)))
        if (is_call(x, c("after_stat", "stat"))) return(rewrite(x[[2L]]))
        if (is.call(x)) as.call(lapply(as.list(x), rewrite)) else x
      }
      stat[[name]] <- new_quosure(rewrite(expr), get_env(q))
    }
    start <- ggchord_start_mapping(q)
    if (!is.null(start))
      data[[name]] <- ggchord_position_control_value(start, data, name, caller)
  }
  list(data = data, mapped = keys, stat = stat)
}

ggchord_position_stat_controls <- function(data, controls, caller) {
  if (!nrow(data)) return(data)
  for (name in names(controls$stat)) {
    data[[name]] <- ggchord_position_control_value(controls$stat[[name]], data, name, caller)
  }
  missing <- setdiff(controls$mapped, names(data))
  for (name in missing) {
    before <- controls$data[[name]]
    members <- data$source_members
    if (is.null(before) || is.null(members) || any(!lengths(members)))
      ggchord_stop(caller, ": Stat must return ", name, " or unambiguous source_members")
    index <- vapply(members, function(rows) {
      if (anyNA(rows) || any(!rows %in% seq_along(before)) || length(unique(before[rows])) != 1L)
        ggchord_stop(caller, ": Stat output has ambiguous ", name, " in source rows ",
          paste(rows, collapse = ", "))
      rows[1L]
    }, integer(1))
    data[[name]] <- before[index]
  }
  data
}

ggchord_validate_position_controls <- function(data, allowed, caller) {
  fields <- intersect(ggchord_position_controls, names(data))
  for (field in fields) {
    value <- data[[field]]
    known <- !is.na(value)
    used <- if (field %in% c("position_offset", "position_priority")) {
      if (!is.numeric(value) && any(known))
        ggchord_stop(caller, ": ", field, " must be numeric")
      known & value != 0
    } else known
    if (!field %in% allowed && any(used))
      ggchord_stop(caller, ": incompatible ", field, " control")
    if (field %in% c("position_lane", "position_frame", "position_offset", "position_priority") &&
        ((!is.numeric(value) && any(known)) || (is.numeric(value) && any(!is.finite(value[known])))))
      ggchord_stop(caller, ": ", field, " must contain finite numeric values")
    if (field == "position_lane" && any(value[known] < 1 |
        value[known] != trunc(value[known]) | value[known] > .Machine$integer.max))
      ggchord_stop(caller, ": position_lane must contain positive integers or NA")
    if (field == "position_frame" && any(!value[known] %in% c(-3:-1, 1:3)))
      ggchord_stop(caller, ": position_frame must contain -3, -2, -1, 1, 2, or 3")
  }
  invisible(NULL)
}
