# Physical positions are consumed before the geometry is projected. At the
# ggplot2 position stage the resulting Cartesian coordinates pass unchanged.
PositionGgchordLocal <- ggproto("PositionGgchordLocal", ggplot2::PositionIdentity)

ggchord_local_position <- function(position) inherits(position, "PositionGgchordLocal")

ggchord_is_data_identity <- function(position) {
  identical(position, "identity") ||
    (inherits(position, "PositionIdentity") && !ggchord_local_position(position))
}

ggchord_position_controls <- paste0("position_",
  c("unit", "group", "lane", "offset", "priority", "frame"))

ggchord_position_names <- c("feature_offset", "feature_avoid_overlap",
  "feature_by_category", "feature_manual_lanes", "feature_follow",
  "feature_by_strand", "plasmid_inside", "plasmid_outside",
  "transcript_lanes", "reading_frames", "site_spread", "link_endpoints")

ggchord_as_feature_position <- function(position, caller = "feature layer",
    allowed = ggchord_position_names) {
  if (ggchord_is_data_identity(position)) return(position_identity())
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

ggchord_position_value <- function(position, field, seq_id, instance,
    seqs = seq_id, instances = instance) {
  spec <- position$physical[[field]]
  if (is.null(spec)) return(if (field == "lane_pitch") NA_real_ else 0)
  for (domain in c("sequence", "instance")) {
    keys <- setdiff(names(spec[[domain]]), if (domain == "sequence") seqs else instances)
    if (length(keys)) ggchord_stop("position_", position$strategy, "(): unknown ", domain,
      " key in ", field, ": ", paste(keys, collapse = ", "))
  }
  local <- unname(spec$instance[match(instance, names(spec$instance))])
  source <- unname(spec$sequence[match(seq_id, names(spec$sequence))])
  if (length(local) && !is.na(local)) return(local)
  if (length(source) && !is.na(source)) return(source)
  spec$default
}

ggchord_position_references <- function(layout, refs) {
  table <- layout$display_instances
  complete <- layout$complete_display_instances %||% table
  at <- match(refs, table$key)
  source <- table$seq_id[at] %||% as.character(refs)
  instance <- table$instance_id[at] %||% as.character(refs)
  parent <- table$source_instance_id[at] %||% instance
  list(source = source, instance = instance, parent = parent,
    sources = unique(c(layout$complete_reference_ids, complete$seq_id, source)),
    instances = unique(c(complete$instance_id, table$source_instance_id, instance)))
}

ggchord_position_values <- function(position, field, data, layout) {
  refs <- ggchord_position_references(layout, as.character(data$seq_id))
  vapply(seq_along(refs$source), function(i) {
    instance <- refs$instance[i]
    keys <- names(position$physical[[field]]$instance)
    if (!instance %in% keys && refs$parent[i] %in% keys) instance <- refs$parent[i]
    ggchord_position_value(position, field, refs$source[i], instance,
      refs$sources, refs$instances)
  }, numeric(1))
}

ggchord_position <- function(strategy, ..., physical = list(), controls = list()) {
  ggproto(NULL, PositionGgchordLocal, strategy = strategy,
    settings = list(...), physical = physical, controls = Filter(Negate(is.null), controls))
}

ggchord_position_control_quo <- function(q, caller, field) {
  if (rlang::quo_is_null(q)) return(NULL)
  expr <- rlang::get_expr(q)
  if (rlang::is_formula(expr)) {
    if (length(expr) != 2L)
      ggchord_stop(caller, ": ", field, " formula must be one-sided (~ expr)")
    return(rlang::new_quosure(expr[[2L]], rlang::get_env(q)))
  }
  if (is.character(expr) && length(expr) == 1L) {
    if (is.na(expr) || !nzchar(trimws(expr)))
      ggchord_stop(caller, ": ", field, " must be a nonempty column name or expression")
    return(rlang::new_quosure(rlang::sym(expr), rlang::get_env(q)))
  }
  q
}

ggchord_split_position_offset <- function(q, caller) {
  expr <- rlang::get_expr(q)
  if (rlang::is_formula(expr) || (is.character(expr) && length(expr) == 1L))
    return(list(fixed = 0, control = ggchord_position_control_quo(q, caller, "offset")))
  val <- tryCatch(rlang::eval_tidy(q), error = function(e) structure(list(), class = "ggchord_uneval"))
  if (inherits(val, "ggchord_uneval"))
    return(list(fixed = 0, control = q))
  if (is.character(val) && length(val) == 1L && is.null(names(val))) {
    if (is.na(val) || !nzchar(trimws(val)))
      ggchord_stop(caller, ": offset must be a finite physical length or a column name")
    return(list(fixed = 0, control = rlang::new_quosure(rlang::sym(val), rlang::get_env(q))))
  }
  list(fixed = val, control = NULL)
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
    collision, order, max_lanes, collision_scope, ..., physical = list(), controls = list()) {
  collision <- ggchord_position_enum(collision, c("shape", "segments", "span"))
  if (collision == "shape") collision <- "geometry"
  if (is.null(lane_gap)) lane_gap <- if (strategy == "plasmid_inside") 7 else 1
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
    max_lanes = max_lanes, collision_scope = collision_scope, ...,
    physical = physical, controls = controls)
}

#' Place sequence annotations in physical positions
#'
#' Use offsets to move annotations in the reference normal. Automatic lanes
#' use visible thickness and clearance. Use categories, prescribed lanes,
#' biological strand, transcripts or reading frames to select the layout
#' according to the meaning of the annotations.
#'
#' @param offset Signed normal distance in mm, or a column name / expression
#'   supplying per-observation distances. For follow, this is added to
#'   the matched target's placement.
#' @param side Local positive or negative side. Site spread also accepts
#'   `"both"`.
#' @param clearance Minimum clearance from the visible reference backbone.
#' @param lane_gap Minimum gap between automatic lanes. For manual lanes and
#'   reading frames it determines pitch only when `lane_pitch = NULL`.
#' @param padding Additional padding along the reference path.
#' @param collision Along-path occupancy based on `"shape"`,
#'   `"segments"` or the complete `"span"`.
#' @param order Allocate in `"source"` order or by decreasing `"priority"`.
#' @param max_lanes Positive integer limit per partition, or `Inf`.
#' @param collision_scope Optional name for a shared compatible allocation pool.
#' @param levels Explicit category order, otherwise use factor levels or sorted labels.
#' @param group_gap Minimum physical gap between category bands.
#' @param overlap Use `"separate"` to allocate within a band or `"keep"` to retain overlaps.
#' @param domain Train the category domain in the `"plot"` or independently by `"panel"`.
#' @param drop Whether to omit unused categories from the trained domain.
#' @param lane_pitch Uniform positive centre distance, or `NULL` to derive it
#'   from maximum body thickness and `lane_gap`.
#' @param layer ID of the target layer.
#' @param by For `position_lanes_group()`, the grouping column name or expression.
#'   For `position_follow()`, matching column names, or named current-to-target
#'   column names (`NULL` uses the canonical entity identity).
#' @param unit Optional column name or expression identifying co-placed parts
#'   or transcript units.
#' @param lane Optional column name or expression giving one-based fixed lane
#'   numbers (`NA` for automatic).
#' @param frame Column name or expression giving signed biological reading
#'   frames (`-3` to `3`, excluding `0`).
#' @param priority Optional column name or expression giving numeric placement
#'   priority (higher values placed first when `order = "priority"`).
#' @param neutral,bidirectional Placement of neutral and bidirectional features,
#'   one of `"center"`, `"positive"`, `"negative"`, or `"error"`.
#' @param compact Reuse transcript lanes when their occupancy does not conflict.
#' @param orientation Spread symbols `"across"` or `"along"` the path.
#' @param max_displacement Maximum physical site symbol displacement.
#' @param offset2 Independent signed normal endpoint offsets.
#' @return A ggplot2 Position for a compatible ggchord layer.
#' @details Physical lengths accept mm or absolute grid units and can be
#'   supplied by named reference or by a list with `default`, `sequence`
#'   and `instance` entries. Instance settings take precedence over sequence
#'   settings. Supply per-observation placement controls directly to the
#'   `position_*()` constructors (`by`, `unit`, `lane`, `frame`, `priority`,
#'   `offset`) as bare column names, strings, or one-sided formulas rather
#'   than inside `aes()`.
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
#' seqs <- data.frame(seq_id = "A", length = 1000, topology = "linear")
#' features <- data.frame(seq_id = "A", start = c(80, 120),
#'   end = c(230, 300), feature_id = c("one", "two"))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end),
#'     data = features, position = position_lanes()
#'   ) +
#'   coord_collinear()
#' @export
position_offset <- function(offset = 0, side = "auto", unit = NULL, priority = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("auto", "positive", "negative"))
  off <- ggchord_split_position_offset(rlang::enquo(offset), "position_offset()")
  distance <- ggchord_position_mm(off$fixed, "offset", 0, signed = side == "auto")
  if (side == "negative") distance <- lapply(distance, `-`)
  controls <- list(
    position_offset = off$control,
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_offset()", "unit"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_offset()", "priority")
  )
  ggchord_position("feature_offset", side = side, physical = list(offset = distance), controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes <- function(side = "positive", clearance = 1, lane_gap = NULL, padding = 0,
    collision = "shape", order = "source", max_lanes = Inf, collision_scope = NULL,
    unit = NULL, lane = NULL, priority = NULL, offset = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative", "inside", "outside"))
  region <- if (side %in% c("inside", "outside")) side
  strategy <- switch(side, inside = "plasmid_inside", outside = "plasmid_outside",
    "feature_avoid_overlap")
  controls <- list(
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes()", "unit"),
    position_lane = ggchord_position_control_quo(rlang::enquo(lane), "position_lanes()", "lane"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes()", "priority"),
    position_offset = ggchord_position_control_quo(rlang::enquo(offset), "position_lanes()", "offset")
  )
  ggchord_allocator_position(strategy, clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, body_region = region,
    side = switch(side, inside = "negative", outside = "positive", side),
    controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes_group <- function(by = NULL, levels = NULL, side = "positive", clearance = 1,
    group_gap = 1, lane_gap = NULL, padding = 0, overlap = "separate", collision = "shape",
    order = "source", domain = "plot", drop = FALSE, max_lanes = Inf, collision_scope = NULL,
    unit = NULL, lane = NULL, priority = NULL, offset = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(levels) && (!is.character(levels) || anyNA(levels) ||
      any(!nzchar(levels)) || anyDuplicated(levels)))
    ggchord_stop("levels must contain unique, nonempty categories")
  side <- ggchord_position_enum(side, c("positive", "negative"))
  overlap <- ggchord_position_enum(overlap, c("separate", "keep"))
  domain <- ggchord_position_enum(domain, c("plot", "panel"))
  drop <- ggchord_position_flag(drop, "drop")
  controls <- list(
    position_group = ggchord_position_control_quo(rlang::enquo(by), "position_lanes_group()", "by"),
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes_group()", "unit"),
    position_lane = ggchord_position_control_quo(rlang::enquo(lane), "position_lanes_group()", "lane"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes_group()", "priority"),
    position_offset = ggchord_position_control_quo(rlang::enquo(offset), "position_lanes_group()", "offset")
  )
  ggchord_allocator_position("feature_by_category", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = side, levels = levels,
    overlap = overlap, domain = domain, drop = drop,
    physical = list(band_gap = ggchord_position_mm(group_gap, "group_gap", 1)),
    controls = controls)
}

ggchord_fixed_lane_position <- function(strategy, clearance, lane_pitch, lane_gap, ..., controls = list()) {
  ggchord_position(strategy, ..., physical = list(
    clearance = ggchord_position_mm(clearance, "clearance", 1),
    lane_gap = ggchord_position_mm(lane_gap %||% 1, "lane_gap", 1),
    lane_pitch = if (!is.null(lane_pitch)) ggchord_position_mm(
      lane_pitch, "lane_pitch", NA_real_, positive = TRUE)),
    controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes_manual <- function(lane = NULL, side = "positive", lane_pitch = NULL, clearance = 1,
    lane_gap = NULL, unit = NULL, priority = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative"))
  controls <- list(
    position_lane = ggchord_position_control_quo(rlang::enquo(lane), "position_lanes_manual()", "lane"),
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes_manual()", "unit"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes_manual()", "priority")
  )
  ggchord_fixed_lane_position("feature_manual_lanes", clearance, lane_pitch, lane_gap,
    side = side, controls = controls)
}

#' @rdname position_offset
#' @export
position_follow <- function(layer, by = NULL, offset = 0, unit = NULL, priority = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.character(layer) || length(layer) != 1L || is.na(layer) || !nzchar(layer))
    ggchord_stop("layer must be one nonempty layer ID")
  if (!is.null(by)) {
    if (!is.character(by) || !length(by) || anyNA(by) || any(!nzchar(by)) || anyDuplicated(by))
      ggchord_stop("by must identify unique matching columns")
    if (!is.null(names(by))) ggchord_position_keys(by, "by")
  }
  off <- ggchord_split_position_offset(rlang::enquo(offset), "position_follow()")
  controls <- list(
    position_offset = off$control,
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_follow()", "unit"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_follow()", "priority")
  )
  ggchord_position("feature_follow", layer = layer, by = by,
    physical = list(offset = ggchord_position_mm(off$fixed, "offset", 0, signed = TRUE)),
    controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes_strand <- function(clearance = 1, lane_gap = 1, padding = 0,
    overlap = "separate", neutral = "center", bidirectional = "center", collision = "shape",
    order = "source", max_lanes = Inf, collision_scope = NULL,
    unit = NULL, lane = NULL, priority = NULL, offset = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  overlap <- ggchord_position_enum(overlap, c("separate", "keep"))
  options <- c("center", "positive", "negative", "error")
  neutral <- ggchord_position_enum(neutral, options)
  bidirectional <- ggchord_position_enum(bidirectional, options)
  controls <- list(
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes_strand()", "unit"),
    position_lane = ggchord_position_control_quo(rlang::enquo(lane), "position_lanes_strand()", "lane"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes_strand()", "priority"),
    position_offset = ggchord_position_control_quo(rlang::enquo(offset), "position_lanes_strand()", "offset")
  )
  ggchord_allocator_position("feature_by_strand", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, overlap = overlap,
    neutral = neutral, bidirectional = bidirectional, controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes_transcript <- function(unit = NULL, side = "positive", compact = FALSE, clearance = 1,
    lane_gap = NULL, padding = 0, collision = "span", order = "source", max_lanes = Inf,
    collision_scope = NULL, lane = NULL, priority = NULL, offset = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  side <- ggchord_position_enum(side, c("positive", "negative"))
  compact <- ggchord_position_flag(compact, "compact")
  controls <- list(
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes_transcript()", "unit"),
    position_lane = ggchord_position_control_quo(rlang::enquo(lane), "position_lanes_transcript()", "lane"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes_transcript()", "priority"),
    position_offset = ggchord_position_control_quo(rlang::enquo(offset), "position_lanes_transcript()", "offset")
  )
  ggchord_allocator_position("transcript_lanes", clearance, lane_gap, padding,
    collision, order, max_lanes, collision_scope, side = side, compact = compact,
    controls = controls)
}

#' @rdname position_offset
#' @export
position_lanes_frame <- function(frame = NULL, clearance = 1, lane_pitch = NULL, lane_gap = 1,
    unit = NULL, priority = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  controls <- list(
    position_frame = ggchord_position_control_quo(rlang::enquo(frame), "position_lanes_frame()", "frame"),
    position_unit = ggchord_position_control_quo(rlang::enquo(unit), "position_lanes_frame()", "unit"),
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_lanes_frame()", "priority")
  )
  ggchord_fixed_lane_position("reading_frames", clearance, lane_pitch, lane_gap, controls = controls)
}

#' @rdname position_offset
#' @export
position_spread <- function(orientation = "across", side = "positive", max_displacement = 5,
    padding = 0, order = "source", collision_scope = NULL, priority = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  orientation <- ggchord_position_enum(orientation, c("across", "along"))
  direction <- if (orientation == "across") "normal" else "tangent"
  side <- ggchord_position_enum(side, c("positive", "negative", "both"))
  order <- ggchord_position_enum(order, c("source", "priority"))
  if (!is.null(collision_scope) && (!is.character(collision_scope) ||
      length(collision_scope) != 1L || is.na(collision_scope) || !nzchar(collision_scope)))
    ggchord_stop("collision_scope must be NULL or a nonempty name")
  controls <- list(
    position_priority = ggchord_position_control_quo(rlang::enquo(priority), "position_spread()", "priority")
  )
  ggchord_position("site_spread", direction = direction, side = side,
    order = order, collision_scope = collision_scope, physical = list(
      max_displacement = ggchord_position_mm(max_displacement, "max_displacement", 5),
      padding = ggchord_position_mm(padding, "padding", 0)),
    controls = controls)
}

#' @rdname position_offset
#' @export
position_offset_ends <- function(offset = 0, offset2 = 0) {
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_position("link_endpoints", physical = list(
    query_offset = ggchord_position_mm(offset, "offset", 0, signed = TRUE),
    subject_offset = ggchord_position_mm(offset2, "offset2", 0, signed = TRUE)))
}

ggchord_position_control_value <- function(mapping, data, name, caller) {
  if (rlang::quo_is_symbol(mapping)) {
    sym_name <- rlang::as_string(rlang::get_expr(mapping))
    if (!sym_name %in% names(data)) {
      env_val <- tryCatch(rlang::eval_tidy(mapping), error = function(e) NULL)
      if (is.character(env_val) && length(env_val) == 1L && !is.na(env_val) && env_val %in% names(data))
        mapping <- rlang::new_quosure(rlang::sym(env_val), rlang::get_env(mapping))
    }
  }
  value <- ggchord_eval_input_mapping(name, mapping, data, caller)
  if (!is.atomic(value) || !is.null(dim(value)) ||
      !length(value) %in% c(1L, nrow(data)))
    ggchord_stop(caller, ": ", name, " must supply one value per observation")
  rep_len(value, nrow(data))
}

ggchord_position_input_mappings <- function(layer, mapping, data) {
  caller <- ggchord_layer_input_context(layer)
  bad <- intersect(ggchord_position_controls, names(mapping))
  if (length(bad))
    ggchord_stop(caller, ": ", bad[1L],
      " is no longer an aes() role; pass it to position_*() instead (e.g. position_lanes_group(by = ...), position_lanes_frame(frame = ...), position_lanes_manual(lane = ...))")
  pos_obj <- layer$ggchord_params$feature_position %||% layer$position
  pos_controls <- if (ggchord_local_position(pos_obj)) pos_obj$controls %||% list() else list()
  keys <- intersect(ggchord_position_controls, names(pos_controls))
  negate_offset <- ggchord_local_position(pos_obj) &&
    identical(pos_obj$strategy, "feature_offset") &&
    identical(pos_obj$settings$side, "negative")
  stat <- list()
  raw <- data
  for (name in keys) {
    q <- pos_controls[[name]]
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
    if (!is.null(start)) {
      val <- ggchord_position_control_value(start, raw, name, caller)
      if (negate_offset && name == "position_offset" && is.numeric(val)) val <- -val
      data[[name]] <- val
    }
  }
  if (!isTRUE(layer$ggchord_params$instance_input))
    data[intersect(names(data), setdiff(ggchord_position_controls, keys))] <- NULL
  list(data = data, mapped = keys, stat = stat, negate_offset = negate_offset)
}

ggchord_position_stat_controls <- function(data, controls, caller) {
  if (!nrow(data)) return(data)
  for (name in names(controls$stat)) {
    val <- ggchord_position_control_value(controls$stat[[name]], data, name, caller)
    if (isTRUE(controls$negate_offset) && name == "position_offset" && is.numeric(val)) val <- -val
    data[[name]] <- val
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
