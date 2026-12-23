#' Configure one component of a shape
#'
#' @param shape Part outline, interpreted by the receiving slot.
#' @param length,width Positive physical dimensions in mm or absolute grid units.
#' @param fill,colour Fill and outline. Use NA to suppress a channel.
#' @return Component settings for [shape_spec()].
#' @examples
#' shape_part(width = 3, fill = "#B54F39")
#' @export
shape_part <- function(shape = NULL, length = NULL, width = NULL, fill = NULL, colour = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.null(shape)) shape <- ggchord_match_choice(shape, c("block", "line", "double",
    "band", "none", "tick", "triangle", "cap", "notch", "circle", "diamond"), "shape")
  for (colour_value in list(fill, colour))
    if (!is.null(colour_value)) ggchord_encode_body_colour(colour_value)
  structure(Filter(Negate(is.null), list(shape = shape,
    length = ggchord_feature_shape_mm(length, "length"),
    width = ggchord_feature_shape_mm(width, "width"), fill = fill, colour = colour)),
    class = "ggchord_shape_part")
}

#' Specify the geometry and paint of a shape
#'
#' @param name Preset or prototype for a custom outline.
#' @param orientation Extension axis, auto, along or across.
#' @param direction Forward or reverse along a path, toward or away across it.
#' @param body,head,tail Components from [shape_part()]. Each field can be set once.
#' @param marker Triangle, circle, diamond or a marker component.
#' @param marker_at Relative positions from zero to one.
#' @param marker_count Number of evenly spaced markers, exclusive with marker_at.
#' @param marker_mode Automatic, overlay or integrated placement.
#' @param body_shape,head_shape,tail_shape Prototype component outlines.
#' @param body_length,head_length,tail_length,cap_length Physical lengths in mm.
#' @param body_width,head_width,tail_width,cap_width Physical widths in mm.
#' @param body_fill,body_colour,head_fill,head_colour,tail_fill,tail_colour
#'   Part paints override the layer colour for that part. NA switches off a channel.
#' @param short_span Treatment for short intervals, shrink, block or error.
#' @return A single character key suitable for a layer or manual shape scale.
#' @eval ggchord_feature_preset_rd()
#' @examples
#' red <- shape_part(width = 3, fill = "#B54F39")
#' arrow_key <- shape_spec("arrow_block", head = red, head_length = 2)
#' shape_spec("lollipop", head = red, body_length = 5, body_width = 0.35,
#'   orientation = "across")
#' ggplot2::scale_shape_manual(values = c(CDS = arrow_key, domain = "block"))
#' @export
shape_spec <- function(name = "prototype", orientation = "auto", direction = "auto",
    body = NULL, head = NULL, tail = NULL, marker = NULL, marker_at = NULL,
    marker_count = NULL, marker_mode = "auto", body_shape = NULL, body_length = NULL,
    body_width = NULL, head_shape = NULL, head_length = NULL, head_width = NULL,
    tail_shape = NULL, tail_length = NULL, tail_width = NULL, cap_length = NULL,
    cap_width = NULL, body_fill = NULL, body_colour = NULL, head_fill = NULL,
    head_colour = NULL, tail_fill = NULL, tail_colour = NULL, short_span = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  name <- ggchord_match_choice(name, c("prototype", names(ggchord_feature_presets),
    "line", "double", "band", "ribbon", "slash", "double_slash", "zigzag"), "name")
  orientation <- ggchord_match_choice(orientation, c("auto", "along", "across"), "orientation")
  direction <- ggchord_match_choice(direction, c("auto", "forward", "reverse", "toward", "away"), "direction")
  marker_mode <- ggchord_match_choice(marker_mode, c("auto", "overlay", "integrated"), "marker_mode")
  if (!is.null(marker_at) && !is.null(marker_count))
    ggchord_stop("Choose marker_at or marker_count")
  if (!is.null(marker_at) && (!is.numeric(marker_at) || !length(marker_at) ||
      any(!is.finite(marker_at) | marker_at < 0 | marker_at > 1)))
    ggchord_stop("marker_at must contain relative positions from 0 to 1")
  if (!is.null(marker_count) && (!is.numeric(marker_count) || length(marker_count) != 1L ||
      !is.finite(marker_count) || marker_count < 0 || marker_count != trunc(marker_count)))
    ggchord_stop("marker_count must be a nonnegative integer")
  if (is.character(marker)) marker <- shape_part(shape = marker)
  if (!is.null(marker) && (!inherits(marker, "ggchord_shape_part") ||
      (!is.null(marker$shape) && !marker$shape %in% c("circle", "diamond", "triangle"))))
    ggchord_stop("Invalid marker component")
  short_feature <- short_span
  options <- list(body_shape = body_shape, head_shape = head_shape, tail_shape = tail_shape,
    short_feature = short_feature, body_width = body_width, head_length = head_length,
    head_width = head_width, tail_length = tail_length, tail_width = tail_width,
    cap_length = cap_length, cap_width = cap_width, body_fill = body_fill,
    body_colour = body_colour, head_fill = head_fill, head_colour = head_colour,
    tail_fill = tail_fill, tail_colour = tail_colour)
  options$body_length <- body_length
  parts <- list(body = body, head = head, tail = tail, marker = marker)
  for (slot in names(parts)) {
    part <- parts[[slot]]
    if (is.null(part)) next
    if (!inherits(part, "ggchord_shape_part")) ggchord_stop(slot, " must use shape_part()")
    for (field in names(part)) {
      key <- paste(slot, field, sep = "_")
      if (!is.null(options[[key]])) ggchord_stop("Duplicate shape field: ", key)
      options[[key]] <- part[[field]]
    }
  }
  if (orientation != "auto") options$orientation <- orientation
  if (direction != "auto") options$direction <- direction
  if (marker_mode != "auto") options$marker_mode <- marker_mode
  if (!is.null(marker_at)) options$marker_at <- paste(marker_at, collapse = ",")
  options$marker_count <- marker_count
  options <- Filter(Negate(is.null), options)
  if (!length(options)) return(if (name == "prototype") "block" else name)
  sizes <- intersect(names(options), c("body_length", "body_width", "head_length", "head_width",
    "tail_length", "tail_width", "cap_length", "cap_width"))
  for (field in sizes)
    options[[field]] <- ggchord_feature_shape_mm(options[[field]], field)
  paints <- grep("_(fill|colour)$", names(options), value = TRUE)
  options[paints] <- lapply(options[paints], ggchord_encode_body_colour)
  ggchord_resolve_feature_profile(name, options)
  paste("ggchord", "parts", name, paste(names(options), options, sep = "=", collapse = ";"),
    sep = ":")
}

ggchord_feature_parts_fields <- function() {
  c("orientation", "direction", "body_length", "marker_mode", "marker_at", "marker_count",
    "marker_shape", "marker_width", "marker_length", "marker_fill", "marker_colour",
    "body_shape", "head_shape", "tail_shape", "short_feature", "body_width",
    "head_length", "head_width", "tail_length", "tail_width", "cap_length",
    "cap_width", "body_fill", "body_colour", "head_fill", "head_colour",
    "tail_fill", "tail_colour")
}

ggchord_resolve_feature_profile <- function(name, options = list()) {
  extra <- options[grep("^(marker_|orientation$|direction$|body_length$)", names(options))]
  options[names(extra)] <- NULL
  if (name %in% c("line", "double", "band", "ribbon", "slash", "double_slash", "zigzag"))
    return(c(list(name = name), options, extra))
  topology <- intersect(c("body_shape", "head_shape", "tail_shape"), names(options))
  if (name == "prototype") {
    body <- ggchord_match_choice(options$body_shape %||% "block",
      c("block", "line", "none", "tick", "cut"), "shape_spec(): body_shape")
    ends <- c("none", "triangle", "cap", "notch")
    head <- ggchord_match_choice(options$head_shape %||% "none", c(ends, "circle", "diamond"),
      "shape_spec(): head_shape")
    tail <- ggchord_match_choice(options$tail_shape %||% "none", ends, "shape_spec(): tail_shape")
    preset <- match(paste(body, head, tail), ggchord_feature_topologies)
    if (!is.na(preset)) {
      name <- names(ggchord_feature_presets)[preset]
      profile <- ggchord_feature_presets[[preset]]
    } else {
      if (!body %in% c("block", "line") || !head %in% ends)
        ggchord_stop("shape_spec(): use an admissible body, head and tail combination")
      profile <- ggchord_feature_preset(body, head, tail)
    }
  } else {
    profile <- ggchord_feature_presets[[name]]
    if (is.null(profile)) {
      if (length(options)) ggchord_stop("shape_spec(): unknown preset ", name)
      return(list(name = name))
    }
    changed_topology <- topology[vapply(topology, function(k) !identical(options[[k]], profile[[k]]), logical(1))]
    if (length(changed_topology))
      ggchord_stop("shape_spec(): use the prototype to configure the body, head or tail shape")
  }
  invalid <- setdiff(names(options), c(topology, profile$parameters))
  if (length(invalid))
    ggchord_stop("shape_spec(): ", invalid[1L], " does not apply to this profile")
  profile[names(options)] <- options
  profile$short_feature <- ggchord_match_choice(profile$short_feature %||% "shrink",
    c("shrink", "block", "error"), "shape_spec(): short_feature")
  for (end in c("head", "tail")) {
    if (profile[[paste0(end, "_shape")]] != "cap") next
    for (dimension in c("length", "width")) {
      field <- paste0(end, "_", dimension)
      profile[[field]] <- profile[[field]] %||% profile[[paste0("cap_", dimension)]]
    }
  }
  for (field in grep("_(fill|colour)$", names(profile), value = TRUE)) {
    if (identical(profile[[field]], "NA")) profile[[field]] <- NA_character_
  }
  # Use the existing whole-outline draw for unmodified presets. A configured
  # end, component size or part colour uses the common component geometry.
  active <- setdiff(names(options), topology)
  changes_parts <- if (name %in% c("arrow_block", "arrow_flush"))
    setdiff(active, c("head_length", "head_width", "short_feature")) else active
  profile$components <- profile$anchor == "span" && (identical(name, "prototype") ||
    (name != "block" && length(changes_parts) > 0L))
  profile$name <- name
  direction <- extra$direction %||% "auto"
  axis <- extra$orientation %||% "auto"
  if (direction != "auto" && !name %in% c("arrow", "arrow_block", "arrow_flush", "triangle", "chevron", "prototype"))
    ggchord_stop("A direction requires a directional shape")
  if ((axis == "along" && direction %in% c("toward", "away")) ||
      (axis == "across" && direction %in% c("forward", "reverse")))
    ggchord_stop("Incompatible shape direction and orientation")
  if (!is.null(extra$body_length) && !name %in% c("arrow", "lollipop"))
    ggchord_stop("body_length requires a transverse arrow or lollipop")
  c(profile, extra)
}

ggchord_encode_body_colour <- function(value) {
  if (identical(value, NA)) return("NA")
  if (!is.character(value) || length(value) != 1L)
    ggchord_stop("shape_spec(): colours must be single colour strings or NA")
  if (is.na(value)) return("NA")
  rgb <- grDevices::col2rgb(value, alpha = TRUE)
  grDevices::rgb(rgb[1L], rgb[2L], rgb[3L], rgb[4L], maxColorValue = 255)
}

ggchord_feature_shape_mm <- function(value, name) {
  if (is.null(value)) return(NULL)
  mm <- ggchord_physical_mm(value, name, TRUE)
  if (!is.numeric(mm) || length(mm) != 1L || mm <= 0)
    ggchord_stop("shape_spec(): ", name, " must be a positive physical size")
  mm
}

ggchord_parse_feature_shape <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value))
    ggchord_stop("shape must be a preset name or a shape_spec() specification")
  if (!startsWith(value, "ggchord:")) {
    return(ggchord_resolve_feature_profile(value))
  }
  fields <- strsplit(value, ":", fixed = TRUE)[[1L]]
  if (length(fields) == 4L && identical(fields[2L], "parts")) {
    pairs <- strsplit(strsplit(fields[4L], ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
    if (any(lengths(pairs) != 2L)) ggchord_stop("Invalid shape_spec() specification")
    keys <- vapply(pairs, `[[`, character(1), 1L)
    if (anyDuplicated(keys) || any(!keys %in% ggchord_feature_parts_fields()))
      ggchord_stop("Invalid shape_spec() specification")
    options <- setNames(lapply(pairs, `[[`, 2L), keys)
    sizes <- grep("_(length|width)$", keys, value = TRUE)
    for (field in sizes) options[[field]] <- ggchord_feature_shape_mm(
      suppressWarnings(as.numeric(options[[field]])), field)
    paints <- grep("_(fill|colour)$", keys, value = TRUE)
    for (field in paints)
      if (options[[field]] != "NA") options[[field]] <- ggchord_encode_body_colour(options[[field]])
    result <- ggchord_resolve_feature_profile(fields[3L], options)
    if (!is.null(result$marker_at)) result$marker_at <- as.numeric(strsplit(result$marker_at, ",", fixed = TRUE)[[1L]])
    if (!is.null(result$marker_count)) result$marker_count <- as.numeric(result$marker_count)
  } else {
    ggchord_stop("Invalid shape_spec() specification")
  }
  result$value <- value
  result
}

ggchord_shape_body_styles <- function(data, specifications, explicit) {
  ggchord_shape_part_styles(data, specifications, "body", explicit)
}

ggchord_shape_part_styles <- function(data, specifications, part, explicit) {
  if (!length(specifications)) return(data)
  values <- unique(specifications[which(startsWith(specifications, "ggchord:"))])
  roles <- rep_len(part, length(specifications))
  for (value in values) {
    spec <- ggchord_parse_feature_shape(value)
    for (channel in c("fill", "colour")) {
      for (role in unique(roles[specifications %in% value])) {
        colour <- spec[[paste(role, channel, sep = "_")]]
        rows <- which(specifications == value & roles == role)
        if (!is.null(colour)) data[[channel]][rows] <- colour
      }
    }
  }
  data
}

ggchord_reject_shape_dots <- function(dots) {
  if ("head_style" %in% names(dots))
    ggchord_stop("head_style was replaced by shape = 'arrow', 'arrow_flush', or 'triangle'")
  moved <- intersect(c("head_length", "head_width", "short_feature"), names(dots))
  if (length(moved))
    ggchord_stop(moved[1L], " now belongs in shape = shape_spec(...)")
}
