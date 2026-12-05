# A shape describes parts in the tangent/normal frame of a reference. Its
# placement specifies which source positions supply that frame.
ggchord_feature_preset <- function(body, head = "none", tail = "none",
    placement = c(interval = "span"), width_rule = "adjustable") {
  locations <- names(placement)
  anchor <- if ("interval" %in% locations) unname(placement["interval"]) else "cut"
  length_rule <- if (body == "none" && head == "triangle") "span" else "adjustable"
  parameters <- character()
  if (body != "none") {
    parameters <- c("body_width", "body_colour")
    if (!body %in% c("tick", "cut") && !(body == "line" && head == "circle"))
      parameters <- c(parameters, "body_fill")
  }
  for (end in c("head", "tail")) {
    kind <- if (end == "head") head else tail
    if (kind == "none") next
    fields <- c("fill", "colour")
    if (kind != "notch" && !(end == "head" && width_rule == "body"))
      fields <- c("width", fields)
    if (!kind %in% c("circle", "diamond") && !(end == "head" && length_rule == "span"))
      fields <- c("length", fields)
    parameters <- c(parameters, paste(end, fields, sep = "_"))
  }
  if ("cap" %in% c(head, tail)) parameters <- c(parameters, "cap_length", "cap_width")
  if (anchor == "span" && body != "none" && (head != "none" || tail != "none"))
    parameters <- c(parameters, "short_feature")
  list(body_shape = body, head_shape = head, tail_shape = tail,
    anchor = anchor, placement = placement, locations = locations,
    width_rule = width_rule, length_rule = length_rule,
    parameters = parameters)
}

ggchord_feature_presets <- local({
  all_locations <- c(interval = "span", site = "pos", cut = "each_boundary")
  midpoint <- c(interval = "midpoint", site = "pos", cut = "each_boundary")
  list(
    block = ggchord_feature_preset("block", placement = all_locations),
    arrow = ggchord_feature_preset("block", "triangle"),
    arrow_flush = ggchord_feature_preset("block", "triangle", width_rule = "body"),
    arrow_triangle = ggchord_feature_preset("none", "triangle"),
    diamond = ggchord_feature_preset("none", "diamond", placement = midpoint),
    capped_line = ggchord_feature_preset("line", "cap", "cap"),
    arrow_arc = ggchord_feature_preset("line", "triangle"),
    chevron = ggchord_feature_preset("block", "triangle", "notch"),
    lollipop = ggchord_feature_preset("line", "circle", placement = midpoint),
    point = ggchord_feature_preset("none", "circle", placement = midpoint),
    tick = ggchord_feature_preset("tick",
      placement = c(interval = "midpoint", site = "pos", cut = "preferred_boundary")),
    cut = ggchord_feature_preset("cut", placement = c(cut = "each_boundary"))
  )
})

ggchord_shapes_at <- function(location) {
  names(Filter(function(p) location %in% p$locations, ggchord_feature_presets))
}

ggchord_feature_shapes <- c(ggchord_shapes_at("interval"), "prototype")
ggchord_feature_heads <- names(Filter(function(p)
  p$head_shape == "triangle" && p$tail_shape == "none", ggchord_feature_presets))
ggchord_midpoint_shapes <- names(Filter(function(p) p$anchor == "midpoint", ggchord_feature_presets))
ggchord_site_shapes <- ggchord_shapes_at("site")
ggchord_site_filled_shapes <- intersect(ggchord_site_shapes, names(Filter(
  function(p) any(c("body_fill", "head_fill") %in% p$parameters), ggchord_feature_presets)))

# The ordinary triangle on a block is the unconstrained prototype. A named
# flush arrow additionally binds its head width to its shaft at draw time.
ggchord_feature_topologies <- vapply(ggchord_feature_presets, function(p)
  paste(p$body_shape, p$head_shape, p$tail_shape), character(1))

# Roxygen reads the same catalogue that validates fixed and mapped profiles.
ggchord_feature_preset_rd <- function() {
  rows <- vapply(names(ggchord_feature_presets), function(name) {
    p <- ggchord_feature_presets[[name]]
    sprintf("| `%s` | `%s` | `%s` | `%s` | %s |", name,
      p$body_shape, p$head_shape, p$tail_shape, paste(p$locations, collapse = ", "))
  }, character(1))
  c("@section Presets and locations:",
    "A site uses its residue position. Intervals use their visible span or its midpoint.",
    "At cuts, `tick` chooses the top boundary when known and otherwise the bottom one.",
    "`cut` draws the known strand boundaries separately.", "",
    "| Preset | Body | Head | Tail | Locations |", "| --- | --- | --- | --- | --- |", rows)
}
