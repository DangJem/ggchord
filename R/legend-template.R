# The V3 artwork uses a 65 by 52 coordinate system with y increasing downwards.
ggchord_legend_artwork_mm <- c(6.5, 5.2)

ggchord_legend_x <- function(x) unit(x / 65, "npc")
ggchord_legend_y <- function(y) unit(1 - y / 52, "npc")

ggchord_legend_slot <- function(glyph, box, scale = 1, clip = "inherit") {
  grobTree(glyph, vp = viewport(x = box[1], y = box[2], width = box[3], height = box[4],
    clip = clip, gp = gpar(lex = scale, cex = scale)))
}

ggchord_legend_slots <- function(n, size) {
  columns <- seq_len(n)
  rows <- ceiling(n / columns)
  at <- which.max(pmin(size[1] / columns / 1.9, size[2] / rows / 1.65))
  ncol <- columns[at]
  nrow <- rows[at]
  index <- seq_len(n) - 1L
  row <- index %/% ncol
  columns_in_row <- pmin(ncol, n - row * ncol)
  cbind(x = .5 + (index %% ncol - (columns_in_row - 1) / 2) / ncol,
    y = 1 - (row + .5) / nrow, width = .90 / ncol, height = .90 / nrow)
}

ggchord_legend_groups <- function(parts) {
  sources <- lapply(parts, function(part) if (part$builtin) part$source)
  categories <- vapply(parts, function(part) part$category %||% "", character(1))
  # Keep a genuinely shared scale together when its layers map different
  # columns. It can join another scale only if its category agrees
  # across all the participating glyphs.
  by_source <- split(rep(categories, lengths(sources)), unlist(sources, use.names = FALSE))
  compatible <- vapply(by_source, function(keys) nzchar(keys[1L]) &&
    all(keys == keys[1L]), logical(1))
  ids <- vapply(seq_along(parts), function(i) {
    source <- sources[[i]]
    if (nzchar(categories[i]) && all(compatible[as.character(source)]))
      return(paste0("category:", categories[i]))
    if (length(source) == 1L) as.character(source) else paste0("part:", i)
  }, character(1))
  # A fixed glyph admitted by show.legend has no scale of its own. Place
  # it in the template only when the key offers one unambiguous mapped group.
  mapped <- unique(ids[lengths(sources) > 0L])
  if (length(mapped) == 1L && !startsWith(mapped, "part:")) {
    fixed <- vapply(parts, function(part) isTRUE(part$fixed_key), logical(1))
    ids[fixed] <- mapped
  }
  split(parts, match(ids, unique(ids)))
}

ggchord_legend_plan <- function(parts, size) {
  if (!length(parts)) return(list(groups = list(), crowded = FALSE))
  groups <- ggchord_legend_groups(parts)
  outer <- if (length(groups) == 1L) matrix(c(.5, .5, 1, 1), nrow = 1L) else
    ggchord_legend_slots(length(groups), size)
  layouts <- lapply(seq_along(groups), function(i) {
    group <- groups[[i]]
    box <- outer[i, ]
    room <- size * box[3:4]
    n <- length(group)
    roles <- vapply(group, `[[`, character(1), "role")
    marks <- vapply(group, ggchord_legend_mark_mm, numeric(1))
    composition <- NULL
    if (n >= 2L && !anyDuplicated(roles) && all(vapply(group, `[[`, logical(1), "builtin"))) {
      candidate <- ggchord_legend_composition(group)
      if (ggchord_legend_fits(group, candidate, room)) {
        composition <- candidate
      } else if (length(candidate$boxes) >= 2L) {
        candidate <- ggchord_legend_composition(group, stagger = TRUE)
        if (ggchord_legend_fits(group, candidate, room)) composition <- candidate
      }
    }
    compact <- !is.null(composition)
    stagger <- n == 2L && all(roles %in% c("gene", "feature", "primer")) &&
      length(unique(roles)) == 1L && all(room >= c(4.9, 4.1))
    slots <- if (compact || n == 1L) NULL else if (stagger) {
      rbind(c(.35, .65, .69, .46), c(.62, .31, .69, .46))
    } else ggchord_legend_slots(n, room)
    single_room <- if (is.null(slots)) room else room * slots[1L, 3:4]
    crowded <- any(single_room < c(1.45, 1.25)) || max(marks) * .52 > min(single_room)
    list(parts = group, box = box, room = room, compact = compact, separated = length(groups) > 1L,
      slots = slots, composition = composition, crowded = crowded)
  })
  list(groups = layouts, crowded = any(vapply(layouts, `[[`, logical(1), "crowded")))
}

ggchord_legend_mark_mm <- function(part) {
  if (!part$builtin) return(0)
  style <- part$style
  marker <- if (part$role == "site" && part$shape %in% ggchord_site_filled_shapes)
    (style$size %||% 2) + (style$stroke %||% .4) else 0
  arrow <- part$params$arrow
  arrow_mm <- if (inherits(arrow, "arrow")) convertWidth(arrow$length[1L], "mm", TRUE) else 0
  max(0, marker, style$linewidth, arrow_mm, na.rm = TRUE)
}

ggchord_legend_single <- function(part, box, room, separated) {
  if (part$builtin)
    return(ggchord_legend_slot(ggchord_contact_key(list(part), room, separated), box, clip = "on"))
  glyph <- part$draw(part$data, part$params, room)
  extent <- 10 * c(attr(glyph, "width") %||% 0, attr(glyph, "height") %||% 0)
  out <- ggchord_legend_slot(glyph, box, clip = "on")
  attr(out, "ggchord_key_crowded") <- any(extent > room)
  out
}

ggchord_legend_render <- function(layout) {
  groups <- lapply(layout$groups, function(layout) {
    box <- layout$box
    room <- layout$room
    parts <- layout$parts
    if (layout$compact)
      return(ggchord_legend_slot(ggchord_contact_key(parts, room, composition = layout$composition), box))
    if (is.null(layout$slots))
      return(ggchord_legend_single(parts[[1L]], box, room, layout$separated))
    glyphs <- lapply(seq_along(parts), function(i) {
      slot <- layout$slots[i, ]
      ggchord_legend_single(parts[[i]], slot, room * slot[3:4], separated = TRUE)
    })
    ggchord_legend_slot(do.call(grobTree, glyphs), box)
  })
  do.call(grobTree, groups)
}

# Match the reference stroke at the geom default and retain the relative
# differences between trained or fixed line widths.
ggchord_legend_pen <- function(part, gp, width, default) {
  if (is.null(gp$lwd)) return(gp)
  linewidth <- part$style$linewidth %||% default
  gp$lwd <- if (is.na(linewidth)) 0 else width * (96 / 25.4 / 10) * linewidth / default
  gp
}

ggchord_legend_translucent <- function(colour, opacity) {
  if (is.null(colour)) return(colour)
  if (inherits(colour, "GridLinearGradient")) {
    colour$colours <- ggchord_legend_translucent(colour$colours, opacity)
    return(colour)
  }
  if (!is.character(colour)) return(colour)
  scales::alpha(colour, grDevices::col2rgb(colour, alpha = TRUE)[4L, ] / 255 * opacity)
}

ggchord_legend_polygon <- function(xy, gp) {
  polygonGrob(ggchord_legend_x(xy[, 1L]), ggchord_legend_y(xy[, 2L]), gp = gp)
}

ggchord_legend_curve <- function(points, straight = FALSE) {
  t <- seq(0, 1, length.out = 25L)
  if (straight) return(cbind(
    x = (1 - t) * points[1L, 1L] + t * points[4L, 1L],
    y = (1 - t) * points[1L, 2L] + t * points[4L, 2L]))
  cbind((1 - t)^3, 3 * (1 - t)^2 * t, 3 * (1 - t) * t^2, t^3) %*% points
}

ggchord_legend_rounded_seq_arrow <- function(arrow, y, gp, scale, first_x, last_x) {
  angle <- arrow$angle[1L] * pi / 180
  head_length <- grid::unit.pmin(arrow$length[1L] * scale,
    ggchord_legend_x(22) / cos(angle), unit(12 / 52, "npc") / sin(angle))
  width <- head_length * cos(angle)
  height <- head_length * sin(angle)
  left <- ggchord_legend_x(first_x)
  right <- ggchord_legend_x(last_x)
  centre <- ggchord_legend_y(y)
  first <- arrow$ends != 2L
  last <- arrow$ends != 1L
  shaft <- segmentsGrob(left + if (first) .42 * width else unit(0, "mm"), centre,
    right - if (last) .42 * width else unit(0, "mm"), centre, gp = gp)

  # Round the three corners without blunting the direction of the tip.
  triangle <- rbind(c(0, 1), c(1, 0), c(0, -1))
  progress <- seq(0, 1, length.out = 5L)
  weights <- cbind((1 - progress)^2, 2 * progress * (1 - progress), progress^2)
  outline <- do.call(rbind, lapply(seq_len(3L), function(i) {
    corner <- triangle[i, ]
    before <- .76 * corner + .24 * triangle[c(3L, 1L, 2L)[i], ]
    after <- .76 * corner + .24 * triangle[c(2L, 3L, 1L)[i], ]
    weights %*% rbind(before, corner, after)
  }))
  head <- function(end, direction) {
    polygonGrob(end + direction * (outline[, 1L] - 1) * width,
      centre + outline[, 2L] * height, gp = gpar(fill = gp$col, col = NA))
  }
  grobTree(shaft, if (first) head(left, -1), if (last) head(right, 1))
}

ggchord_legend_seq_artist <- function(part, y, scale, standalone, annotations, first_x, last_x) {
  glyph <- part$glyph
  if (inherits(glyph, "rect")) {
    gp <- ggchord_legend_pen(part, glyph$gp, .85, .9)
    height <- if (standalone) 8 else 3.6
    grob <- grid::roundrectGrob(ggchord_legend_x((first_x + last_x) / 2), ggchord_legend_y(y),
      ggchord_legend_x(last_x - first_x), unit(height / 52, "npc"), r = unit(.08, "mm") * scale, gp = gp)
    return(grob)
  }
  lines <- if (inherits(glyph, "gTree")) glyph$children else list(glyph)
  double <- length(lines) == 2L
  centres <- y + if (double) c(2, -2) else 0
  grobs <- lapply(seq_along(lines), function(i) {
    line <- lines[[i]]
    arrow <- line$arrow
    rounded <- standalone && !double && !is.null(arrow) && arrow$type == 2L &&
      is.finite(arrow$angle[1L]) && arrow$angle[1L] > 0 && arrow$angle[1L] < 90
    pen_width <- if (rounded) 3.75 else if (double) 1.8 else 2.6
    gp <- ggchord_legend_pen(part, line$gp, pen_width, .9)
    gp$lineend <- part$params$lineend %||% "round"
    if (rounded) return(ggchord_legend_rounded_seq_arrow(arrow, centres[i], gp, scale, first_x, last_x))
    if (!is.null(arrow)) {
      arrow$length <- arrow$length * scale
      angle <- arrow$angle[1L] * pi / 180
      if (length(annotations) && is.finite(angle) && angle > 0 && angle < pi / 2) {
        bounds <- do.call(rbind, annotations)
        sides <- c(min(bounds[, 1L]) - first_x, last_x - max(bounds[, 1L] + bounds[, 3L]))
        side <- min(sides[switch(arrow$ends, 1L, 2L, 1:2)])
        below <- centres[i] - max(bounds[, 2L] + bounds[, 4L])
        # Either separation is enough to keep the tip clear of the annotations.
        across <- ggchord_legend_x(max(0, side - 2)) / cos(angle)
        vertical <- unit(max(0, below - 2) / 52, "npc") / sin(angle)
        arrow$length <- grid::unit.pmin(arrow$length, grid::unit.pmax(across, vertical))
      }
    }
    segmentsGrob(ggchord_legend_x(first_x), ggchord_legend_y(centres[i]),
      ggchord_legend_x(last_x), ggchord_legend_y(centres[i]), gp = gp, arrow = arrow)
  })
  do.call(grobTree, grobs)
}

# Annotation boxes are left, top, width and height. Fit the final outlines,
# keeping the head and body proportions of non-default feature shapes.
ggchord_legend_annotation <- function(part, box, opacity, scale, standalone) {
  glyph <- part$glyph
  left <- box[1L]
  top <- box[2L]
  width <- box[3L]
  height <- box[4L]
  strand <- as.character(part$style$strand %||% "+")
  reverse <- identical(strand, "-")
  spec <- ggchord_feature_key_spec(part$style, part$params)
  if (identical(part$shape, "block")) {
    gp <- ggchord_legend_pen(part, glyph$gp, if (standalone) 1.7 else .75, .25)
    if (!part$alpha_fixed && is.null(spec$body_fill) &&
        !"fill" %in% part$params$body_style_explicit)
      gp$fill <- ggchord_legend_translucent(gp$fill, opacity)
    centre <- top + height / 2
    height <- height * diff(range(as.numeric(glyph$y))) / .52
    rect <- grid::roundrectGrob(ggchord_legend_x(left + width / 2), ggchord_legend_y(centre),
      ggchord_legend_x(width), unit(height / 52, "npc"), r = unit(.12, "mm") * scale, gp = gp)
    return(rect)
  }
  outlines <- if (inherits(glyph, "gTree")) glyph$children else list(glyph)
  polygons <- vapply(outlines, inherits, logical(1), "polygon")
  edges <- vapply(outlines, inherits, logical(1), "polyline")
  if (identical(part$shape, "arrow_arc") && !isTRUE(spec$components) &&
      strand %in% c("+", "-") && all(polygons)) {
    gp <- ggchord_legend_pen(part, outlines[[1L]]$gp, if (standalone) 2.35 else 1.8, .25)
    gp$col <- if (is.null(gp$col) || is.na(gp$col)) gp$fill else gp$col
    gp$lineend <- "round"
    x <- function(t) left + width * if (reverse) (1 - t) else t
    shoulder <- c(x(.68), top + .58 * height)
    tip <- c(x(1), top + .76 * height)
    axis <- tip - shoulder
    normal <- c(-axis[2L], axis[1L]) / sqrt(sum(axis^2))
    profile <- rbind(c(x(0), top + .83 * height), c(x(.25), top - .10 * height),
      shoulder - .48 * axis, shoulder)
    curve <- ggchord_legend_curve(profile)
    stroke <- grid::polylineGrob(ggchord_legend_x(curve[, 1L]), ggchord_legend_y(curve[, 2L]), gp = gp)
    gp <- ggchord_legend_pen(part, gp, .3, .25)
    wing <- normal * (.36 * height)
    head <- rbind(shoulder + wing, tip, shoulder - wing)
    return(grobTree(stroke, ggchord_legend_polygon(head, gp)))
  }
  if (all(polygons | edges)) {
    xs <- range(unlist(lapply(outlines, function(g) as.numeric(g$x))))
    ys <- range(unlist(lapply(outlines, function(g) as.numeric(g$y))))
    outline_width <- if (!standalone) .65 else
      if (part$shape %in% c("capped_line", "arrow_arc")) 1 else 2.15
    result <- lapply(outlines, function(g) {
      x <- left + (as.numeric(g$x) - xs[1L]) / diff(xs) * width
      y <- top + (ys[2L] - as.numeric(g$y)) / diff(ys) * height
      gp <- ggchord_legend_pen(part, g$gp, outline_width, .25)
      if (!part$alpha_fixed && !any(grepl("_fill$", names(spec))) &&
          !"fill" %in% part$params$body_style_explicit)
        gp$fill <- ggchord_legend_translucent(gp$fill, opacity)
      if (inherits(g, "polyline"))
        return(grid::polylineGrob(ggchord_legend_x(x), ggchord_legend_y(y), gp = gp))
      ggchord_legend_polygon(cbind(x, y), gp)
    })
    return(do.call(grobTree, result))
  }
  if (identical(part$shape, "lollipop") && !standalone) {
    x <- left + width / 2
    foot_y <- top + height
    tip_y <- top + .1 * height
    return(ggchord_legend_lollipop(glyph, x, foot_y, tip_y, .60 * scale))
  }
  # Lollipops retain a round head even inside a narrow annotation box.
  v <- c((left + width / 2) / 65, 1 - (top + height / 2) / 52, width / 65, height / 52)
  ggchord_legend_slot(glyph, v, scale)
}

ggchord_legend_lollipop <- function(glyph, x, foot_y, tip_y, scale) {
  stem <- glyph$children[[1L]]
  stem$x0 <- stem$x1 <- ggchord_legend_x(x)
  stem$y0 <- ggchord_legend_y(foot_y)
  stem$y1 <- ggchord_legend_y(tip_y)
  point <- glyph$children[[2L]]
  point$x <- point$y <- unit(.5, "npc")
  point <- ggchord_legend_slot(point,
    c(x / 65, 1 - tip_y / 52, 1, 1), scale)
  grobTree(stem, point)
}

ggchord_legend_site_artist <- function(part, foot, marker_y, standalone) {
  glyph <- part$glyph
  if (identical(part$params$site_key_location, "cut")) {
    return(ggchord_legend_slot(glyph,
      c((foot[1L] - 3) / 65, 1 - foot[2L] / 52, .68, .66), .82))
  }
  if (identical(part$shape, "block"))
    return(ggchord_legend_slot(glyph,
      c(foot[1L] / 65, 1 - foot[2L] / 52, .62, .65), 1))
  if (inherits(glyph, "points")) {
    return(ggchord_legend_slot(glyph,
      c(foot[1L] / 65, 1 - foot[2L] / 52, 1, 1), if (standalone) 1.15 else .88))
  }
  lollipop <- identical(part$shape, "lollipop")
  gp <- if (lollipop) glyph$children[[1L]]$gp else glyph$gp
  gp <- ggchord_legend_pen(part, gp, if (standalone) 2 else 1.25, .4)
  gp$lineend <- "round"
  if (!lollipop) {
    half <- (foot[2L] - marker_y) / 2
    return(segmentsGrob(ggchord_legend_x(foot[1L]), ggchord_legend_y(foot[2L] + half),
      ggchord_legend_x(foot[1L]), ggchord_legend_y(foot[2L] - half), gp = gp))
  }
  glyph$children[[1L]]$gp <- gp
  # Centre the complete mark in a single key. In combinations the stem
  # still ends at the original anchor and the head leaves room for its neighbours.
  offset <- if (standalone) 6 else 0
  ggchord_legend_lollipop(glyph, foot[1L], foot[2L] + offset,
    max(5.5, marker_y - 2) + offset, if (standalone) .8 else .52)
}

ggchord_legend_ribbon_artist <- function(part, ribbon) {
  upper <- ribbon$upper
  lower <- ribbon$lower
  gp <- ggchord_legend_pen(part, part$glyph$gp, .8, .18)
  if (inherits(gp$fill, "GridLinearGradient")) {
    span <- ribbon$to - ribbon$from
    axis <- if (abs(span[1L]) >= abs(span[2L])) "x" else "y"
    gp$fill$x1 <- gp$fill$x2 <- unit(.5, "npc")
    gp$fill$y1 <- gp$fill$y2 <- unit(.5, "npc")
    start <- if (axis == "x") span[1L] < 0 else span[2L] > 0
    gp$fill[[paste0(axis, "1")]] <- unit(as.numeric(start), "npc")
    gp$fill[[paste0(axis, "2")]] <- unit(as.numeric(!start), "npc")
  }
  ggchord_legend_polygon(rbind(upper, lower[rev(seq_len(nrow(lower))), ]), gp)
}

ggchord_legend_link_artist <- function(part, points, scale) {
  gp <- ggchord_legend_pen(part, part$glyph$gp, 2, .5)
  gp$lineend <- part$params$lineend %||% "round"
  gp$linejoin <- "round"
  arrow <- part$glyph$arrow
  if (!is.null(arrow)) arrow$length <- arrow$length * scale
  grid::polylineGrob(ggchord_legend_x(points[, 1L]), ggchord_legend_y(points[, 2L]), gp = gp, arrow = arrow)
}

ggchord_legend_composition <- function(parts, stagger = FALSE) {
  names(parts) <- vapply(parts, `[[`, character(1), "role")
  roles <- intersect(c("primer", "feature", "gene"), names(parts))
  n <- length(roles)
  backbone <- !is.null(parts$seq)
  site <- !is.null(parts$site)
  has_link <- !is.null(parts$link)
  has_ribbon <- !is.null(parts$ribbon)
  relations <- has_link || has_ribbon
  standalone <- length(parts) == 1L

  # Annotations share a row. In a dense key the primer has its own short row.
  # Without a backbone, leave the right edge of the preferred annotation free
  # for the Link tail. Its priority is Gene, Feature, then Primer.
  anchor <- tail(roles, 1L)
  if (n == 3L) roles <- setdiff(roles, "primer")
  top <- if (backbone) {
    if (n == 3L) 5 else if (relations || site) 11 else 14
  } else if (has_ribbon || n == 3L) 9 else if (has_link || site) 13 else 19
  boxes <- if (n == 1L) {
    left <- if (standalone) 16 else if (!backbone && (has_link || site)) 11 else 18
    setNames(list(c(left, if (standalone) 20 else top, if (standalone) 33 else 28, 11)), roles)
  } else {
    setNames(lapply(seq_along(roles), function(i)
      c(c(8, 34)[i], top + if (stagger) c(-3, 5)[i] else 0,
        if (has_link && !backbone && i == 2L) 19 else 22, 9)), roles)
  }
  if (n == 3L) boxes$primer <- c(21, top + 13, 22, 7)

  seq_y <- if (backbone) if (n) 31 else if (relations) 18 else 26
  seq_end <- if (backbone) if (site) 51 else if (standalone) 52 else 57
  seq_start <- if (backbone) if (standalone) 13 else 8
  seq_edge <- if (backbone) {
    if (inherits(parts$seq$glyph, "gTree") && length(parts$seq$glyph$children) == 2L) 2 else
      if (inherits(parts$seq$glyph, "rect")) 1.8 else 0
  }
  foot <- if (site) {
    if (backbone) c(58, seq_y) else if (n >= 2L)
      c(if (n == 3L || has_ribbon) 9 else 32.5, if (n == 3L || has_ribbon) 30 else 31) else if (n)
      c(if (has_link) 12 else 44, if (has_link) 29 else top + 5) else
        if (has_ribbon) c(12, if (has_link) 20 else 22) else if (has_link) c(19, 18) else c(32.5, 26)
  }

  ribbon <- NULL
  if (has_ribbon) {
    if (standalone) {
      from <- c(14, 19)
      to <- c(51, 35)
      width <- 14
    } else if (backbone) {
      from <- c(if (has_link && !n) 14 else if (has_link || site) 18 else 24,
        seq_y + seq_edge)
      to <- c(from[1L] + if (n) 10 else 14, if (n) 47 else 43)
      width <- if (n) 11 else 13
    } else {
      from <- if (n) if (n == 3L) c(26, 39) else c(18, 29) else
        if (site) c(17, if (has_link) 25 else 23) else c(15, 19)
      to <- if (n == 3L) c(49, 44) else if (n) c(47, 42) else c(51, 36)
      width <- if (n) 11 else 13
    }
    ribbon <- ggchord_ribbon_key_outline(from, to, width, parts$ribbon$params$tip)
  }

  link <- contact <- NULL
  if (has_link) {
    if (backbone) {
      from <- c(if (has_ribbon) 39 else 25, seq_y + seq_edge)
      to <- c(from[1L] + if (n || has_ribbon) 9 else 13, if (n) 46 else 42)
      contact <- "seq"
    } else if (n) {
      box <- boxes[[anchor]]
      from <- c(box[1L] + box[3L], box[2L] + box[4L] / 2)
      to <- c(if (n == 1L) 58 else 61, from[2L] + if (n == 1L) 13 else 16)
      contact <- anchor
    } else if (site) {
      from <- foot + if (has_ribbon) c(3, -7) else c(4, 2)
      to <- from + c(20, if (has_ribbon) -9 else 15)
      contact <- "site"
    } else if (has_ribbon) {
      from <- ribbon$upper[19L, ]
      to <- from + c(17, -11)
      contact <- "ribbon"
    } else {
      from <- c(15, 15)
      to <- c(50, 37)
    }
    link <- ggchord_legend_s_path(from, to, identical(parts$link$route, "straight"))
  }
  list(boxes = boxes, seq_y = seq_y, seq_start = seq_start, seq_end = seq_end,
    seq_edge = seq_edge, site = foot, link = link, link_contact = contact, ribbon = ribbon)
}

ggchord_legend_fits <- function(parts, composition, room) {
  # Boxes use the same aspect-preserving coordinates as their drawing
  # viewport. A positive gap keeps the ink of neighbouring glyphs distinct.
  extents <- lapply(composition$boxes, function(box) rbind(c(box[1:2], box[1:2] + box[3:4])))
  bounds <- function(points) c(apply(points, 2L, min), apply(points, 2L, max))
  spans <- function(edge, opposite = edge) {
    # Test small spans of curves, so a corner of their enclosing box does
    # not count as ink. Adjacent spans include their shared sample.
    t(vapply(seq(1L, nrow(edge) - 1L, by = 4L), function(i) {
      rows <- seq.int(i, min(i + 4L, nrow(edge)))
      bounds(rbind(edge[rows, , drop = FALSE], opposite[rows, , drop = FALSE]))
    }, numeric(4)))
  }
  y <- composition$seq_y
  if (length(y)) extents$seq <- rbind(c(composition$seq_start, y - composition$seq_edge,
    composition$seq_end, y + composition$seq_edge))
  foot <- composition$site
  if (length(foot)) {
    site <- parts[[match("site", vapply(parts, `[[`, character(1), "role"))]]
    extent <- if (site$shape == "lollipop") c(11, 0) else
      if (site$shape == "tick") c(4.5, 4.5) else c(0, 0)
    extents$site <- rbind(c(foot[1L], foot[2L] - extent[1L], foot[1L], foot[2L] + extent[2L]))
  }
  if (length(composition$link)) extents$link <- spans(composition$link)
  if (length(composition$ribbon))
    extents$ribbon <- spans(composition$ribbon$upper, composition$ribbon$lower)

  scale <- min(room / ggchord_legend_artwork_mm) / 10
  roles <- vapply(parts, `[[`, character(1), "role")
  padding <- setNames(vapply(parts, function(part) {
    width <- part$style$linewidth %||% .25
    pen <- if (is.finite(width)) width * .24 else 0
    if (part$role == "site") return(max(pen, ggchord_legend_mark_mm(part) * .28))
    if (part$role == "link") return(max(pen, ggchord_legend_mark_mm(part) * .3))
    pen
  }, numeric(1)), roles)
  ink <- lapply(names(extents), function(role)
    sweep(extents[[role]] * scale, 2L, c(-1, -1, 1, 1) * padding[[role]], "+"))
  names(ink) <- names(extents)
  if (!all(vapply(ink, function(b) all(b[, 1:2] >= 0) &&
      all(b[, 3L] <= 65 * scale & b[, 4L] <= 52 * scale), logical(1)))) return(FALSE)
  if (length(ink) < 2L) return(TRUE)
  contacts <- list(c("seq", "site"), c("seq", "ribbon"), c("link", composition$link_contact))
  # The rotated tail and band may occupy the same enclosing rectangle at
  # their corners; the templates reserve the joining edge explicitly.
  if (!length(y)) {
    if (!is.null(composition$ribbon)) contacts <- c(contacts, list(c("site", "ribbon")))
    if (length(composition$boxes) == 1L)
      contacts <- c(contacts, list(c("site", names(composition$boxes))))
  }
  pairs <- utils::combn(names(ink), 2L, simplify = FALSE)
  all(vapply(pairs, function(pair) {
    if (any(vapply(contacts, setequal, logical(1), pair))) return(TRUE)
    a <- ink[[pair[1L]]]
    b <- ink[[pair[2L]]]
    all(vapply(seq_len(nrow(a)), function(i) {
      x <- pmax(a[i, 1L], b[, 1L]) - pmin(a[i, 3L], b[, 3L])
      y <- pmax(a[i, 2L], b[, 2L]) - pmin(a[i, 4L], b[, 4L])
      all(pmax(x, y) >= .30)
    }, logical(1)))
  }, logical(1)))
}

ggchord_legend_artwork_view <- function(room, role, separated) {
  # Centre the visible mark in a standalone key. Shared artwork keeps its
  # original layout, and a separate slot fits around its single symbol.
  frame <- switch(role,
    seq = c(32.5, 26, 48, 24),
    gene = c(32.5, 25.5, 40, 20),
    feature = c(32.5, 25.5, 40, 20),
    primer = c(32.5, 25.5, 40, 20),
    site = c(32.5, 26, 22, 22),
    link = c(32.5, 26, 44, 32),
    ribbon = c(32.5, 27, 47, 35),
    c(32.5, 26, 65, 52))
  if (!separated) frame[c(1L, 3L, 4L)] <- c(32.5, 65, 52)
  ratio <- min(room / (frame[3:4] / 10))
  if (separated) ratio <- min(ratio, 1)
  extent <- ggchord_legend_artwork_mm * ratio / pmax(room, .Machine$double.eps)
  offset <- c(.5 - frame[1L] / 65, frame[2L] / 52 - .5) * extent
  # Thin strokes can vanish when the key is displayed at screen resolution.
  # Keep a legible stroke in ordinary slots and keep scaling in tight slots.
  ink <- if (separated) max(ratio, min(room) / 3.6) else ratio
  list(box = c(.5 + offset, extent), scale = min(ratio, 1.25), ink = min(ink, 1.25))
}

ggchord_contact_key <- function(parts, room, separated = FALSE, composition = NULL) {
  names(parts) <- vapply(parts, `[[`, character(1), "role")
  role <- if (length(parts) == 1L) names(parts)[1L] else ""
  standalone <- nzchar(role) && !separated
  view <- ggchord_legend_artwork_view(room, role, separated)
  if (nzchar(role)) {
    footprint <- ggchord_legend_mark_mm(parts[[1L]])
    if (footprint > 0) {
      view$ink <- min(view$ink, min(room) / (1.4 * footprint))
      view$scale <- min(view$scale, view$ink)
    }
  }
  composition <- composition %||% ggchord_legend_composition(parts)
  boxes <- composition$boxes
  if (nzchar(role) && length(boxes)) {
    shape <- parts[[role]]$shape
    if (shape == "diamond") boxes[[role]] <- c(16.5, 17.5, 32, 15)
    if (shape == "lollipop") boxes[[role]] <- c(12.5, 1, 40, 50)
    if (shape == "tick") boxes[[role]] <- c(12.5, 8, 40, 34)
  }
  foot <- composition$site
  seq <- if (!is.null(parts$seq)) {
    ggchord_legend_seq_artist(parts$seq, composition$seq_y, view$scale, standalone, boxes,
      composition$seq_start, composition$seq_end)
  }
  annotations <- lapply(names(boxes), function(role) {
    opacity <- if (role == "gene") .94 else 1
    ggchord_legend_annotation(parts[[role]], boxes[[role]], opacity, view$scale, standalone)
  })
  site <- if (length(foot)) ggchord_legend_site_artist(parts$site, foot, foot[2L] - 11, standalone)
  ribbon <- if (!is.null(composition$ribbon))
    ggchord_legend_ribbon_artist(parts$ribbon, composition$ribbon)
  link <- if (!is.null(composition$link))
    ggchord_legend_link_artist(parts$link, composition$link, view$scale)

  grobs <- c(list(ribbon, link, seq), annotations, list(site))
  glyph <- do.call(grobTree, Filter(Negate(is.null), unname(grobs)))
  ggchord_legend_slot(glyph, view$box, view$ink)
}
