# Dense circular maps share measured tangent space between annotation classes.
# A crowded upper arc may use several short rows; sparse maps keep their
# nearby polar layout.

ggchord_perimeter_side <- function(x, y) {
  radius <- sqrt(x^2 + y^2)
  if (!is.finite(radius) || radius <= 1e-10) return("top")
  x <- x / radius
  y <- y / radius
  if (abs(y) >= abs(x)) return(if(y >= 0) "top" else "bottom")
  if (x < 0) "left" else "right"
}

ggchord_perimeter_tasks <- function(registry, units_per_inch) {
  tasks <- list()
  for (id in names(registry)) {
    sites <- registry[[id]]$restriction_site
    if (is.data.frame(sites) && nrow(sites)) {
      rows <- which(ggchord_outer_site_labels(sites) &
        !is.na(sites$label) & nzchar(sites$label))
      for (row in rows) {
        leaders <- which(sites$restriction_component %in% "leader" &
          sites$source_row == sites$source_row[row])
        if (!length(leaders)) next
        root <- leaders[1L]
        tasks[[length(tasks) + 1L]] <- data.frame(
          id = id, kind = "restriction", row = row,
          source = sites$source_row[row],
          root_x = sites$x[root], root_y = sites$y[root],
          text = sites$label[row], text_x = sites$x[row],
          text_y = sites$y[row], size = sites$size[row],
          angle = if (isTRUE(sites$.perimeter_callout[row])) sites$angle[row] else 0,
          hjust = .5, vjust = .5,
          family = if ("family" %in% names(sites))
            as.character(sites$family[row]) else "",
          fontface = if ("fontface" %in% names(sites)) {
            face <- sites$fontface[row]
            if (length(face) != 1L || is.na(face) ||
                (is.character(face) && !nzchar(face))) "plain" else
              if (is.numeric(face)) c("plain", "bold", "italic", "bold.italic")[
              max(1L, min(4L, as.integer(face)))] else as.character(face)
          } else "plain",
          lineheight = if ("lineheight" %in% names(sites))
            as.numeric(sites$lineheight[row]) else 1.2,
          .ggchord_composite_label = if (".ggchord_composite_label" %in% names(sites))
            isTRUE(sites$.ggchord_composite_label[row]) else FALSE,
          label_order = if ("label_order" %in% names(sites))
            as.character(sites$label_order[row]) else "enzyme_position",
          enzyme_label = if ("enzyme_label" %in% names(sites))
            as.character(sites$enzyme_label[row]) else "",
          coordinate_label = if ("coordinate_label" %in% names(sites))
            as.character(sites$coordinate_label[row]) else "",
          preserve_text = isTRUE(sites$.perimeter_callout[row]),
          enzyme_fontface = if ("enzyme_fontface" %in% names(sites))
            as.character(sites$enzyme_fontface[row]) else "plain",
          stringsAsFactors = FALSE
        )
      }
    }
    geometry <- registry[[id]]$gene_label_repel
    if (!is.data.frame(geometry) || !nrow(geometry)) next
    external <- ggchord_outer_callouts(geometry)
    rows <- which(geometry$.component %in% "text" & external &
      !is.na(geometry$label) & nzchar(geometry$label))
    for (row in rows) {
      leaders <- which(geometry$.component %in% "segment" &
        geometry$source_row == geometry$source_row[row])
      if (!length(leaders)) next
      root <- leaders[which.max(
        (geometry$x[leaders] - geometry$text_x[row])^2 +
          (geometry$y[leaders] - geometry$text_y[row])^2
      )]
      is_primer <- "annotation_class" %in% names(geometry) &&
        geometry$annotation_class[row] %in% "primer"
      label <- if (is_primer && "feature_label" %in% names(geometry) &&
          !is.na(geometry$feature_label[row]) &&
          nzchar(geometry$feature_label[row])) {
        geometry$feature_label[row]
      } else geometry$label[row]
      tasks[[length(tasks) + 1L]] <- data.frame(
        id = id, kind = if ("annotation_class" %in% names(geometry) &&
            geometry$annotation_class[row] %in% "primer") "primer" else
            "feature",
        row = row, source = geometry$source_row[row],
        root_x = geometry$x[root], root_y = geometry$y[root],
        text = label, text_x = geometry$text_x[row],
        text_y = geometry$text_y[row], size = geometry$size[row],
        angle = if (isTRUE(geometry$.perimeter_callout[row])) geometry$angle[row] else 0,
        hjust = .5, vjust = .5,
        family = if ("family" %in% names(geometry))
          as.character(geometry$family[row]) else "",
        fontface = if ("fontface" %in% names(geometry)) {
          face <- geometry$fontface[row]
          if (length(face) != 1L || is.na(face) ||
              (is.character(face) && !nzchar(face))) {
            "plain"
          } else if (is.numeric(face)) {
            c("plain", "bold", "italic", "bold.italic")[
              max(1L, min(4L, as.integer(face)))
            ]
          } else as.character(face)
        } else "plain",
        lineheight = if ("lineheight" %in% names(geometry))
          as.numeric(geometry$lineheight[row]) else 1.2,
        .ggchord_composite_label = NA, label_order = "enzyme_position",
        enzyme_label = "", coordinate_label = "", preserve_text = FALSE,
        enzyme_fontface = "plain",
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(tasks)) return(data.frame())
  tasks <- do.call(rbind, tasks)
  tasks$family[is.na(tasks$family)] <- ""
  tasks$enzyme_fontface[is.na(tasks$enzyme_fontface) |
    !nzchar(tasks$enzyme_fontface)] <- "plain"
  tasks$lineheight[!is.finite(tasks$lineheight) |
    tasks$lineheight <= 0] <- 1.2
  boxes <- ggchord_text_boxes(
    tasks, units_per_inch = units_per_inch, box_padding = .015
  )
  tasks$w <- boxes$bw
  tasks$h <- boxes$bh
  # Choose the compact origin fan only when the actual canvas can retain
  # the full side words and a readable backbone. The ratio removes layout
  # units, so this decision does not oscillate during physical refinement.
  canvas <- ggchord_render_dimensions()
  sides <- tasks$root_x >= 0
  side_width <- vapply(c(FALSE, TRUE), function(side)
    max(c(0, tasks$w[sides == side])), numeric(1L))
  reserve_mm <- 1.1 * sum(side_width) / units_per_inch * 25.4
  compact_fan <- all(is.finite(canvas)) &&
    reserve_mm + .6 * canvas[2] <= canvas[1]
  tasks$compact_fan <- compact_fan
  wrap_mm <- if (all(is.finite(canvas)))
    max(25, min(50, (canvas[1] - 70) / 2)) else 50
  wrappable <- !tasks$preserve_text
  if (!compact_fan) tasks$enzyme_label[wrappable] <- mapply(
    ggchord_wrap_physical_text, tasks$enzyme_label[wrappable],
    tasks$size[wrappable], tasks$family[wrappable], tasks$enzyme_fontface[wrappable],
    MoreArgs = list(width_mm = wrap_mm), USE.NAMES = FALSE)
  restriction <- which(tasks$kind == "restriction")
  if (length(restriction)) {
    tasks$text[restriction] <- vapply(restriction, function(i) {
      parts <- c(tasks$enzyme_label[i], tasks$coordinate_label[i])
      if (tasks$label_order[i] %in% "position_enzyme") parts <- rev(parts)
      paste(parts[nzchar(parts)], collapse = " ")
    }, character(1))
    # Measure the same fragments on the target device as rendering and routing.
    # Explicit uniform font faces retain their ordinary text-box path.
    measured <- ggchord_text_boxes(tasks[restriction, , drop = FALSE],
      units_per_inch = units_per_inch, box_padding = .015)
    tasks$w[restriction] <- measured$bw
    tasks$h[restriction] <- measured$bh
  }
  callout <- which(tasks$kind == "feature")
  if (length(callout)) {
    line_height <- tasks$size[callout] / 25.4 *
      tasks$lineheight[callout] * units_per_inch
    tasks$w[callout] <- tasks$w[callout] + .24 * line_height
    tasks$h[callout] <- tasks$h[callout] + .24 * line_height
  }
  tasks$pack_w <- tasks$w * ifelse(
    tasks$kind == "restriction", 1.16, 1.08
  ) + .012
  tasks$side <- mapply(ggchord_perimeter_side,
    tasks$root_x, tasks$root_y, USE.NAMES = FALSE)
  root_radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  root_radius[!is.finite(root_radius) | root_radius < 1e-8] <- 1
  tasks$direction_x <- tasks$root_x / root_radius
  tasks$direction_y <- tasks$root_y / root_radius
  tasks
}

ggchord_perimeter_rail_crossings <- function(tasks, rows, edge_x, edge_y) {
  n <- length(rows)
  if (n < 2L) return(0L)
  segments <- data.frame(x1 = tasks$route_x[rows], y1 = tasks$route_y[rows],
    x2 = rep(edge_x, n), y2 = edge_y)
  crossings <- 0L
  for (a in seq_len(n-1L)) {
    at <- seq.int(a+1L, n)
    at <- at[abs(segments$x1[at]-segments$x1[a]) >= 1e-8 |
      abs(segments$y1[at]-segments$y1[a]) >= 1e-8]
    if (length(at)) crossings <- crossings+sum(ggchord_route_segment_crossings(
      c(segments$x1[a], segments$y1[a]), c(segments$x2[a], segments$y2[a]),
      segments[at, , drop = FALSE]))
  }
  as.integer(crossings)
}

# Clip a segment against an axis-aligned label box. Either argument may be
# a column of placement candidates; parallel edges use the open box interior.
ggchord_perimeter_line_hits_box <- function(x, y, dx, dy, box) {
  .Call(
    c_perimeter_line_hits_box,
    as.double(x), as.double(y), as.double(dx), as.double(dy),
    as.double(box$target_x), as.double(box$target_y),
    as.double(box$w), as.double(box$h)
  )
}

ggchord_perimeter_pair_blocked <- function(a, b, gap) {
  origin <- function(route, root) {
    if (is.null(route)) return(root)
    ifelse(is.finite(route), route, root)
  }
  ax <- origin(a$route_x, a$root_x)
  ay <- origin(a$route_y, a$root_y)
  bx <- origin(b$route_x, b$root_x)
  by <- origin(b$route_y, b$root_y)
  rx <- a$edge_x - ax
  ry <- a$edge_y - ay
  sx <- b$edge_x - bx
  sy <- b$edge_y - by
  den <- rx * sy - ry * sx
  valid <- is.finite(den) & abs(den) > 1e-9
  divisor <- ifelse(valid, den, 1)
  t <- ((bx - ax) * sy - (by - ay) * sx) / divisor
  u <- ((bx - ax) * ry - (by - ay) * rx) / divisor
  cross <- valid & t > 1e-9 & t < 1 - 1e-9 & u > 1e-9 & u < 1 - 1e-9
  boxes_meet <- abs(a$target_x - b$target_x) < (a$w + b$w) / 2 + gap &
    abs(a$target_y - b$target_y) < (a$h + b$h) / 2 + gap
  boxes_meet | cross | ggchord_perimeter_line_hits_box(ax, ay, rx, ry, b) |
    ggchord_perimeter_line_hits_box(bx, by, sx, sy, a)
}

# Keep only the numeric geometry used for collision checks when a staircase
# appends its next fixed obstacle.
ggchord_perimeter_obstacles <- function(tasks, rows) {
  tasks[rows, c("root_x", "root_y", "route_x", "route_y", "edge_x", "edge_y",
    "target_x", "target_y", "w", "h"), drop = FALSE]
}

# All the trial heights share the same horizontal extent. Only obstacles
# whose leader or label box enters that extent need the exact pair test.
ggchord_perimeter_free_heights <- function(trial, gap, obstacles) {
  left <- min(trial$root_x, trial$route_x, trial$edge_x,
    trial$target_x - trial$w / 2, na.rm = TRUE)
  right <- max(trial$root_x, trial$route_x, trial$edge_x,
    trial$target_x + trial$w / 2, na.rm = TRUE)
  margin <- gap + sqrt(.Machine$double.eps) * max(1, abs(left), abs(right))
  near <- pmax(obstacles$root_x, obstacles$route_x, obstacles$edge_x,
    obstacles$target_x + obstacles$w / 2, na.rm = TRUE) >= left - margin &
    pmin(obstacles$root_x, obstacles$route_x, obstacles$edge_x,
      obstacles$target_x - obstacles$w / 2, na.rm = TRUE) <= right + margin
  fixed <- which(near)
  n <- length(trial$edge_y)
  if (!length(fixed)) return(rep(TRUE, n))
  trial$edge_y <- rep(trial$edge_y, each = length(fixed))
  trial$target_y <- rep(trial$target_y, each = length(fixed))
  other <- lapply(obstacles, `[`, rep(fixed, times = n))
  blocked <- ggchord_perimeter_pair_blocked(trial, other, gap)
  colSums(matrix(blocked, nrow = length(fixed))) == 0
}

ggchord_perimeter_first_step <- function(row, x, start_y, step, direction, gap, obstacles) {
  row$edge_x <- x
  row$target_x <- x + direction * row$w / 2
  trial <- as.list(row)
  trial$edge_y <- start_y + (0:100) * step
  trial$target_y <- trial$edge_y + row$h / 2
  free <- which(ggchord_perimeter_free_heights(trial, gap, obstacles))
  if (!length(free)) return(NULL)
  row$edge_y <- trial$edge_y[free[1L]]
  row$target_y <- trial$target_y[free[1L]]
  row
}

# Keep a dense, nearly coincident upper cluster above its own roots. Text
# extends to the left of each ordered attachment while attachment heights
# rise, leaving a clear corridor for later leaders. Centring every long name
# on a narrow fixed x grid made later leaders pass through earlier names and
# forced the whole cluster onto the right-side queue.
ggchord_perimeter_top_steps <- function(tasks, rows, side_rows,
                                           backbone_outer, gap) {
  if (length(rows) < 8L) return(NULL)
  rows <- rows[order(tasks$route_x[rows], tasks$route_y[rows])]
  spread <- diff(range(tasks$target_x[rows]))
  if (!is.finite(spread) || spread <= 1.4 * backbone_outer) return(NULL)
  x <- seq(
    max(-.68 * backbone_outer,
      min(tasks$root_x[rows]) - .22 * backbone_outer),
    min(1.35 * backbone_outer,
      max(tasks$root_x[rows]) + 1.1 * backbone_outer),
    length.out = length(rows)
  )
  base <- max(backbone_outer + .13,
    max(tasks$root_y[rows], na.rm = TRUE) + .07)
  obstacles <- ggchord_perimeter_obstacles(tasks, side_rows)
  placed <- list()
  fan_gap <- min(gap, .004)
  for (k in seq_along(rows)) {
    row <- rows[k]
    start_y <- if (length(placed)) {
      previous <- placed[[length(placed)]]
      previous$target_y + previous$h / 2 + fan_gap
    } else base
    step <- max(.009, .15 * tasks$h[row])
    found <- ggchord_perimeter_first_step(tasks[row, , drop = FALSE], x[k],
      start_y, step, -1, fan_gap, obstacles)
    if (is.null(found)) return(NULL)
    obstacles <- rbind(obstacles, found[names(obstacles)])
    placed[[k]] <- found
  }
  list(rows = rows, selected = placed)
}

# Grow two ordered arms towards a shared upper apex. Each word extends away
# from the centre, so a nearby cluster can use both halves of its fan instead
# of forcing every successive label onto one ever higher staircase.
ggchord_perimeter_top_staircase <- function(tasks, rows, side_rows,
                                           backbone_outer, gap) {
  if (length(rows) < 8L) return(NULL)
  rows <- rows[order(tasks$route_x[rows], tasks$route_y[rows])]
  if (diff(range(tasks$target_x[rows])) <=
      1.4 * backbone_outer) return(NULL)
  straddles_axis <- min(tasks$route_x[rows]) < -.025 * backbone_outer &&
    max(tasks$route_x[rows]) > .025 * backbone_outer
  preferred_split <- if (straddles_axis) floor(length(rows) / 2) else
    sum(tasks$route_x[rows] < -.025 * backbone_outer)
  splits <- unique(pmax(1L, pmin(length(rows) - 1L,
    c(preferred_split, floor(length(rows) * c(.5, .25, .75))))))
  base <- max(backbone_outer + .13,
    max(tasks$route_y[rows]) + .06)
  fan_gap <- min(gap, .004)
  side <- ggchord_perimeter_obstacles(tasks, side_rows)
  solve_split <- function(split) {
    obstacles <- side
    branches <- list(rows[seq_len(split)],
      rev(rows[seq.int(split + 1L, length(rows))]))
    placed <- list()
    selected_rows <- integer()
    for (branch in seq_along(branches)) {
      members <- branches[[branch]]
      direction <- if (branch == 1L) -1 else 1
      x <- direction * if (length(members) == 1L) {
        .08 * backbone_outer
      } else seq(.60, .08, length.out = length(members)) * backbone_outer
      previous <- NULL
      branch_base <- if (length(members) == 1L && length(placed)) {
        max(base, max(vapply(placed, function(candidate)
          candidate$target_y, numeric(1L))))
      } else base
      for (k in seq_along(members)) {
        row <- members[k]
        start_y <- if (is.null(previous)) branch_base else
          previous$target_y + previous$h / 2 + fan_gap
        step <- max(.009, .15 * tasks$h[row])
        found <- ggchord_perimeter_first_step(tasks[row, , drop = FALSE], x[k],
          start_y, step, direction, fan_gap, obstacles)
        if (is.null(found)) return(NULL)
        obstacles <- rbind(obstacles, found[names(obstacles)])
        placed[[length(placed) + 1L]] <- found
        selected_rows <- c(selected_rows, row)
        previous <- found
      }
    }
    list(rows = selected_rows, selected = placed)
  }
  # A cluster entirely to one side of the axis can still use both arms.
  # Trying only its axis split sent almost all names up one arm, and an early
  # failure discarded the balanced alternatives in favour of a tall stack.
  options <- lapply(splits, solve_split)
  if (is.null(options[[1L]])) {
    options <- c(options, list(ggchord_perimeter_top_steps(
      tasks, rows, side_rows, backbone_outer, gap)))
  }
  options <- Filter(Negate(is.null), options)
  if (!length(options)) return(NULL)
  height <- vapply(options, function(option) {
    max(vapply(option$selected, function(candidate)
      candidate$target_y + candidate$h / 2, numeric(1L)))
  }, numeric(1L))
  leader_length <- vapply(options, function(option) {
    sum(vapply(option$selected, function(candidate)
      sqrt((candidate$edge_x - candidate$route_x)^2 +
        (candidate$edge_y - candidate$route_y)^2), numeric(1L)))
  }, numeric(1L))
  options[[order(height, leader_length)[1L]]]
}

# Compress a crowded upper arc into several nearby rows. The root order is
# retained along the tangent; a bounded search assigns height only where a
# real text box or leader needs the extra room. A single horizontal row would
# need the sum of all text widths and turn a local cluster into long rays.
ggchord_perimeter_top_fan <- function(tasks, rows, side_rows,
                                     backbone_outer, gap) {
  if (length(rows) < 8L) return(NULL)
  order <- order(tasks$target_x[rows], tasks$root_x[rows])
  rows <- rows[order]
  span <- diff(range(tasks$target_x[rows]))
  side_limit <- if (length(side_rows)) {
    min(abs(tasks$edge_x[side_rows]), na.rm = TRUE) - .20
  } else Inf
  half_width <- min(.72 * backbone_outer, side_limit)
  if (!is.finite(half_width) || half_width <= .4 ||
      span <= 2.3 * half_width) return(NULL)
  n <- length(rows)
  x <- seq(-half_width, half_width, length.out = n)
  base <- max(backbone_outer + .14,
    max(tasks$root_y[rows], na.rm = TRUE) + .08)
  step <- max(.055, .18 * max(tasks$h[rows], na.rm = TRUE))
  levels <- seq_len(17L) - 1L
  level_count <- length(levels)
  fan_gap <- min(gap, .004)
  best <- NULL
  obstacles <- ggchord_perimeter_obstacles(tasks, side_rows)
  for (base_offset in c(0, step, 2 * step)) {
    candidates <- lapply(seq_len(n), function(k) {
      candidate <- as.list(tasks[rows[k], , drop = FALSE])
      candidate$target_x <- candidate$edge_x <- x[k]
      candidate$edge_y <- base + base_offset + levels * step
      candidate$target_y <- candidate$edge_y + candidate$h / 2
      candidate
    })
    allowed <- lapply(candidates, ggchord_perimeter_free_heights, gap = fan_gap,
      obstacles = obstacles)
    candidates <- lapply(candidates, lapply, rep_len, length.out = level_count)
    blocked <- vector("list", n)
    for (k in seq_len(n)) {
      blocked[[k]] <- vector("list", k - 1L)
      if (k == 1L) next
      left <- lapply(candidates[[k]], rep, times = level_count)
      for (j in seq_len(k - 1L)) {
        right <- lapply(candidates[[j]], rep, each = level_count)
        blocked[[k]][[j]] <- matrix(
          ggchord_perimeter_pair_blocked(left, right, fan_gap), nrow = level_count)
      }
    }
    selected <- matrix(integer(), nrow = 1L, ncol = 0L)
    max_y <- -Inf
    total_y <- 0
    for (k in seq_len(n)) {
      open_levels <- which(allowed[[k]])
      # Expand in the existing state-then-level order so score ties keep the
      # same winner. Each pair lookup tests all remaining candidates at once.
      states <- rep(seq_len(nrow(selected)), each = length(open_levels))
      choices <- rep(open_levels, times = nrow(selected))
      for (j in seq_len(k - 1L)) {
        free <- !blocked[[k]][[j]][cbind(choices, selected[states, j])]
        states <- states[free]
        choices <- choices[free]
        if (!length(choices)) break
      }
      if (!length(choices)) {
        selected <- NULL
        break
      }
      y <- candidates[[k]]$target_y[choices]
      next_max_y <- pmax(max_y[states], y)
      next_total_y <- total_y[states] + y
      keep <- head(order(10 * next_max_y + next_total_y / k), 180L)
      selected <- cbind(selected[states[keep], , drop = FALSE], choices[keep])
      max_y <- next_max_y[keep]
      total_y <- next_total_y[keep]
    }
    if (is.null(selected)) next
    score <- 10 * max_y[1L] + total_y[1L] / n
    if (is.null(best) || score < best$score) {
      best <- list(score = score, rows = rows,
        selected = lapply(seq_len(n), function(k) {
          lapply(candidates[[k]], `[`, selected[1L, k])
        }))
    }
  }
  best
}

# Partition the upper roots jointly. Each side is one contiguous angular run,
# with a measured top run between them; classes never compete in separate queues.
ggchord_assign_perimeter_sides <- function(tasks, canvas, units_per_inch) {
  if (!all(is.finite(canvas))) return(tasks)
  width_budget <- canvas[1]/25.4*units_per_inch*.82
  height_budget <- canvas[2]/25.4*units_per_inch*.62
  upper <- which(tasks$direction_y >= abs(tasks$direction_x))
  if(length(upper)) {
    angle <- atan2(tasks$direction_x, tasks$direction_y)
    upper <- upper[order(angle[upper])]
    m <- length(upper)
    h <- c(0,cumsum(tasks$h[upper]))
    w <- c(0,cumsum(tasks$pack_w[upper]))
    fixed_left <- sum(tasks$h[tasks$side=="left" & !seq_len(nrow(tasks)) %in% upper])
    fixed_right <- sum(tasks$h[tasks$side=="right" & !seq_len(nrow(tasks)) %in% upper])
    best <- NULL; score <- Inf
    for(i in 0:m) for(j in i:m) {
      top_width <- w[j+1L]-w[i+1L]
      if(top_width > width_budget) next
      left_height <- fixed_left+h[i+1L]
      right_height <- fixed_right+h[m+1L]-h[j+1L]
      # First fit the physical columns, then keep the split near its natural
      # meridian. Equal-height optimisation alone shifted all upper roots left.
      centre <- if(j>i) mean(angle[upper[c(i+1L,j)]]) else
        if(i==0) angle[upper[1L]] else angle[upper[i]]
      pressure <- max(left_height,right_height)/max(height_budget,1e-8)
      candidate <- 100*max(0,pressure-1) + abs(centre) +
        .03*pressure + .01*top_width/max(width_budget,1e-8)
      if(candidate < score) {score <- candidate;best <- c(i,j)}
    }
    if(!is.null(best)) {
      i <- best[1];j <- best[2]
      tasks$side[upper[seq_len(i)]] <- "left"
      tasks$side[upper[i+seq_len(j-i)]] <- "top"
      tasks$side[upper[j+seq_len(m-j)]] <- "right"
    }
  }
  # The lower queue is usually sparse. Retain a contiguous central run and
  # end2 only its measured width excess to the neighbouring lower sides.
  members <- which(tasks$side=="bottom")
  if(length(members) && sum(tasks$pack_w[members]) > width_budget) {
    order <- order(abs(atan2(tasks$direction_x[members],-tasks$direction_y[members])))
    retained <- members[order[cumsum(tasks$pack_w[members[order]]) <= width_budget]]
    excess <- setdiff(members,retained)
    tasks$side[excess] <- ifelse(tasks$direction_x[excess]<0,"left","right")
  }
  tasks
}

# Horizontal exterior text follows the circular outline. Isotonic packing moves
# only runs that lack room for the measured text height. Near the poles these
# runs open away from the circle, so each line can reach its own text edge.
ggchord_contour_regular_candidates <- function(tasks, backbone_outer, units_per_inch,
    canvas = ggchord_render_dimensions()) {
  clearance <- 1.5 / 25.4 * units_per_inch
  gap <- .25 / 25.4 * units_per_inch
  anchor_radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  shoulder <- max(backbone_outer, anchor_radius) + clearance
  # A short stem separates coincident feature and site marks. Space for the
  # words is a separate physical distance, measured to the near box corner.
  reading_gap <- max(5.5 / 25.4 * units_per_inch, 1.5 * stats::median(tasks$h))
  tasks$side <- ifelse(tasks$direction_x < 0, "left", "right")
  # Reserve a wider annulus only if names on a semicircle compete for
  # the same rows. Measure that demand at the ordinary reading distance.
  radius <- max(backbone_outer, anchor_radius) + reading_gap
  displacement <- vapply(split(seq_len(nrow(tasks)), tasks$side), function(rows) {
    rows <- rows[order(tasks$direction_y[rows])]
    preferred <- radius * tasks$direction_y[rows]
    half <- tasks$h[rows] / 2
    max(abs(ggchord_pack_ordered_axis(preferred, seq_along(rows), half, half, gap) - preferred))
  }, numeric(1))
  reading_gap <- reading_gap + min(.5 * max(displacement), 2 * reading_gap)
  radius <- max(backbone_outer, anchor_radius) + reading_gap
  # Judge crowding against physical page height, which stays fixed as the
  # circular panel is fitted. A radius-dependent switch could alternate fans.
  polar <- rep(FALSE, nrow(tasks))
  height <- canvas[2L] / 25.4 * units_per_inch
  if (length(height) && is.finite(height) && height > 0) for (pole in c(-1, 1)) {
    angle <- atan2(tasks$direction_x, pole * tasks$direction_y)
    rows <- which(abs(angle) <= pi / 4)
    rows <- rows[order(angle[rows])]
    weights <- tasks$h[rows] + gap
    occupied <- tapply(weights, tasks$side[rows], sum)
    if (!length(rows) || max(occupied) <= height * (1 - cos(pi / 4))) next
    # A contiguous split at the pole keeps genomic order on both sides. Roots
    # with exactly the same bearing stay together.
    ends <- which(!duplicated(angle[rows], fromLast = TRUE))
    splits <- c(0L, ends)
    left <- c(0, cumsum(weights)[ends])
    best <- splits[order(pmax(left, sum(weights) - left),
      abs(splits - sum(tasks$side[rows] == "left")))[1L]]
    tasks$side[rows] <- ifelse(seq_along(rows) <= best, "left", "right")
    polar[rows] <- TRUE
  }
  natural <- ifelse(tasks$direction_x < 0, "left", "right")
  if (any(polar) && length(canvas) == 2L && all(is.finite(canvas)) && all(canvas > 0)) {
    # Compare the ordinary fan on a fixed physical circle. Its diameter
    # uses two thirds of the shorter canvas side, leaving one radius for
    # exterior labels. Fitting the actual map cannot change
    # this reference size and toggle the split on successive measurements.
    regular <- tasks
    regular$side <- natural
    page <- canvas * units_per_inch / 25.4
    check <- ggchord_pack_contour_fans(regular, min(page) / 3 + reading_gap,
      min(page) / 3 + clearance, clearance, gap)
    extent <- c(diff(range(check$target_x - check$w / 2, check$target_x + check$w / 2)),
      diff(range(check$target_y - check$h / 2, check$target_y + check$h / 2)))
    if (all(extent * (1 + 2 * ggchord_adaptive_padding()) <= page)) {
      tasks$side <- natural
      polar[] <- FALSE
    }
  }
  if (length(height) == 1L && is.finite(height) && height > 0) {
    for (pole in c(-1, 1)) {
      angle <- atan2(tasks$direction_x, pole * tasks$direction_y)
      rows <- which(abs(angle) <= pi / 4)
      if (!length(rows) || any(polar[rows])) next
      rows <- rows[order(angle[rows])]
      left <- rows[angle[rows] < 0]
      right <- rows[angle[rows] >= 0]
      occupied <- c(sum(tasks$h[left] + gap), sum(tasks$h[right] + gap))
      # When one shoulder occupies over a fifth of the page and twice the
      # height of its neighbour, share just the rows nearest their common pole.
      if (min(occupied) == 0 || max(occupied) < .215 * height ||
          max(occupied) <= 2 * min(occupied)) next
      right_is_fuller <- occupied[2L] > occupied[1L]
      fuller <- if (right_is_fuller) right else rev(left)
      # H - h = 2(L + h) gives the height h to transfer. Keep coincident
      # bearings together and limit the angular reach across the pole.
      transfer_height <- (max(occupied) - 2 * min(occupied)) / 3
      cumulative <- cumsum(tasks$h[fuller] + gap)
      ends <- which(!duplicated(angle[fuller], fromLast = TRUE))
      last <- ends[which.min(abs(cumulative[ends] - transfer_height))]
      if (abs(angle[fuller[last]]) > pi / 10) next
      moved <- head(fuller, last)
      tasks$side[moved] <- if (right_is_fuller) "left" else "right"
      polar[rows] <- TRUE
    }
  }
  repeat {
    candidate <- ggchord_pack_contour_fans(tasks, radius, shoulder, clearance, gap)
    candidate <- ggchord_contour_turns(candidate, clearance, radius)
    candidate <- ggchord_contour_clear_shoulders(candidate, clearance, shoulder)
    if (!any(polar) || ggchord_contour_fans_clear(candidate, natural)) return(candidate)
    # A balanced split can end2 a source too far past its pole. Retain
    # only the nearer half of the transferred bearings, keeping ties intact.
    transferred <- which(tasks$side != natural)
    if (!length(transferred)) {
      polar[] <- FALSE
      next
    }
    for (home in split(transferred, sign(tasks$direction_y[transferred]))) {
      bearing <- abs(atan2(tasks$direction_x[home], abs(tasks$direction_y[home])))
      groups <- sort(unique(bearing))
      revert <- home[bearing %in% tail(groups, ceiling(length(groups) / 2))]
      tasks$side[revert] <- natural[revert]
    }
  }
}

# Fraction of the physical canvas needed by the complete contour and body.
# The turn pass can shift a word horizontally by at most 1.6 text heights.
ggchord_contour_capacity_score <- function(tasks, backbone_outer, page, slack = 0) {
  width <- max(backbone_outer, tasks$target_x - slack + tasks$w / 2) -
    min(-backbone_outer, tasks$target_x + slack - tasks$w / 2)
  height <- diff(range(c(-backbone_outer, backbone_outer,
    tasks$target_y - tasks$h / 2, tasks$target_y + tasks$h / 2)))
  max(c(width, height) * (1 + 2 * ggchord_adaptive_padding()) / page)
}

ggchord_contour_capacity_possible <- function(tasks, natural) {
  move <- 1.6 * tasks$h
  along <- tasks$direction_x * (tasks$target_x - tasks$root_x) +
    tasks$direction_y * (tasks$target_y - tasks$root_y) +
    abs(tasks$direction_x) * (tasks$w / 2 + move) + abs(tasks$direction_y) * tasks$h / 2
  if (any(tasks$side != natural & along < 0)) return(FALSE)
  # Large queues need no quadratic temporary table to apply this optional
  # rejection: all retained proposals still receive the exact route check.
  if (nrow(tasks) > 256L) return(TRUE)
  near <- which(upper.tri(matrix(FALSE, nrow(tasks), nrow(tasks))) &
    abs(outer(tasks$target_y, tasks$target_y, "-")) < outer(tasks$h, tasks$h, "+") / 2,
    arr.ind = TRUE)
  if (!nrow(near)) return(TRUE)
  i <- near[, 1L]; j <- near[, 2L]
  !any(abs(tasks$target_x[i] - tasks$target_x[j]) + move[i] + move[j] <
    (tasks$w[i] + tasks$w[j]) / 2)
}

# Retain the ordinary fan whenever it fits a reference body occupying 60%
# of the shorter physical canvas side (the perimeter's compact-fan reserve).
# This capacity decision depends on measured words and the canvas, rather
# than the current refinement scale or a particular sequence.
ggchord_contour_candidates <- function(tasks, backbone_outer, units_per_inch,
    canvas = ggchord_render_dimensions(), capacity_search = NULL, capacity_enabled = FALSE) {
  result <- ggchord_contour_regular_candidates(tasks, backbone_outer, units_per_inch, canvas)
  valid <- length(canvas) == 2L && all(is.finite(canvas) & canvas > 0) &&
    is.finite(backbone_outer) && backbone_outer > 0 &&
    is.finite(units_per_inch) && units_per_inch > 0 && nrow(tasks) >= 2L
  if (!valid) return(result)
  page <- canvas * units_per_inch / 25.4
  if (is.null(capacity_search)) {
    ref_radius <- .3 * min(page)
    reference <- tasks
    reference$root_x <- reference$root_x * ref_radius / backbone_outer
    reference$root_y <- reference$root_y * ref_radius / backbone_outer
    check <- ggchord_contour_regular_candidates(reference, ref_radius, units_per_inch, canvas)
    capacity_search <- ggchord_contour_capacity_score(check, ref_radius, page) > 1
  }
  adjusted <- FALSE
  score <- ggchord_contour_capacity_score(result, backbone_outer, page)
  if (capacity_enabled && isTRUE(capacity_search) && isTRUE(score > 1)) {
    result <- ggchord_contour_capacity_candidates(tasks, result, backbone_outer,
      units_per_inch, page)
    adjusted <- ggchord_contour_capacity_score(result, backbone_outer, page) < score
  }
  attr(result, "capacity_search") <- isTRUE(capacity_search)
  attr(result, "capacity_adjusted") <- adjusted
  result
}

# Evaluate distinct contiguous polar splits at the three reading radii.
# Bounds only reject proposals that cannot beat the current physical
# extent after the ordinary turn repair. Every accepted fan clears both
# leader legs and all measured word rectangles.
ggchord_contour_capacity_candidates <- function(tasks, result, backbone_outer, units, page) {
  score <- ggchord_contour_capacity_score(result, backbone_outer, page)
  clearance <- 1.5 / 25.4 * units
  gap <- .25 / 25.4 * units
  anchor_radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  shoulder <- max(backbone_outer, anchor_radius) + clearance
  reading_gap <- max(5.5 / 25.4 * units, 1.5 * stats::median(tasks$h))
  natural <- ifelse(tasks$direction_x < 0, "left", "right")
  radius <- max(backbone_outer, anchor_radius) + reading_gap
  displacement <- vapply(split(seq_len(nrow(tasks)), natural), function(rows) {
    rows <- rows[order(tasks$direction_y[rows])]
    preferred <- radius * tasks$direction_y[rows]
    half <- tasks$h[rows] / 2
    max(abs(ggchord_pack_ordered_axis(preferred, seq_along(rows), half, half, gap) - preferred))
  }, numeric(1))
  extra <- min(.5 * max(displacement), 2 * reading_gap)
  radii <- unique(radius + c(extra, .5 * extra, 0))
  best <- result
  for (pole in c(1, -1)) {
    angle <- atan2(tasks$direction_x, pole * tasks$direction_y)
    rows <- which(abs(angle) <= pi / 4)
    if (length(rows) < 2L) next
    rows <- rows[order(angle[rows])]
    splits <- c(0L, which(!duplicated(angle[rows], fromLast = TRUE)))
    proposals <- expand.grid(split = splits, radius = radii)
    bounds <- rep(Inf, nrow(proposals))
    side <- best$side
    pack <- function(i) {
      trial <- tasks
      trial$side <- side
      trial$side[rows] <- ifelse(seq_along(rows) <= proposals$split[i], "left", "right")
      ggchord_pack_contour_fans(trial, proposals$radius[i], shoulder, clearance, gap)
    }
    for (i in seq_len(nrow(proposals))) {
      packed <- pack(i)
      lower <- ggchord_contour_capacity_score(packed, backbone_outer, page, 1.6 * packed$h)
      if (is.finite(lower) && lower < score - 1e-7 &&
          ggchord_contour_capacity_possible(packed, natural)) bounds[i] <- lower
    }
    for (i in order(bounds)) {
      if (bounds[i] >= score - 1e-7) break
      trial <- ggchord_contour_turns(pack(i), clearance, proposals$radius[i])
      trial <- ggchord_contour_clear_shoulders(trial, clearance, shoulder)
      actual <- ggchord_contour_capacity_score(trial, backbone_outer, page)
      if (actual < score - 1e-7 && ggchord_contour_fans_clear(trial, natural)) {
        best <- trial
        score <- actual
      }
    }
  }
  best
}

ggchord_contour_fans_clear <- function(tasks, natural) {
  across <- tasks$side != natural
  along <- tasks$direction_x * (tasks$edge_x - tasks$root_x) +
    tasks$direction_y * (tasks$edge_y - tasks$root_y)
  if (any(across & along < 0)) return(FALSE)
  geometry <- ggchord_perimeter_obstacles(tasks, seq_len(nrow(tasks)))
  clear <- .Call(c_contour_fans_clear, geometry)
  if (!is.na(clear)) return(clear)
  # A split across a pole must clear both legs and the text on either side.
  xmin <- pmin(tasks$root_x, tasks$route_x, tasks$target_x - tasks$w / 2)
  xmax <- pmax(tasks$root_x, tasks$route_x, tasks$target_x + tasks$w / 2)
  ymin <- pmin(tasks$root_y, tasks$route_y, tasks$target_y - tasks$h / 2)
  ymax <- pmax(tasks$root_y, tasks$route_y, tasks$target_y + tasks$h / 2)
  for (i in seq_len(nrow(tasks))) {
    prior <- seq_len(i - 1L)
    near <- prior[xmin[i] < xmax[prior] & xmax[i] > xmin[prior] &
      ymin[i] < ymax[prior] & ymax[i] > ymin[prior]]
    if (!length(near)) next
    a <- geometry[i, , drop = FALSE]
    b <- geometry[near, , drop = FALSE]
    if (any(ggchord_contour_legs_blocked(a, b))) return(FALSE)
  }
  TRUE
}

ggchord_contour_legs_blocked <- function(a, b) {
  fields <- c("root_x", "root_y", "route_x", "route_y", "edge_x", "edge_y",
    "target_x", "target_y", "w", "h")
  hit <- .Call(c_contour_legs_blocked, a[fields], b[fields])
  if (!anyNA(hit)) return(hit)
  ggchord_perimeter_pair_blocked(a, b, 0) |
    ggchord_segments_cross(a$root_x, a$root_y, a$route_x, a$route_y,
      b$route_x, b$route_y, b$edge_x, b$edge_y, tol = 0) |
    ggchord_segments_cross(b$root_x, b$root_y, b$route_x, b$route_y,
      a$route_x, a$route_y, a$edge_x, a$edge_y, tol = 0) |
    ggchord_perimeter_line_hits_box(a$root_x, a$root_y, a$route_x - a$root_x, a$route_y - a$root_y, b) |
    ggchord_perimeter_line_hits_box(b$root_x, b$root_y, b$route_x - b$root_x, b$route_y - b$root_y, a)
}

ggchord_pack_contour_fans <- function(tasks, radius, shoulder, clearance, gap) {
  anchor_radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  # The attachment and its short outward stem share a bearing. Words are
  # aimed at their own part of the reading circle before adjacent rows pack.
  auto <- tasks$auto_leader %||% rep(TRUE, nrow(tasks))
  tasks$route_x <- ifelse(auto, shoulder * tasks$direction_x, tasks$root_x)
  tasks$route_y <- ifelse(auto, shoulder * tasks$direction_y, tasks$root_y)
  tasks$target_x <- tasks$target_y <- tasks$edge_x <- tasks$edge_y <- NA_real_
  for (side in unique(tasks$side)) {
    rows <- which(tasks$side == side)
    sign_x <- if (side == "right") 1 else -1
    bearing <- atan2(tasks$direction_y[rows], sign_x * tasks$direction_x[rows])
    order <- order(bearing)
    rows <- rows[order]
    bearing <- bearing[order]
    half <- tasks$h[rows] / 2
    # Each shoulder can see only the arc between its two tangents. At a
    # crowded pole let the fan extend beyond its ordinary reading circle
    # before a segment would turn inward across the backbone.
    tangent <- acos(min(1, shoulder / radius))
    low <- radius * sin(pmax(-pi / 2, pmin(pi / 2, bearing - tangent)))
    high <- radius * sin(pmax(-pi / 2, pmin(pi / 2, bearing + tangent)))
    low[bearing < 0] <- -Inf
    high[bearing >= 0] <- Inf
    pitch <- c(0, cumsum(head(half, -1L) + tail(half, -1L) + gap))
    # An annotation well inside the cut marks reaches the rim near its
    # own bearing. Reserve its radial reading direction in the ordered
    # run, including intervening text heights on either side.
    deep <- anchor_radius[rows] < max(anchor_radius) - 2 * clearance
    for (k in which(deep)) {
      deep[k] <- sum(cos(bearing - bearing[k]) >= cos(.18)) >= 5L
    }
    if (any(deep)) {
      ray_y <- radius * tasks$direction_y[rows]
      above <- deep & bearing > 0
      below <- deep & !above
      low[above] <- pmax(low[above], ray_y[above])
      high[below] <- pmin(high[below], ray_y[below])
    }
    lower <- cummax(low - pitch)
    upper <- rev(cummin(rev(high - pitch)))
    desired <- tasks$direction_y[rows] * radius +
      clearance * 1.7 * abs(tasks$direction_x[rows])^8
    packed <- ggchord_pack_ordered_axis(desired, seq_along(rows), half, half, gap)
    # Rows initially fit the reading circle. If its cap is too narrow,
    # shift the bound rows outward together, by just their missing height.
    base_lower <- min(-radius, -tail(pitch, 1L) / 2)
    base_upper <- max(radius - tail(pitch, 1L), -tail(pitch, 1L) / 2)
    offset <- pmax(base_lower, pmin(base_upper, packed - pitch))
    packed <- pitch + pmax(lower, pmin(upper, offset))
    near <- pmax(0, abs(packed) - half)
    tight <- diff(packed) <= diff(pitch) + 1e-8
    runs <- split(seq_along(rows), cumsum(c(TRUE, !tight)))
    # Lift just the contour underneath an overflowing run. Sparse rows on
    # the same side keep their own radius and leave room for other names.
    cap_shift <- numeric(length(rows))
    for (run in runs) cap_shift[run] <- max(0, near[run] - radius)
    x <- sqrt(pmax(0, radius^2 - pmax(0, near - cap_shift)^2)) + clearance
    if (any(deep)) {
      # Blend the neighbouring word edges toward the radial exits of
      # their deep annotations.
      anchors <- which(deep & abs(tasks$direction_y[rows]) > .30)
      if (length(anchors)) {
        radii <- packed[anchors] / tasks$direction_y[rows[anchors]]
        wanted_x <- radii * abs(tasks$direction_x[rows[anchors]])
        diff_x <- wanted_x - x[anchors]
        blend <- exp(-.5 * (outer(bearing, bearing[anchors], "-") / .35)^2)
        x <- pmax(clearance, x + drop(blend %*% diff_x) / pmax(1, rowSums(blend)))
      }
    }
    # A bracket or primer may originate inside the backbone. Give its
    # label enough reach after the shared shoulder to balance that exit.
    stem <- pmax(0, shoulder - anchor_radius[rows])
    vertical <- packed - tasks$route_y[rows]
    short <- auto[rows] & vertical^2 < stem^2
    x[short] <- pmax(x[short], sign_x * tasks$route_x[rows[short]] +
      sqrt(stem[short]^2 - vertical[short]^2) + clearance / 3)
    tasks$edge_x[rows] <- sign_x * x
    tasks$target_x[rows] <- sign_x * (x + tasks$w[rows] / 2)
    tasks$edge_y[rows] <- tasks$target_y[rows] <- packed
  }
  # A dense group straddling a pole shares one apex. Match its two arms
  # before placing the words, keeping measured row spacing in each arm.
  natural <- ifelse(tasks$direction_x < 0, "left", "right")
  for (pole in c(-1, 1)) {
    toward <- pole * tasks$direction_y
    transfer <- tasks$side != natural & toward > .8
    if (!any(transfer)) next
    cap <- which(toward > 0)
    groups <- split(cap, tasks$side[cap])
    if (length(groups) != 2L) next
    peaks <- vapply(groups, function(g) max(pole * tasks$target_y[g]), numeric(1))
    shorter_arm <- groups[[which.min(peaks)]]
    lift <- diff(range(peaks))
    if (lift <= gap) next
    weight <- pmin(1, pmax(0, toward[shorter_arm] / .96))
    shift_y <- pole * lift * weight^2 * (3 - 2 * weight)
    tasks$target_y[shorter_arm] <- tasks$target_y[shorter_arm] + shift_y
    tasks$edge_y[shorter_arm] <- tasks$edge_y[shorter_arm] + shift_y
  }
  ggchord_space_paired_contour_groups(tasks, radius, gap)
}

ggchord_contour_turns <- function(tasks, clearance, radius) {
  auto <- tasks$auto_leader %||% rep(TRUE, nrow(tasks))
  # Near three or nine o'clock a horizontal second leg may read as a single
  # radial line. Use a nearby point on the same text edge to make the turn
  # visible, keeping the measured word, its order and its rail in place.
  dx <- tasks$edge_x - tasks$route_x
  dy <- tasks$edge_y - tasks$route_y
  turn <- function(y) abs(atan2(tasks$direction_x * y - tasks$direction_y * dx,
    tasks$direction_x * dx + tasks$direction_y * y))
  flat <- auto & turn(dy) < pi / 8
  shift <- pmin(.34 * tasks$h, sqrt(dx^2 + dy^2) * tan(pi / 7))
  shift <- ifelse(turn(dy + shift) > turn(dy - shift), shift, -shift)
  tasks$edge_y[flat] <- tasks$edge_y[flat] + shift[flat]
  # A long fan can put a label almost directly above/below its shoulder.
  # A contact on its facing horizontal edge gives a real turn at the pole.
  # Try a longer radial stem as well, accepting only clear two-leg paths.
  shallow <- which(auto & turn(tasks$edge_y - tasks$route_y) < pi / 8)
  if (length(shallow)) {
    routes <- ggchord_perimeter_obstacles(tasks, seq_len(nrow(tasks)))
    for (i in shallow) {
      row <- routes[i, , drop = FALSE]
      ux <- tasks$direction_x[i]; uy <- tasks$direction_y[i]
      side <- sign(row$target_x - row$edge_x)
      x <- row$edge_x
      y <- row$edge_y
      vertical <- row$target_y - row$route_y
      if (abs(vertical) > row$h / 2) {
        x <- c(x, row$edge_x + side * row$w * c(.12, .24, .36, .48))
        y <- c(y, rep(row$target_y - sign(vertical) * row$h / 2, 4L))
      }
      along <- (x - row$route_x) * ux + (y - row$route_y) * uy
      across <- (y - row$route_y) * ux - (x - row$route_x) * uy
      # Limit the first leg against the direct source-to-word distance.
      # A distant polar label otherwise buys a larger angle by moving its
      # bend almost to the word, leaving only a tiny terminal hook.
      stem <- sqrt((row$route_x - row$root_x)^2 + (row$route_y - row$root_y)^2)
      limit <- pmin(stem + clearance, .28 * sqrt((x - row$root_x)^2 + (y - row$root_y)^2))
      extra <- pmax(0, pmin(along - abs(across) / tan(pi / 7), limit - stem))
      trial <- row[rep(1L, 2L * length(x)), , drop = FALSE]
      trial$edge_x <- rep(x, 2L); trial$edge_y <- rep(y, 2L)
      extra <- c(rep(0, length(x)), extra)
      trial$route_x <- row$route_x + extra * ux
      trial$route_y <- row$route_y + extra * uy
      tx <- trial$edge_x - trial$route_x; ty <- trial$edge_y - trial$route_y
      angle <- abs(atan2(ux * ty - uy * tx, ux * tx + uy * ty))
      last <- sqrt(tx^2 + ty^2)
      # Minimise total reach among legible choices. Require a visible final
      # segment; touching the facing side cannot pierce the label itself.
      reach <- extra + last
      order <- order(-pmin(angle, pi / 8), reach)
      useful <- angle > angle[1L] + 1e-8 & last >= clearance * .65 &
        reach <= last[1L] + max(clearance, .25 * last[1L])
      others <- routes[-i, , drop = FALSE]
      for (j in order[useful[order]]) {
        candidate <- trial[j, , drop = FALSE]
        if (any(ggchord_contour_legs_blocked(candidate, others)) ||
            ggchord_perimeter_line_hits_box(candidate$root_x, candidate$root_y,
              candidate$route_x - candidate$root_x, candidate$route_y - candidate$root_y, row) ||
            ggchord_perimeter_line_hits_box(candidate$route_x, candidate$route_y,
              tx[j], ty[j], row)) next
        fields <- c("route_x", "route_y", "edge_x", "edge_y")
        tasks[i, fields] <- candidate[fields]
        routes[i, fields] <- candidate[fields]
        break
      }
    }
    # At a crowded pole the text may lie directly on the ray. Slide the
    # whole word a fraction of a line before accepting a barely visible bend.
    # Horizontal movement preserves the vertical ordering of its fan.
    for (i in shallow) {
      row <- routes[i, , drop = FALSE]
      ux <- tasks$direction_x[i]; uy <- tasks$direction_y[i]
      dx <- row$edge_x - row$route_x; dy <- row$edge_y - row$route_y
      horizontal_turn <- function(x) abs(atan2(ux * dy - uy * x, ux * x + uy * dy))
      if (horizontal_turn(dx) >= pi / 18) next
      shifts <- row$h * c(.4, -.4, .8, -.8, 1.2, -1.2, 1.6, -1.6)
      trial <- row[rep(1L, length(shifts)), , drop = FALSE]
      trial$target_x <- trial$target_x + shifts
      trial$edge_x <- trial$edge_x + shifts
      near <- pmax(0, abs(trial$target_x) - row$w / 2)^2 +
        pmax(0, abs(row$target_y) - row$h / 2)^2
      angles <- horizontal_turn(dx + shifts)
      stem <- (row$route_x - row$root_x)^2 + (row$route_y - row$root_y)^2
      eligible <- which(near >= radius^2 & angles > horizontal_turn(dx) & angles < pi / 2 &
        (dx + shifts)^2 + dy^2 >= stem)
      others <- routes[-i, , drop = FALSE]
      for (j in eligible[order(-pmin(angles[eligible], pi / 18), abs(shifts[eligible]))]) {
        choice <- trial[j, , drop = FALSE]
        if (any(ggchord_contour_legs_blocked(choice, others)) ||
            ggchord_perimeter_line_hits_box(row$route_x, row$route_y,
              dx + shifts[j], dy, choice)) next
        tasks$target_x[i] <- routes$target_x[i] <- choice$target_x
        tasks$edge_x[i] <- routes$edge_x[i] <- choice$edge_x
        break
      }
    }
  }
  tasks
}

# A bend that nearly meets a different leader can look like a branching path
# at normal output size. Score both shoulders of a pair against the interiors
# of the two foreign segments. Their close genomic start points stay fixed.
ggchord_contour_clear_shoulders <- function(tasks, clearance, shoulder) {
  if (nrow(tasks) < 2L) return(tasks)
  auto <- tasks$auto_leader %||% rep(TRUE, nrow(tasks))
  geometry <- ggchord_perimeter_obstacles(tasks, seq_len(nrow(tasks)))
  tolerance <- clearance / 3
  penalty <- function(x, y, x0, y0, x1, y1) {
    dx <- x1 - x0; dy <- y1 - y0
    length <- pmax(sqrt(dx^2 + dy^2), 1e-12)
    along <- ((x - x0) * dx + (y - y0) * dy) / length
    distance <- abs((x - x0) * dy - (y - y0) * dx) / length
    ifelse(along > tolerance / 2 & along < length - tolerance / 2,
      pmax(0, 1 - distance / tolerance)^2, 0)
  }
  score <- function(a, b) {
    from <- function(a, b) pmax(
      penalty(a$route_x, a$route_y, b$root_x, b$root_y, b$route_x, b$route_y),
      penalty(a$route_x, a$route_y, b$route_x, b$route_y, b$edge_x, b$edge_y))
    from(a, b) + from(b, a)
  }
  # Pair scores depend only on the two current paths. Recompute the row
  # and column of a changed shoulder, retaining the original sum order.
  fields <- c("root_x", "root_y", "route_x", "route_y", "edge_x", "edge_y")
  n <- nrow(geometry)
  # Bound the pair table and its temporary vectors for large queues.
  pair_scores <- if (n <= 256L) matrix(score(lapply(geometry[fields], rep, each = n),
    lapply(geometry[fields], rep, times = n)), nrow = n)
  root <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  for (pass in seq_len(2L)) {
    moved <- FALSE
    for (i in which(auto)) {
      cost <- if (is.null(pair_scores)) Inf else sum(pair_scores[-i, i])
      if (cost < 1e-6) next
      row <- geometry[i, , drop = FALSE]
      others <- geometry[-i, , drop = FALSE]
      if (is.null(pair_scores)) cost <- sum(score(row, others))
      if (cost < 1e-6) next
      ux <- tasks$direction_x[i]; uy <- tasks$direction_y[i]
      depth <- sqrt((row$route_x - row$root_x)^2 + (row$route_y - row$root_y)^2)
      distances <- depth + clearance * c(-.5, .5, -1, 1, -2, 2, -4, 4)
      # Keep the bend beyond the sequence circle and leave a longer final leg.
      distances <- distances[distances >= max(clearance * .5, shoulder - root[i] - clearance * .8) &
        distances <= shoulder - root[i] + 2 * clearance]
      xx <- row$root_x + distances * ux; yy <- row$root_y + distances * uy
      dx <- row$edge_x - xx; dy <- row$edge_y - yy
      forward <- ux * dx + uy * dy
      angle <- abs(atan2(ux * dy - uy * dx, forward))
      old_angle <- abs(atan2(ux * (row$edge_y - row$route_y) - uy * (row$edge_x - row$route_x),
        ux * (row$edge_x - row$route_x) + uy * (row$edge_y - row$route_y)))
      eligible <- which(distances <= sqrt(dx^2 + dy^2) & forward >= 0 &
        angle >= min(old_angle, pi / 12))
      if (!length(eligible)) next
      trial <- row[rep(1L, length(eligible)), , drop = FALSE]
      trial$route_x <- xx[eligible]; trial$route_y <- yy[eligible]
      # The score for each trial is a sum over the same neighbour order.
      # Evaluate the complete small grid together, retaining that order.
      a <- lapply(trial[fields], rep, each = nrow(others))
      b <- lapply(others[fields], rep, times = nrow(trial))
      costs <- colSums(matrix(score(a, b), nrow = nrow(others)))
      for (j in order(costs)) {
        if (costs[j] >= cost - 1e-6) break
        choice <- trial[j, , drop = FALSE]
        if (any(ggchord_contour_legs_blocked(choice, others)) ||
            ggchord_perimeter_line_hits_box(row$root_x, row$root_y,
              choice$route_x - row$root_x, choice$route_y - row$root_y, row)) next
        geometry[i, c("route_x", "route_y")] <- choice[c("route_x", "route_y")]
        if (!is.null(pair_scores))
          pair_scores[-i, i] <- pair_scores[i, -i] <- score(choice, others)
        moved <- TRUE
        break
      }
    }
    if (!moved) break
  }
  # Several consecutive sources can block each other's individual moves.
  # Try a graduated sequence of stems in both directions for that local fan.
  bearing <- atan2(tasks$direction_y, tasks$direction_x)
  order <- order(bearing)
  gaps <- function(a, b) shoulder * sqrt((tasks$direction_x[a] - tasks$direction_x[b])^2 +
    (tasks$direction_y[a] - tasks$direction_y[b])^2)
  cut <- which.max(gaps(order, c(tail(order, -1L), order[1L])))
  order <- c(tail(order, length(order) - cut), head(order, cut))
  adjacent <- gaps(head(order, -1L), tail(order, -1L)) < clearance * 1.35 &
    head(tasks$side[order], -1L) == tail(tasks$side[order], -1L)
  for (rows in split(order, cumsum(c(TRUE, !adjacent)))) {
    if (length(rows) < 2L || !all(auto[rows])) next
    a <- rep(rows, each = nrow(tasks)); b <- rep(seq_len(nrow(tasks)), length(rows))
    distinct <- !b %in% rows | a < b
    a <- a[distinct]; b <- b[distinct]
    group_cost <- function(d) sum(score(lapply(d[fields], `[`, a), lapply(d[fields], `[`, b)))
    best <- geometry
    cost <- group_cost(best)
    if (cost < .001) next
    direct <- sqrt((geometry$edge_x[rows] - tasks$root_x[rows])^2 +
      (geometry$edge_y[rows] - tasks$root_y[rows])^2)
    ux <- tasks$direction_x[rows]; uy <- tasks$direction_y[rows]
    turn <- function(d) {
      dx <- d$edge_x[rows] - d$route_x[rows]; dy <- d$edge_y[rows] - d$route_y[rows]
      abs(atan2(ux * dy - uy * dx, ux * dx + uy * dy))
    }
    min_turn <- pmin(turn(geometry), pi / 18)
    ranks <- seq_along(rows) - 1L
    for (rank in list(ranks, rev(ranks))) for (step in tolerance * c(.6, 1, 1.6, 2.4, 3.2)) {
      # Bound staggering by physical stem length even for a long dense run.
      # Otherwise the last few stems can grow almost to their words.
      depth <- pmin(shoulder - root[rows] + pmin(step * rank - clearance / 3, 2 * clearance),
        .28 * direct)
      if (any(depth < clearance / 2)) next
      trial <- geometry
      trial$route_x[rows] <- tasks$root_x[rows] + ux * depth
      trial$route_y[rows] <- tasks$root_y[rows] + uy * depth
      angles <- turn(trial)
      if (any(angles < min_turn | angles > pi / 2)) next
      value <- group_cost(trial)
      if (value >= cost - .001) next
      if (any(ggchord_contour_legs_blocked(trial[a, ], trial[b, ]))) next
      best <- trial; cost <- value
    }
    geometry <- best
  }
  tasks$route_x <- geometry$route_x; tasks$route_y <- geometry$route_y
  tasks
}

# Shared perimeter geometry proposes one placement per logical request.
# Callers validate these proposals against their own final resource protocol.
ggchord_perimeter_candidates <- function(tasks, backbone_outer, units_per_inch,
    canvas = ggchord_render_dimensions(), allow_top_fan = TRUE, preserve_sides = FALSE) {
  root_radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  # Every annotation joins the fan from the same physical circle. Mixing
  # inner feature shoulders, backbone primers and outer restriction tips
  # inverted their order in a shared column despite correct genomic angles.
  route_radius <- max(backbone_outer + .055, root_radius, na.rm = TRUE)
  tasks$route_x <- tasks$direction_x * route_radius
  tasks$route_y <- tasks$direction_y * route_radius
  compact_fan <- isTRUE(tasks$compact_fan[1L])
  # Keep the explicitly reassigned queues during a failed upper-fan retry.
  if (preserve_sides) {
    crowded_top <- sum(tasks$side == "top" & tasks$kind == "restriction") >= 8L
  } else if (compact_fan) {
    tasks$side <- ifelse(tasks$direction_y < -.75 & abs(tasks$direction_x) < .7,
      "bottom", ifelse(tasks$direction_x > .215, "right",
        ifelse(tasks$direction_x < -.05, "left",
          ifelse(tasks$direction_y >= 0, "top", "bottom"))))
  if (allow_top_fan) {
    # A fixed side boundary can split one tightly spaced origin cluster and
    # make the side queue lift the upper fan. Group actual cuts first; feature
    # and primer roots join that angular interval without bridging cut gaps.
    angle <- atan2(tasks$direction_x, tasks$direction_y)
    upper <- which(abs(angle) < .8 & tasks$kind == "restriction")
    upper <- upper[order(angle[upper])]
    if (length(upper) >= 8L) {
      runs <- split(upper, cumsum(c(TRUE, diff(angle[upper]) >= .10)))
      runs <- Filter(function(members) length(members) >= 8L, runs)
      if (length(runs)) {
        distance <- vapply(runs, function(members)
          min(abs(angle[members])), numeric(1L))
        cluster <- runs[[which.min(distance)]]
        bounds <- range(c(0, angle[cluster]))
        members <- which(angle >= bounds[1L] - .04 &
          angle <= bounds[2L] + .04)
        old_top <- which(tasks$side == "top")
        tasks$side[old_top] <- ifelse(
          tasks$direction_x[old_top] < 0, "left", "right")
        tasks$side[members] <- "top"
      }
    }
  }
  crowded_top <- sum(tasks$side == "top" &
    tasks$kind == "restriction") >= 8L
  if (!crowded_top) {
    angle <- atan2(tasks$direction_y, tasks$direction_x)
    neighbours <- vapply(seq_along(angle), function(i) {
      sum(abs(atan2(sin(angle - angle[i]),
        cos(angle - angle[i]))) < .16)
    }, integer(1L))
    vertical <- abs(tasks$direction_y) >= abs(tasks$direction_x)
    natural_side <- ifelse(vertical,
      ifelse(tasks$direction_y >= 0, "top", "bottom"),
      ifelse(tasks$direction_x >= 0, "right", "left"))
    upper_left <- tasks$direction_x < 0 &
      tasks$direction_y > 0
    tasks$side[upper_left] <- natural_side[upper_left]
    # A compact lower-right run reads as a short side fan; packing its wide
    # labels across the whole bottom edge detached them from their roots.
    lower_right <- tasks$direction_x > .20 &
      tasks$direction_y < -.70
    if (any(neighbours[lower_right] >= 4L)) {
      tasks$side[lower_right] <- "right"
    }
    crowded_top <- sum(tasks$side == "top" &
      tasks$kind == "restriction") >= 8L
  }
  } else {
    tasks <- ggchord_assign_perimeter_sides(tasks, canvas, units_per_inch)
    allow_top_fan <- FALSE
    crowded_top <- FALSE
  }
  columns <- tasks$column_only %in% TRUE
  tasks$side[columns] <- ifelse(tasks$direction_x[columns] < 0, "left", "right")
  if (any(columns)) crowded_top <- sum(tasks$side == "top" &
    tasks$kind == "restriction") >= 8L
  top_rows <- which(tasks$side == "top")
  wide_top <- crowded_top && length(top_rows) &&
    max(tasks$w[top_rows]) > .8 * backbone_outer

  # A tangent is the axis along which physical label order is monotone.
  # Packing every annotation class together prevents primers from being
  # squeezed through an already fixed enzyme fan.
  tasks$target_x <- NA_real_
  tasks$target_y <- NA_real_
  tasks$edge_x <- NA_real_
  tasks$edge_y <- NA_real_
  # The task envelopes already include the registry's physical safety pad.
  # Adding another large row margin doubled the printed pitch in dense maps.
  gap <- max(.006, .012 * units_per_inch)
  for (side in c("right", "left")) {
    rows <- which(tasks$side == side)
    if (!length(rows)) next
    # A shared departure circle makes this physical order unambiguous for
    # feature, primer and restriction leaders alike.
    axis <- ggchord_pack_ordered_axis(
      tasks$route_y[rows],
      if (compact_fan) tasks$route_y[rows] else
        atan2(tasks$direction_x[rows],tasks$direction_y[rows]) *
          if(side=="left") 1 else -1,
      tasks$h[rows] / 2, tasks$h[rows] / 2, gap = gap
    )
    boundary <- max(backbone_outer + .12, route_radius + .07,
      max(abs(tasks$root_x[rows]), na.rm = TRUE) + .07)
    if (wide_top) boundary <- max(boundary, 1.80 * backbone_outer)
    boundary <- if (side == "right") boundary else -boundary
    if (ggchord_perimeter_rail_crossings(
        tasks, rows, boundary, axis) > 0L) {
      step <- max(.008, .04 * units_per_inch)
      shifts <- as.vector(rbind(-seq_len(60L) * step,
        seq_len(60L) * step))
      for (shift in shifts) {
        if (ggchord_perimeter_rail_crossings(
            tasks, rows, boundary, axis + shift) == 0L) {
          axis <- axis + shift
          break
        }
      }
    }
    tasks$target_x[rows] <- boundary +
      if (side == "right") tasks$w[rows] / 2 else -tasks$w[rows] / 2
    tasks$target_y[rows] <- axis
    tasks$edge_x[rows] <- boundary
    tasks$edge_y[rows] <- axis
  }
  side_rows <- which(tasks$side %in% c("right", "left"))
  for (side in c("top", "bottom")) {
    rows <- which(tasks$side == side)
    if (!length(rows)) next
    axis <- ggchord_pack_ordered_axis(
      tasks$root_x[rows], tasks$direction_x[rows],
      tasks$pack_w[rows] / 2, tasks$pack_w[rows] / 2,
      gap = gap
    )
    boundary <- max(backbone_outer + .14, route_radius + .08,
      max(abs(tasks$root_y[rows]), na.rm = TRUE) + .08)
    # A small, dense upper arc uses height only where measured text or leader
    # conflicts require it. The ordinary one-row route remains the fallback.
    if (side == "top") {
      proposed <- tasks
      proposed$target_x[rows] <- axis
      proposed$edge_x[rows] <- axis
      fan <- NULL
      if (allow_top_fan) {
        long_names <- max(tasks$w[rows]) > .8 * backbone_outer
        if (long_names) {
          fan <- ggchord_perimeter_top_staircase(
            proposed, rows, side_rows, backbone_outer, gap
          )
        }
        if (is.null(fan)) {
          fan <- ggchord_perimeter_top_fan(
            proposed, rows, side_rows, backbone_outer, gap
          )
        }
        if (is.null(fan) && !long_names) {
          fan <- ggchord_perimeter_top_staircase(
            proposed, rows, side_rows, backbone_outer, gap
          )
        }
      }
      if (!is.null(fan)) {
        for (k in seq_along(fan$rows)) {
          i <- fan$rows[k]
          candidate <- fan$selected[[k]]
          tasks$target_x[i] <- candidate$target_x
          tasks$target_y[i] <- candidate$target_y
          tasks$edge_x[i] <- candidate$edge_x
          tasks$edge_y[i] <- candidate$edge_y
        }
        next
      }
      # Very long composite enzyme names can leave no measured short-fan
      # placement. Reassign the upper-right roots to the adjacent tangent
      # queue and solve the whole perimeter again, before writing any geom.
      if (allow_top_fan && length(rows) >= 8L &&
          diff(range(axis)) > 2.3 * .72 * backbone_outer) {
        retry <- tasks
        move <- retry$side == "top" & retry$direction_x > .13
        if (any(move)) {
          retry$side[move] <- "right"
          return(ggchord_perimeter_candidates(retry, backbone_outer, units_per_inch,
            canvas, allow_top_fan = FALSE, preserve_sides = TRUE))
        }
      }
      if (length(side_rows)) {
        boundary <- max(boundary,
          max(tasks$edge_y[side_rows] + tasks$h[side_rows] / 2,
            na.rm = TRUE) + gap)
      }
    }
    local_boundary <- rep(boundary, length(rows))
    if (length(side_rows)) {
      for (k in seq_along(rows)) {
        i <- rows[k]
        x <- axis[k]
        intersects_x <- abs(x - tasks$target_x[side_rows]) <
          (tasks$w[i] + tasks$w[side_rows]) / 2 + gap
        if (any(intersects_x)) {
          occupied <- side_rows[intersects_x]
          required <- if (side == "top") {
            max(tasks$target_y[occupied] + tasks$h[occupied] / 2 + gap)
          } else {
            max(-tasks$target_y[occupied] + tasks$h[occupied] / 2 + gap)
          }
          local_boundary[k] <- max(local_boundary[k], required)
        }
      }
    }
    # Every leader ends on the circle-facing edge of this one row. Stacking
    # rows would end2 an upper-row leader through lower-row glyphs, so width
    # pressure is resolved along the tangent while retaining root order. A
    # shallow outer arch restores a circular reading rhythm: middle labels
    # sit farther from the backbone, while the outer labels terminate early.
    spread <- diff(range(axis))
    arch_height <- if (length(rows) >= 4L && spread > 1e-8) {
      min(.23, .025 * (length(rows) - 1L))
    } else 0
    centre <- mean(range(axis))
    arch <- if (arch_height > 0) {
      arch_height * (1 - pmin(1, abs(axis - centre) /
        (spread / 2))^2)
    } else rep(0, length(rows))
    boundary <- if (side == "top") local_boundary else -local_boundary
    tasks$target_x[rows] <- axis
    tasks$target_y[rows] <- boundary +
      if (side == "top") arch + tasks$h[rows] / 2 else
        -arch - tasks$h[rows] / 2
    tasks$edge_x[rows] <- axis
    tasks$edge_y[rows] <- boundary +
      if (side == "top") arch else -arch
  }

  tasks
}

ggchord_place_dense_perimeter <- function(registry, layout,
                                          tasks = NULL,
                                          allow_top_fan = TRUE) {
  units_per_inch <- layout$text_units_per_inch %||% .30
  if (is.null(tasks)) {
    tasks <- ggchord_perimeter_tasks(registry, units_per_inch)
  }
  if (!nrow(tasks)) return(registry)
  backbone_outer <- if (is.data.frame(layout$backbone_bounds) &&
      nrow(layout$backbone_bounds)) {
    max(layout$backbone_bounds$outer, na.rm = TRUE)
  } else 1
  if (!is.finite(backbone_outer)) backbone_outer <- 1
  tasks <- ggchord_perimeter_candidates(tasks, backbone_outer, units_per_inch,
    allow_top_fan = allow_top_fan)

  for (i in seq_len(nrow(tasks))) {
    task <- tasks[i, , drop = FALSE]
    id <- task$id
    row <- task$row
    if (task$kind == "restriction") {
      sites <- registry[[id]]$restriction_site
      if (!"label_text_original" %in% names(sites)) sites$label_text_original <- sites$label
      sites$enzyme_label[row] <- task$enzyme_label
      sites$label[row] <- task$text
      sites$x[row] <- task$target_x
      sites$y[row] <- task$target_y
      sites$label_attachment_x[row] <- task$edge_x
      sites$label_attachment_y[row] <- task$edge_y
      sites$label_contour_radius[row] <- sqrt(
        task$edge_x^2 + task$edge_y^2
      )
      sites$label_layout[row] <- "local_tangent"
      sites$label_connection_side[row] <- switch(task$side,
        right = "left", left = "right", top = "bottom", bottom = "top")
      sites$outer_track[row] <- 1L
      leaders <- which(sites$restriction_component %in% "leader" &
        sites$source_row == task$source)
      if (length(leaders) >= 2L) {
        direct <- ".leader_style" %in% names(sites) &&
          identical(sites$.leader_style[row], "straight")
        if (!direct && length(leaders) < 3L) {
          extra <- sites[tail(leaders, 1L), , drop = FALSE]
          sites <- rbind(sites, extra)
          leaders <- c(leaders, nrow(sites))
        }
        sites$x[leaders] <- task$edge_x
        sites$y[leaders] <- task$edge_y
        sites$x[leaders[1L]] <- task$root_x
        sites$y[leaders[1L]] <- task$root_y
        if (!direct) {
          sites$x[leaders[2L]] <- task$route_x
          sites$y[leaders[2L]] <- task$route_y
        }
      }
      registry[[id]]$restriction_site <- sites
    } else {
      geometry <- registry[[id]]$gene_label_repel
      for (nm in c("outer_annotation_region", "outer_spill_reason")) {
        if (!nm %in% names(geometry)) geometry[[nm]] <- NA_character_
      }
      for (nm in c("outer_track", "outer_slot", "dominant_outer_band",
          "leader_crossing_count")) {
        if (!nm %in% names(geometry)) geometry[[nm]] <- NA_integer_
      }
      route <- data.frame(
        x1 = task$root_x, y1 = task$root_y,
        x2 = task$edge_x, y2 = task$edge_y,
        move_endpoint = FALSE
      )
      if (sqrt((task$route_x - task$root_x)^2 +
          (task$route_y - task$root_y)^2) > 1e-8) {
        route <- data.frame(
          x1 = c(task$root_x, task$route_x),
          y1 = c(task$root_y, task$route_y),
          x2 = c(task$route_x, task$edge_x),
          y2 = c(task$route_y, task$edge_y),
          move_endpoint = c(FALSE, FALSE)
        )
      }
      candidate <- list(
        row = geometry[row, , drop = FALSE], band = 1L, slot = 0L,
        collision = FALSE, box_collision = FALSE,
        leader_collision = FALSE,
        leader_segments = route
      )
      candidate$row$text_x <- task$target_x
      candidate$row$text_y <- task$target_y
      geometry <- ggchord_shift_feature_callout(geometry, row, candidate)
      if (task$kind == "primer") {
        # The primer geom renders its name and range on one horizontal line.
        # Keep the final occupancy text consistent with that composite grob.
        geometry$label[row] <- task$text
        if ("text" %in% names(geometry)) geometry$text[row] <- task$text
      }
      # The shared queue measures a centred rectangle. Retaining the
      # natural callout's directional hjust/vjust would move the rendered
      # glyph box after the solve, creating false clearance and collisions.
      geometry$hjust[row] <- .5
      geometry$vjust[row] <- .5
      registry[[id]]$gene_label_repel <- geometry
    }
  }
  ggchord_measure_external_leader_crossings(registry)
}

# Word wrapping uses the same grid font metrics as rendering, not character count.
ggchord_wrap_physical_text <- function(text,size,family,fontface,width_mm) {
  if (is.na(text) || !nzchar(text)) return(text)
  measure <- function(value) convertWidth(grobWidth(textGrob(value,
    gp=gpar(fontsize=size*72.27/25.4,fontfamily=family,fontface=fontface))),"mm",TRUE)
  if (measure(text) <= width_mm) return(text)
  words <- strsplit(text,"[[:space:]]+")[[1]]
  lines <- character(); line <- ""
  for (word in words) {
    trial <- trimws(paste(line,word))
    if (nzchar(line) && measure(trial)>width_mm) {lines<-c(lines,line);line<-word} else line<-trial
  }
  paste(c(lines,line),collapse="\n")
}
