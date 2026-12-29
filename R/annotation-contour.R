# Distance is measured in the output device. Each candidate owns both the
# last segment and its complete measured horizontal word or painted frame.
ggchord_contour_contact <- function(a, b, padding = .60, clearance = .16) {
  .Call(
    c_contour_contact,
    as.double(a$bx), as.double(a$by), as.double(a$ex), as.double(a$ey),
    as.double(a$xmin), as.double(a$xmax), as.double(a$ymin), as.double(a$ymax),
    as.double(b$bx), as.double(b$by), as.double(b$ex), as.double(b$ey),
    as.double(b$xmin), as.double(b$xmax), as.double(b$ymin), as.double(b$ymax),
    as.double(padding), as.double(clearance)
  )
}

ggchord_contour_slots <- function(i, marks, boxes, fixed, stems, radius, stem,
    preferred = FALSE, positions = NULL) {
  m <- marks[i, ]
  u <- c(m$ux, m$uy)
  v <- c(-m$uy, m$ux)
  bend <- c(m$bx, m$by)
  prior <- c(m$ex, m$ey)
  # The first pass checks the ordered rows from the shared contour. Open
  # neighbouring slots only where their measured words or routes need room.
  if (!is.null(positions)) {
    pos <- positions
  } else if (preferred) {
    pos <- matrix(prior, nrow = 1L)
  } else {
    near <- which(sign(marks$ex) == sign(m$ex) & marks$ux * m$ux + marks$uy * m$uy >= .5)
    targets <- as.matrix(marks[near, c("ex", "ey")])
    fast_lbl <- ggchord_opt("opt_fast_label_solver", FALSE)
    mix <- seq(0, 1, length.out = if (fast_lbl) 5L else 8L)
    x <- as.vector(outer(mix, targets[, 1L] - m$bx)) + m$bx
    y <- as.vector(outer(mix, targets[, 2L] - m$by)) + m$by
    depths <- if (fast_lbl) c(4, 10, 22, 38) else c(4, 8, 15, 25, 40)
    tangent <- if (fast_lbl) c(-14, -7, -3, -1, 1, 3, 7, 14) else c(-16, -10, -6, -3, -1, 1, 3, 6, 10, 16)
    x_grid <- if (fast_lbl) c(0, -1.5, 1.5, -4, 4, -9, 9, -16, 16) else c(0, -1, 1, -3, 3, -6, 6, -12, 12, -18, 18)
    y_grid <- if (fast_lbl) c(0, -.75, .75, -2, 2, -4.5, 4.5, -9, 9) else c(0, -.5, .5, -1.25, 1.25, -2.5, 2.5, -5, 5, -10, 10)
    pos <- rbind(
      prior, as.matrix(expand.grid(x = m$ex + x_grid, y = m$ey + y_grid)), cbind(x, y),
      cbind(
        as.vector(outer(v[1L] * tangent, u[1L] * (radius + depths), "+")),
        as.vector(outer(v[2L] * tangent, u[2L] * (radius + depths), "+"))
      )
    )
    # An interior feature must first reach the rim between real neighbouring
    # marks. Aim through those open intervals before choosing the word's depth.
    if (sqrt(sum(bend^2)) < radius) {
      theta <- sort(atan2(marks$uy, marks$ux))
      gap <- theta + diff(c(theta, theta[1L] + 2 * pi)) / 2
      gap <- c(gap, atan2(u[2L], u[1L]))
      ray <- cbind(cos(gap), sin(gap))
      ray <- ray[drop(ray %*% u) > .85, , drop = FALSE]
      rim <- ray * (radius + stem)
      ray <- sweep(rim, 2L, bend)
      ray <- ray / sqrt(rowSums(ray^2))
      pos <- rbind(pos, cbind(
        as.vector(outer(depths, ray[, 1L]) + rep(rim[, 1L], each = length(depths))),
        as.vector(outer(depths, ray[, 2L]) + rep(rim[, 2L], each = length(depths)))
      ))
    }
    pos <- pos[!duplicated(as.data.frame(round(pos, 3))), , drop = FALSE]
  }
  ex <- pos[, 1L]
  ey <- pos[, 2L]
  cand <- data.frame(
    bx = m$bx, by = m$by, ex = ex, ey = ey,
    xmin = ex + m$xmin - m$ex, xmax = ex + m$xmax - m$ex, ymin = ey + m$ymin - m$ey, ymax = ey + m$ymax - m$ey
  )
  distance <- sqrt((ex - m$bx)^2 + (ey - m$by)^2)
  angle <- abs(atan2(m$ux * (ey - m$by) - m$uy * (ex - m$bx), m$ux * (ex - m$bx) + m$uy * (ey - m$by))) * 180 / pi
  word_radius <- sqrt(pmax(cand$xmin, -cand$xmax, 0)^2 + pmax(cand$ymin, -cand$ymax, 0)^2)
  allowed <- word_radius >= radius + 2 & distance >= stem + .5 & angle >= 5 & angle <= 98
  # A vertical move consumes a neighbouring row. A small horizontal shift
  # can clear an obstacle while preserving both its source and reading order.
  cand$cost <- sqrt((ex - m$ex)^2 + 3 * (ey - m$ey)^2) + .004 * distance
  # Candidates must clear fixed text, the other radial stems and all existing
  # internal leaders. The label can keep its own painted edge attachment.
  idx <- which(allowed)
  if (length(idx)) {
    c_xmin <- cand$xmin[idx]; c_xmax <- cand$xmax[idx]
    c_ymin <- cand$ymin[idx]; c_ymax <- cand$ymax[idx]
    c_ex <- ex[idx]; c_ey <- ey[idx]
    xmin <- min(c_xmin, c_ex, m$bx)
    xmax <- max(c_xmax, c_ex, m$bx)
    ymin <- min(c_ymin, c_ey, m$by)
    ymax <- max(c_ymax, c_ey, m$by)
    near <- function(a, b, c, d) a < xmax & b > xmin & c < ymax & d > ymin
    obstacles <- boxes[near(boxes$xmin, boxes$xmax, boxes$ymin, boxes$ymax), , drop = FALSE]
    n_obs <- nrow(obstacles)
    if (n_obs) {
      ox1 <- obstacles$xmin - .2; ox2 <- obstacles$xmax + .2
      oy1 <- obstacles$ymin - .2; oy2 <- obstacles$ymax + .2
      keep <- rep(TRUE, length(idx))
      for (j in seq_len(n_obs)) {
        keep <- keep & !(c_xmin < ox2[j] & c_xmax > ox1[j] & c_ymin < oy2[j] & c_ymax > oy1[j])
        if (!any(keep)) break
      }
      if (!all(keep)) {
        idx <- idx[keep]
        c_xmin <- c_xmin[keep]; c_xmax <- c_xmax[keep]
        c_ymin <- c_ymin[keep]; c_ymax <- c_ymax[keep]
        c_ex <- c_ex[keep]; c_ey <- c_ey[keep]
      }
    }
    if (length(idx)) {
      # For collisions of a moving rectangle against fixed objects use the
      # same open-interior clipping as the ordered perimeter layout.
      rect_tx <- (c_xmin + c_xmax) / 2
      rect_ty <- (c_ymin + c_ymax) / 2
      rect_w <- c_xmax - c_xmin
      rect_h <- c_ymax - c_ymin
      hit_self <- .Call(c_perimeter_line_hits_box,
        as.double(m$bx), as.double(m$by), as.double(c_ex - m$bx), as.double(c_ey - m$by),
        rect_tx, rect_ty, rect_w, rect_h)
      if (any(hit_self)) {
        keep <- !hit_self
        idx <- idx[keep]
        rect_tx <- rect_tx[keep]; rect_ty <- rect_ty[keep]
        rect_w <- rect_w[keep]; rect_h <- rect_h[keep]
      }
    }
    if (length(idx)) {
      crop <- function(lines) {
        if (!nrow(lines)) return(lines)
        lines[near(
          pmin(lines$x1, lines$x2), pmax(lines$x1, lines$x2),
          pmin(lines$y1, lines$y2), pmax(lines$y1, lines$y2)
        ), , drop = FALSE]
      }
      lines <- crop(rbind(fixed, stems))
      n_lin <- nrow(lines)
      if (n_lin) {
        lx1 <- as.double(lines$x1); ly1 <- as.double(lines$y1)
        ldx <- as.double(lines$x2 - lines$x1); ldy <- as.double(lines$y2 - lines$y1)
        for (j in seq_len(n_lin)) {
          hit_l <- .Call(c_perimeter_line_hits_box,
            lx1[j], ly1[j], ldx[j], ldy[j],
            rect_tx, rect_ty, rect_w, rect_h)
          if (any(hit_l)) {
            keep <- !hit_l
            idx <- idx[keep]
            if (!length(idx)) break
            rect_tx <- rect_tx[keep]; rect_ty <- rect_ty[keep]
            rect_w <- rect_w[keep]; rect_h <- rect_h[keep]
          }
        }
      }
      if (length(idx)) {
        barriers <- crop(rbind(fixed, stems[-i, , drop = FALSE]))
        blocked_rt <- ggchord_route_targets_blocked(bend, pos[idx, , drop = FALSE], obstacles, barriers)
        if (any(blocked_rt)) idx <- idx[!blocked_rt]
      }
    }
  }
  allowed <- logical(nrow(cand))
  if (length(idx)) allowed[idx] <- TRUE
  bounded <- abs(ex) <= max(abs(marks$ex)) + 3 & abs(ey) <= max(abs(marks$ey)) + 3
  if (any(allowed & bounded)) allowed <- allowed & bounded
  if (!any(allowed)) {
    # Keep a readable radial leader even if every ordinary slot is blocked.
    cand$cost <- cand$cost + 10000
    return(cand[1L, , drop = FALSE])
  }
  cand[allowed, , drop = FALSE]
}

ggchord_pack_contour_words <- function(options, marks, compact = FALSE) {
  n <- length(options)
  if (!n) return(data.frame())
  counts <- vapply(options, nrow, integer(1L))
  offsets <- c(0L, cumsum(counts))
  total <- offsets[n + 1L]
  bx <- numeric(total); by <- numeric(total)
  ex <- numeric(total); ey <- numeric(total)
  xmin <- numeric(total); xmax <- numeric(total)
  ymin <- numeric(total); ymax <- numeric(total)
  cost <- numeric(total)
  for (i in seq_len(n)) {
    cnt <- counts[i]
    if (!cnt) next
    idx <- (offsets[i] + 1L):offsets[i + 1L]
    d <- options[[i]]
    bx[idx] <- d$bx; by[idx] <- d$by
    ex[idx] <- d$ex; ey[idx] <- d$ey
    xmin[idx] <- d$xmin; xmax[idx] <- d$xmax
    ymin[idx] <- d$ymin; ymax[idx] <- d$ymax
    cost[idx] <- d$cost
  }
  chosen <- .Call(
    c_pack_contour_words,
    as.integer(offsets),
    as.double(bx), as.double(by), as.double(ex), as.double(ey),
    as.double(xmin), as.double(xmax), as.double(ymin), as.double(ymax),
    as.double(cost),
    as.double(marks$ex), as.double(marks$ey),
    as.double(marks$ux), as.double(marks$uy),
    isTRUE(compact)
  )
  sel <- offsets[seq_len(n)] + chosen
  list2DF(list(
    bx = bx[sel], by = by[sel], ex = ex[sel], ey = ey[sel],
    xmin = xmin[sel], xmax = xmax[sel], ymin = ymin[sel], ymax = ymax[sel],
    cost = cost[sel]
  ))
}

ggchord_space_contour_leaders <- function(registry, layout) {
  renderers <- unlist(lapply(names(registry), function(owner) {
    d <- registry[[owner]]$domain_label
    at <- which(d$.component %in% "text" & d$.contour_elbow %in% TRUE)
    if (length(at)) setNames(d$.label_renderer[at], paste(owner, d$source_row[at], sep = "/"))
  }), use.names = TRUE)
  members <- unique(names(renderers))
  if (!length(members)) {
    return(registry)
  }
  metric <- ggchord_annotation_metric(layout)
  paths <- ggchord_annotation_leader_segments(registry)
  key <- paste(paths$owner, paths$source, sep = "/")
  contour <- which(paths$component == "domain_label" & key %in% members)
  rows <- split(contour, factor(key[contour], levels = members))
  rows <- rows[lengths(rows) %in% c(1L, 2L)]
  if (!length(rows)) {
    return(registry)
  }
  rows <- lapply(rows, function(i) {
    if (length(i) == 2L && paths$x2[i[2L]] == paths$x1[i[1L]] && paths$y2[i[2L]] == paths$y1[i[1L]]) rev(i) else i
  })
  first <- vapply(rows, `[[`, integer(1), 1L)
  last <- vapply(rows, function(i) i[length(i)], integer(1))
  x <- paths$x1[first] / metric[1L]
  y <- paths$y1[first] / metric[2L]
  r <- sqrt(x^2 + y^2)
  valid <- is.finite(r) & r > 1e-8
  rows <- rows[valid]
  first <- first[valid]
  last <- last[valid]
  x <- x[valid]
  y <- y[valid]
  r <- r[valid]
  if (!length(rows)) {
    return(registry)
  }
  stem <- 2.5
  marks <- data.frame(
    ux = x / r, uy = y / r, bx = x + stem * x / r, by = y + stem * y / r,
    ex = paths$x2[last] / metric[1L], ey = paths$y2[last] / metric[2L]
  )
  boxes <- ggchord_annotation_text_obstacles(registry, layout, scale = metric * 25.4, painted = TRUE, clear_axis = TRUE)
  fields <- c("xmin", "xmax", "ymin", "ymax")
  boxes[fields] <- boxes[fields] * 25.4
  box_key <- paste(boxes$owner, boxes$source_row, sep = "/")
  own <- match(names(rows), box_key)
  measured <- !is.na(own)
  if (!any(measured)) return(registry)
  if (!all(measured)) {
    rows <- rows[measured]
    first <- first[measured]
    last <- last[measured]
    x <- x[measured]
    y <- y[measured]
    marks <- marks[measured, , drop = FALSE]
    own <- own[measured]
  }
  marks[fields] <- boxes[own, fields]
  # Wrapped labels can contribute several boxes for a single word block.
  for (key in intersect(unique(box_key[duplicated(box_key)]), names(rows))) {
    k <- match(key, names(rows))
    b <- boxes[box_key == key, ]
    marks[k, fields] <- c(min(b$xmin), max(b$xmax), min(b$ymin), max(b$ymax))
  }
  fixed_boxes <- boxes[!box_key %in% names(rows), fields, drop = FALSE]
  fixed <- paths[setdiff(seq_len(nrow(paths)), c(first, last)), c("x1", "y1", "x2", "y2")]
  for (owner in registry) {
    d <- owner$domain_label
    at <- which(d$.component %in% "repeat_bracket")
    if (length(at)) fixed <- rbind(fixed, data.frame(x1 = d$x[at], y1 = d$y[at], x2 = d$xend[at], y2 = d$yend[at]))
  }
  fixed$x1 <- fixed$x1 / metric[1L]
  fixed$x2 <- fixed$x2 / metric[1L]
  fixed$y1 <- fixed$y1 / metric[2L]
  fixed$y2 <- fixed$y2 / metric[2L]
  stems <- data.frame(x1 = x, y1 = y, x2 = marks$bx, y2 = marks$by)
  radius <- max(layout$backbone_bounds$outer / metric[1L])
  slots <- function(preferred) lapply(seq_along(rows), ggchord_contour_slots,
    marks = marks, boxes = fixed_boxes, fixed = fixed, stems = stems,
    radius = radius, stem = stem, preferred = preferred)
  result <- do.call(rbind, slots(TRUE))
  blocked <- any(result$cost >= 10000) || any(vapply(seq_len(nrow(result)), function(i) {
    j <- seq_len(i - 1L)
    length(j) > 0L && any(ggchord_contour_contact(result[i, , drop = FALSE], result[j, , drop = FALSE]) > 0)
  }, logical(1)))
  if (blocked) {
    options <- slots(FALSE)
    result <- ggchord_pack_contour_words(options, marks)
  }
  pair_slots <- function(i, placed, positions = NULL) {
    # The word can now be several rows from its first proposal. Open its
    # local candidates around the positions actually occupied by the group.
    local_marks <- marks
    edges <- c("ex", "ey", fields)
    local_marks[edges] <- placed[edges]
    ggchord_contour_slots(i, local_marks, fixed_boxes, fixed, stems, radius, stem, positions = positions)
  }
  result <- ggchord_refine_contour_rows(result, if (blocked) options else slots(FALSE),
    marks, radius, pair_slots)
  valid_slots <- function(i, positions) ggchord_contour_slots(i, marks,
    fixed_boxes, fixed, stems, radius, stem, positions = positions)
  if (blocked) result <- ggchord_clear_contour_exits(result, marks, options, valid_slots)
  ordered_slots <- function(i, positions = NULL) pair_slots(i, result, positions)
  result <- ggchord_order_contour_runs(result, marks, ordered_slots)
  tails <- data.frame(x1 = marks$bx, y1 = marks$by, x2 = result$ex, y2 = result$ey)
  tails <- ggchord_contour_text_ends(tails, result, marks, fixed_boxes, fixed, stems,
    framed = renderers[names(rows)] %in% "box")
  actual_route <- rbind(stems, tails, fixed)
  route_id <- c(rep(seq_len(nrow(marks)), 2L), rep(0L, nrow(fixed)))
  for (owner in unique(paths$owner[first])) {
    geom <- registry[[owner]]$domain_label
    for (i in which(paths$owner[first] == owner)) {
      source <- paths$source[first[i]]
      at <- which(geom$.component == "leader" & geom$source_row == source)
      text <- which(geom$.component == "text" & geom$source_row == source)
      if (length(at) != 2L || length(text) != 1L) next
      if (geom$x[at[1L]] != paths$x1[first[i]] || geom$y[at[1L]] != paths$y1[first[i]]) at <- rev(at)
      dx <- result$ex[i] - marks$ex[i]
      dy <- result$ey[i] - marks$ey[i]
      geom$xend[at[1L]] <- geom$x[at[2L]] <- marks$bx[i] * metric[1L]
      geom$yend[at[1L]] <- geom$y[at[2L]] <- marks$by[i] * metric[2L]
      geom$xend[at[2L]] <- tails$x2[i] * metric[1L]
      geom$yend[at[2L]] <- tails$y2[i] * metric[2L]
      for (pair in list(c("x0", "x"), c("y0", "y"), c("x1", "xend"), c("y1", "yend"))) {
        if (pair[1L] %in% names(geom)) geom[[pair[1L]]][at] <- geom[[pair[2L]]][at]
      }
      geom$x[text] <- geom$x[text] + dx * metric[1L]
      geom$y[text] <- geom$y[text] + dy * metric[2L]
      for (field in c("bbox_xmin", "bbox_xmax")) geom[[field]][text] <- geom[[field]][text] + dx * metric[1L]
      for (field in c("bbox_ymin", "bbox_ymax")) geom[[field]][text] <- geom[[field]][text] + dy * metric[2L]
      box <- geom$.label_boxes[[text]]
      for (field in c("x", "cx", "xmin", "xmax")) box[[field]] <- box[[field]] + dx / 25.4
      for (field in c("y", "cy", "ymin", "ymax")) box[[field]] <- box[[field]] + dy / 25.4
      geom$.label_boxes[[text]] <- box
      glyphs <- geom$.label_glyphs[[text]]
      if (NROW(glyphs)) {
        glyphs$text_x <- glyphs$text_x + dx * metric[1L]
        glyphs$text_y <- glyphs$text_y + dy * metric[2L]
        geom$.label_glyphs[[text]] <- glyphs
      }
      other <- actual_route[route_id != i, , drop = FALSE]
      crossed <- function(line) any(ggchord_segments_cross(line$x1, line$y1, line$x2,
        line$y2, other$x1, other$y1, other$x2, other$y2, tol = 1e-7))
      if (!"leader_route_status" %in% names(geom)) geom$leader_route_status <- NA_character_
      geom$leader_route_status[c(at, text)] <- if (crossed(stems[i, ]) || crossed(tails[i, ]))
        "crossing_unresolved" else NA_character_
    }
    registry[[owner]]$domain_label <- geom
  }
  registry
}

# A shallow source between two close radial stems can only clear the rim
# through a narrow opening. Keep its legal turn and pack the adjacent words
# along one gently curved part of the contour. All distances here are mm.
ggchord_contour_contacts <- function(a, b) {
  near <- pmin(a$bx, a$xmin, a$ex) <= pmax(b$bx, b$xmax, b$ex) &
    pmin(b$bx, b$xmin, b$ex) <= pmax(a$bx, a$xmax, a$ex) &
    pmin(a$by, a$ymin, a$ey) <= pmax(b$by, b$ymax, b$ey) &
    pmin(b$by, b$ymin, b$ey) <= pmax(a$by, a$ymax, a$ey)
  hit <- logical(length(near))
  if (any(near)) {
    if (nrow(b) > 1L) b <- b[near, , drop = FALSE]
    hit[near] <- ggchord_contour_contact(a[near, , drop = FALSE], b, .15, .05) > 0
  }
  hit
}

ggchord_blocked_contour_words <- function(words) {
  xmin <- pmin(words$bx, words$xmin, words$ex)
  xmax <- pmax(words$bx, words$xmax, words$ex)
  rows <- order(xmin)
  active <- blocked <- integer()
  for (i in rows) {
    active <- active[xmax[active] >= xmin[i]]
    if (length(active)) {
      hit <- active[ggchord_contour_contacts(words[active, , drop = FALSE], words[i, , drop = FALSE])]
      if (length(hit)) blocked <- c(blocked, i, hit)
    }
    active <- c(active, i)
  }
  unique(blocked)
}

ggchord_clear_contour_exits <- function(placed, marks, options, slots) {
  blocked <- ggchord_blocked_contour_words(placed)
  if (!length(blocked)) return(placed)
  radius <- sqrt(marks$bx^2 + marks$by^2)
  angle <- atan2(marks$uy, marks$ux)
  for (i in blocked[order(radius[blocked])]) {
    if (!i %in% blocked) next
    side <- sign(placed$ex[i])
    pole <- sign(marks$uy[i])
    rows <- which(pole * marks$uy > 0 & side * placed$ex > 0)
    rows <- rows[order(atan2(pole * marks$uy[rows], side * marks$ux[rows]))]
    start <- match(i, rows)
    if (is.na(start)) next
    adjacent <- rows[intersect(c(start - 1L, start + 1L), seq_along(rows))]
    if (!any(radius[adjacent] > radius[i] + .2 & abs(angle[adjacent] - angle[i]) < pi / 15)) next
    # Continue past the pole only if that word belongs to the same printed
    # fan. A gap of twelve degrees separates runs, as in the reading-order pass.
    rows <- rows[start:length(rows)]
    gap <- which(abs(diff(angle[rows])) > pi / 15)
    if (length(gap)) rows <- head(rows, gap[1L])
    if (length(rows) < 2L) next
    turns <- options[[i]]
    turns <- turns[turns$cost < 10000, , drop = FALSE]
    if (!nrow(turns)) next
    nearby <- order((turns$ex - placed$ex[i])^2 + (turns$ey - placed$ey[i])^2)
    if (ggchord_opt("opt_fast_label_solver", FALSE)) {
      turns <- turns[unique(c(head(order(turns$cost), 24L), head(nearby, 8L))), , drop = FALSE]
    } else {
      turns <- turns[unique(c(head(order(turns$cost), 50L), head(nearby, 12L))), , drop = FALSE]
    }
    trial <- ggchord_local_contour_fan(placed, rows, turns, slots, radius[i], side, pole, marks)
    if (is.null(trial)) next
    placed <- trial
    blocked <- ggchord_blocked_contour_words(placed)
    if (!length(blocked)) break
  }
  placed
}

ggchord_local_contour_fan <- function(placed, rows, turns, slots, radius, side, pole, marks) {
  below <- if (pole > 0) placed$ey - placed$ymin else placed$ymax - placed$ey
  above <- if (pole > 0) placed$ymax - placed$ey else placed$ey - placed$ymin
  rules <- if (ggchord_opt("opt_fast_label_solver", FALSE)) {
    expand.grid(turn = seq_len(nrow(turns)), slope = c(0, .15, -.15, .35, -.35),
      gap = c(.25, .6, 1.1), bend = c(0, .2, -.2))
  } else {
    expand.grid(turn = seq_len(nrow(turns)), slope = c(0, .12, -.12, .25, -.25, .40, -.45),
      gap = c(.25, .5, .85, .05, 1.25), bend = c(0, .15, -.15, .4, -.4))
  }
  origin_x <- side * turns$ex[rules$turn]
  origin_y <- pole * turns$ey[rules$turn]
  y <- origin_y
  previous_x <- origin_x
  clear <- rep(TRUE, nrow(rules))
  outside <- inside <- integer(nrow(rules))
  moved <- list()
  for (j in seq_along(rows)) {
    at <- rows[j]
    previous_y <- y
    if (j > 1L) y <- pmax(pole * placed$ey[at], y + above[rows[j - 1L]] + below[at] + rules$gap)
    dy <- y - origin_y
    x <- origin_x + rules$slope * dy + rules$bend * dy^2 / radius
    if (j > 1L) x <- pmin(x, previous_x * y / pmax(previous_y, 1e-8) - .01)
    previous_x <- x
    live <- which(clear)
    if (!length(live)) break
    point <- cbind(x = side * x[live], y = pole * y[live])
    legal <- slots(at, point)
    ok_local <- as.integer(rownames(legal)[legal$cost < 10000])
    clear[] <- FALSE
    clear[live[ok_local]] <- TRUE
    live <- which(clear)
    if (!length(live)) break
    # Keep full-length moved slot tables aligned to rule index, but only
    # construct/contact-check the surviving live rows (exact same result, ~10x faster).
    word <- placed[rep(at, nrow(rules)), , drop = FALSE]
    dx <- side * x[live] - word$ex[live]
    dy_w <- pole * y[live] - word$ey[live]
    word$ex[live] <- word$ex[live] + dx
    word$xmin[live] <- word$xmin[live] + dx
    word$xmax[live] <- word$xmax[live] + dx
    word$ey[live] <- word$ey[live] + dy_w
    word$ymin[live] <- word$ymin[live] + dy_w
    word$ymax[live] <- word$ymax[live] + dy_w
    # The first j words move together. Release the old row before checking
    # its replacement against the same candidate from the preceding words.
    for (previous in moved) {
      outside[live] <- outside[live] - ggchord_contour_contacts(previous[live, , drop = FALSE], placed[at, , drop = FALSE])
      inside[live] <- inside[live] + ggchord_contour_contacts(word[live, , drop = FALSE], previous[live, , drop = FALSE])
    }
    local <- head(rows, j)
    for (other in setdiff(seq_len(nrow(placed)), local))
      outside[live] <- outside[live] + ggchord_contour_contacts(word[live, , drop = FALSE], placed[other, , drop = FALSE])
    moved[[j]] <- word
    choices <- live[inside[live] + outside[live] == 0L]
    if (!length(choices)) next
    best <- ggchord_contour_fan_choice(placed, local, moved, choices, marks)
    if (!length(best)) next
    for (h in seq_along(local)) placed[local[h], ] <- moved[[h]][best, ]
    return(placed)
  }
  NULL
}

ggchord_contour_fan_choice <- function(placed, local, moved, choices, marks) {
  angle <- atan2(marks$uy, marks$ux)
  after <- order(angle)
  before <- c(tail(after, 1L), head(after, -1L))
  arc <- (angle[after] - angle[before]) %% (2 * pi)
  near <- arc > 1e-6 & arc <= pi / 15 & (after %in% local | before %in% local)
  before <- before[near]
  after <- after[near]
  # Reject a new reversal and favour the smallest adjacent radial step.
  score <- function(a, b) {
    turn <- atan2(a$ex * b$ey - a$ey * b$ex, a$ex * b$ex + a$ey * b$ey)
    step <- sign(b$ex) * (b$ymax + b$ymin - a$ymax - a$ymin) / 2
    backwards <- (turn < -.0015) + (sign(a$ex) == sign(b$ex) & step < -.15)
    jump <- abs(sqrt(a$ex^2 + a$ey^2) - sqrt(b$ex^2 + b$ey^2))
    list(backwards = backwards, jump = jump)
  }
  prior <- score(placed[before, ], placed[after, ])
  backwards <- jump <- numeric(length(choices))
  word <- function(at) {
    j <- match(at, local)
    if (is.na(j)) placed[at, , drop = FALSE] else moved[[j]][choices, , drop = FALSE]
  }
  for (h in seq_along(before)) {
    pair <- score(word(before[h]), word(after[h]))
    backwards <- backwards + pair$backwards
    jump <- pmax(jump, pair$jump)
  }
  available <- which(backwards <= sum(prior$backwards) & jump <= max(c(0, prior$jump)) + .15)
  if (!length(available)) return(integer())
  choices[available[order(backwards[available], jump[available])[1L]]]
}
