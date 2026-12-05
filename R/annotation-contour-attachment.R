# Land at the end of a horizontal word that faces the ring. An oblique
# approach uses the near corner, while a horizontal approach uses mid-height.
# Words have a small optical gap; a painted label has a visible border.
ggchord_contour_text_ends <- function(tails, words, marks, fixed_boxes, fixed, stems, framed) {
  n <- nrow(words)
  cx <- (words$xmin + words$xmax) / 2
  cy <- (words$ymin + words$ymax) / 2
  height <- words$ymax - words$ymin
  right <- cx >= 0
  face <- ifelse(right, words$xmin, words$xmax)
  dx <- tails$x1 - face
  dy <- tails$y1 - cy
  reach <- pmax(sqrt(dx^2 + dy^2), 1e-8)
  gap <- ifelse(framed, 0, .34 * height)
  goal_x <- face + ifelse(right, -1, 1) * gap * pmax(.55, abs(dx) / reach)
  slope <- pmax(-1, pmin(1, dy / pmax(abs(dx), height / 2)))
  goal_y <- cy + slope * height / 2 + gap * dy / reach
  all_boxes <- rbind(fixed_boxes, words[names(fixed_boxes)])
  # Leave a small physical allowance around neighbours when the fitted
  # panel and the final device place a line on opposite sides of a glyph edge.
  clearance <- .04
  all_boxes$xmin <- all_boxes$xmin - clearance
  all_boxes$xmax <- all_boxes$xmax + clearance
  all_boxes$ymin <- all_boxes$ymin - clearance
  all_boxes$ymax <- all_boxes$ymax + clearance
  bearing <- atan2(marks$uy, marks$ux)
  order <- order(bearing)
  next_row <- c(order[-1L], order[1L])
  separations <- (bearing[next_row] - bearing[order]) %% (2 * pi)
  adjacent <- separations > 1e-6 & separations <= pi / 15
  before <- after <- rep(NA_integer_, n)
  before[next_row[adjacent]] <- order[adjacent]
  after[order[adjacent]] <- next_row[adjacent]
  for (i in seq_len(n)) {
    bend <- c(tails$x1[i], tails$y1[i])
    delta <- c(goal_x[i] - tails$x2[i], goal_y[i] - tails$y2[i])
    old <- c(tails$x2[i], tails$y2[i])
    # A crowded word may have a much narrower unobstructed approach.
    points <- sweep(outer(c(1, .75, .5, .25), delta), 2L, old, "+")
    lines <- rbind(fixed, stems[-i, , drop = FALSE], tails[-i, , drop = FALSE])
    obstacles <- all_boxes
    obstacles[nrow(fixed_boxes) + i, ] <- words[i, names(fixed_boxes)]
    blocked <- ggchord_route_targets_blocked(bend, points, obstacles, lines)
    tx <- points[, 1L] - bend[1L]
    ty <- points[, 2L] - bend[2L]
    turn <- abs(atan2(marks$ux[i] * ty - marks$uy[i] * tx, marks$ux[i] * tx + marks$uy[i] * ty))
    blocked <- blocked | turn < 5 * pi / 180 | turn > 98 * pi / 180 | sqrt(tx^2 + ty^2) < 3
    trial <- words[rep(i, nrow(points)), , drop = FALSE]
    trial$ex <- points[, 1L]
    trial$ey <- points[, 2L]
    if (!is.na(before[i])) blocked <- blocked | ggchord_contour_reversed(words[before[i], ], trial)
    if (!is.na(after[i])) blocked <- blocked | ggchord_contour_reversed(trial, words[after[i], ])
    ok <- which(!blocked)
    if (!length(ok)) next
    tails$x2[i] <- words$ex[i] <- points[ok[1L], 1L]
    tails$y2[i] <- words$ey[i] <- points[ok[1L], 2L]
  }
  tails
}
