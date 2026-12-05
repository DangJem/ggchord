ggchord_contour_near_run <- function(a, b) {
  # Clip a terminal to the 0.25 mm centreline tolerance of the other line.
  # The square caps bound the round-cap measurement used in the figure audit.
  dx <- a$ex - a$bx
  dy <- a$ey - a$by
  n <- pmax(1e-10, sqrt(dx^2 + dy^2))
  tx <- b$ex - b$bx
  ty <- b$ey - b$by
  m <- pmax(1e-10, sqrt(tx^2 + ty^2))
  tx <- tx / m
  ty <- ty / m
  x <- a$bx - b$bx
  y <- a$by - b$by
  limits <- function(base, change, lo, hi) {
    flat <- abs(change) < 1e-10
    change <- ifelse(flat, 1, change)
    first <- (lo - base) / change
    last <- (hi - base) / change
    list(lo = ifelse(flat, -Inf, pmin(first, last)), hi = ifelse(flat, ifelse(base >= lo & base <= hi, Inf, -Inf), pmax(first, last)))
  }
  along <- limits(x * tx + y * ty, (dx * tx + dy * ty) / n, -.25, m + .25)
  across <- limits(x * ty - y * tx, (dx * ty - dy * tx) / n, -.25, .25)
  pmax(0, pmin(n, along$hi, across$hi) - pmax(0, along$lo, across$lo))
}

# The initial assignment provides unobstructed routes. Move a word outward
# or sideways only when the candidate keeps its word and both leaders clear.
ggchord_open_contour_fan <- function(result, marks, boxes, fixed, stems, radius) {
  n <- nrow(result)
  directions <- cbind(marks$ux, marks$uy)
  cosine <- tcrossprod(directions)
  density <- rowSums(cosine >= cos(10 * pi / 180)) - 1L
  # Local angles count competing sources, independent of the drawing scale.
  wanted <- 5 + .85 * radius * pmin(1, pmax(0, (density - 2) / 10))
  gap <- function(d) sqrt(pmax(d$xmin, -d$xmax, 0)^2 + pmax(d$ymin, -d$ymax, 0)^2) - radius
  # Spreading labels in a small panel or a densely lettered device can
  # change the fitted scale and displace the interior words. Keep the
  # measured envelope in these cases and only allow safe moves inside it.
  canvas <- min(ggchord_render_dimensions())
  expand <- max(density) >= 8L && is.finite(canvas) &&
    sum(marks$xmax - marks$xmin) < 4.5 * canvas
  pinned <- integer()
  envelope <- c(min(result$xmin), max(result$xmax), min(result$ymin), max(result$ymax))
  if (!expand) {
    wanted <- gap(result)
    pinned <- unique(c(which.min(result$xmin), which.max(result$xmax),
      which.min(result$ymin), which.max(result$ymax)))
  }
  near_run <- function(a, b) pmax(ggchord_contour_near_run(a, b), ggchord_contour_near_run(b, a))
  # If a pair of terminal strokes stays together for more than two full
  # stems, allow words to change depth as well as move sideways, within the
  # same envelope. This can free neighbouring rows in a crowded fan.
  deep_contact <- !expand && n > 1L && any(vapply(seq_len(n - 1L), function(i)
    any(near_run(result[i, , drop = FALSE], result[(i + 1L):n, , drop = FALSE]) > 5),
    logical(1)))
  for (pass in 1:2) {
    moved <- FALSE
    for (i in setdiff(order(-density), pinned)) {
      current <- result[i, , drop = FALSE]
      others <- result[-i, , drop = FALSE]
      if (!nrow(others)) next
      # Closely aligned terminal strokes can look like one line even when
      # their centre lines never intersect. Keep both source positions fixed.
      trouble <- any(near_run(current, others) > .45)
      if (!trouble && wanted[i] - gap(current) < 2) next
      ray <- c(current$ex - current$bx, current$ey - current$by)
      len <- sqrt(sum(ray^2))
      if (len < 1e-6) next
      ray <- ray / len
      steps <- if (wanted[i] - gap(current) > 1) seq(0, 1.1 * radius, by = 3) else
        if (deep_contact && trouble) c(0, -2, 2, -4, 4, -7, 7) else 0
      perp <- if (trouble) c(0, -2, 2, -5, 5, -9, 9, -15, 15) else 0
      # Candidate zero always preserves the current feasible assignment.
      step <- expand.grid(depth = steps, side = perp)
      d <- current[rep(1L, nrow(step)), , drop = FALSE]
      dx <- ray[1L] * step$depth - ray[2L] * step$side
      dy <- ray[2L] * step$depth + ray[1L] * step$side
      for (key in c("ex", "xmin", "xmax")) d[[key]] <- d[[key]] + dx
      for (key in c("ey", "ymin", "ymax")) d[[key]] <- d[[key]] + dy
      shift <- sqrt(dx^2 + dy^2)
      tail_x <- d$ex - d$bx
      tail_y <- d$ey - d$by
      angle <- abs(atan2(marks$ux[i] * tail_y - marks$uy[i] * tail_x, marks$ux[i] * tail_x + marks$uy[i] * tail_y)) * 180 / pi
      allowed <- gap(d) >= 2 & gap(d) <= max(wanted[i] + 3, gap(current) + 3) & angle >= 5 & angle <= 98 & sqrt(tail_x^2 + tail_y^2) >= 3
      if (!expand)
        allowed <- allowed & d$xmin >= envelope[1] + .5 & d$xmax <= envelope[2] - .5 &
          d$ymin >= envelope[3] + .5 & d$ymax <= envelope[4] - .5
      keep <- allowed | shift == 0
      shift <- shift[keep]
      d <- d[keep, , drop = FALSE]
      if (nrow(d) < 2L) next
      rect <- data.frame(target_x = (d$xmin + d$xmax) / 2, target_y = (d$ymin + d$ymax) / 2, w = d$xmax - d$xmin, h = d$ymax - d$ymin)
      rect$w <- rect$w + .05
      rect$h <- rect$h + .05
      xmin <- min(d$bx, d$xmin)
      xmax <- max(d$bx, d$xmax)
      ymin <- min(d$by, d$ymin)
      ymax <- max(d$by, d$ymax)
      near <- function(x1, x2, y1, y2) pmin(x1, x2) <= xmax + .7 & pmax(x1, x2) >= xmin - .7 & pmin(y1, y2) <= ymax + .7 & pmax(y1, y2) >= ymin - .7
      b <- boxes[near(boxes$xmin, boxes$xmax, boxes$ymin, boxes$ymax), , drop = FALSE]
      lines <- rbind(fixed, stems[-i, , drop = FALSE])
      lines <- lines[near(lines$x1, lines$x2, lines$y1, lines$y2), , drop = FALSE]
      other <- others[near(pmin(others$bx, others$xmin), pmax(others$bx, others$xmax), pmin(others$by, others$ymin), pmax(others$by, others$ymax)), , drop = FALSE]
      ok <- !ggchord_route_targets_blocked(c(current$bx, current$by), as.matrix(d[c("ex", "ey")]), b, lines)
      own <- rect
      own$w <- own$w - .05
      own$h <- own$h - .05
      ok <- ok & !ggchord_perimeter_line_hits_box(current$bx, current$by, d$ex - current$bx, d$ey - current$by, own)
      for (j in seq_len(nrow(b))) ok <- ok & !(d$xmin < b$xmax[j] + .25 & d$xmax > b$xmin[j] - .25 & d$ymin < b$ymax[j] + .25 & d$ymax > b$ymin[j] - .25)
      for (j in seq_len(nrow(lines))) ok <- ok & !ggchord_perimeter_line_hits_box(lines$x1[j], lines$y1[j], lines$x2[j] - lines$x1[j], lines$y2[j] - lines$y1[j], rect)
      # Prefer opening the fan, with a stronger penalty for a sustained
      # terminal contact than for an extra millimetre of label displacement.
      ink <- rep(0, nrow(d))
      for (j in seq_len(nrow(other))) {
        b <- other[j, , drop = FALSE]
        ok <- ok & ggchord_contour_contact(d, b, .30, .10) == 0
        ink <- ink + pmax(0, near_run(d, b) - .4)
      }
      cost <- 12 * ink + abs(gap(d) - wanted[i]) + .1 * shift
      ok[1L] <- TRUE
      best <- which.min(ifelse(ok, cost, Inf))
      if (best == 1L) next
      moved <- TRUE
      result[i, ] <- d[best, ]
    }
    if (!moved) break
  }
  result
}
