# Run from the repository root; this is not part of the default package tests.
if (identical(Sys.getenv("GGCHORD_FLAGSHIP_INSTALLED"), "true")) {
  library(ggchord)
} else {
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
}
ns <- asNamespace("ggchord")

# The elbow must keep the source point and every segment out of the text,
# including when the text origin is not the visual centre.
for (angle in c(0, 25)) for (hjust in c(0, .5, 1)) {
  attachment <- list(anchor_x = 0, anchor_y = 0, text_x = .12, text_y = .7)
  box <- ns$ggchord_project_text_boxes(.12, .7, 1, .28, angle, hjust, .5, 1, .03)
  route <- ns$ggchord_domain_leader_route(attachment, box, 1, elbow = TRUE)
  r <- angle * pi / 180
  stopifnot(nrow(route) > 0L, route$x0[1L] == 0, route$y0[1L] == 0,
    !any(ns$ggchord_clip_glyphs(route$x0, route$y0, route$x1, route$y1,
      box$cx, box$cy, cos(r), sin(r), box$w / 2, box$h / 2, pierced = TRUE)))
}

# Independent oracle: at each queried station, maximize each source segment
# under a round clearance disk, using the unconstrained maximum or a segment
# endpoint. This does not use the production sampling or padding helpers.
swept_height <- function(u, x, y, radius) {
  peak <- rep(-Inf, length(u))
  if (length(x) == 1L) {
    inside <- abs(u - x) <= radius
    peak[inside] <- y + sqrt(pmax(0, (radius - abs(u[inside] - x)) *
      (radius + abs(u[inside] - x))))
    return(peak)
  }
  for (i in seq_len(length(x) - 1L)) {
    margin <- u >= x[i] - radius & u <= x[i + 1L] + radius
    slope <- (y[i + 1L] - y[i]) / (x[i + 1L] - x[i])
    p <- pmax(x[i], pmin(x[i + 1L], u[margin] + radius * slope / sqrt(1 + slope^2)))
    away <- abs(p - u[margin])
    h <- y[i] + (p - x[i]) * slope + sqrt(pmax(0, (radius - away) * (radius + away)))
    peak[margin] <- pmax(peak[margin], h)
  }
  peak
}

x <- c(-1.8, -1.65, -1.4, -1.14, -.3, -.05, 0, .1, .5, .8, 2)
y <- c(2.1, 2.1, 1.1, 1.6, 2.2, .9, 1.8, 1.8, .9, 2, 1.2)
obstacles <- data.frame(start = c(min(x), .3, .65), end = c(max(x), 1.7, .65),
  normal_max = c(max(y), 2.4, 2.9), normal_min = -.1, stroke_mm = .08)
obstacles$profile <- I(list(cbind(pos = x, low = -.1, high = y),
  cbind(pos = c(.3, 1.7), low = -.1, high = c(1.6, 2.4)), NULL))
for (gap in c(0, .4, 2.7, 800, 1e6)) {
  ends <- c(-10 - gap, 10 + gap)
  front <- function(strength, o = obstacles, bounds = ends) {
    ns$ggchord_connection_front(bounds, o, 1, "smooth", gap + .6, 1, 1,
      n = 2, gap_mm = gap, strength = strength)
  }
  area <- clearance <- numeric()
  for (strength in c(0, .5, 1)) {
    f <- front(strength)
    reverse <- front(strength, bounds = rev(ends))
    stopifnot(identical(f, front(strength, obstacles[c(2, 3, 1, 3), ])),
      identical(f$position, rev(reverse$position)),
      identical(f$gap, rev(reverse$gap)), all(is.finite(f$gap)))
    spans <- diff(f$position)
    stations <- sort(unique(c(f$position,
      head(f$position, -1L) + rep(spans, each = 1L) / 2, seq(-6, 6, length.out = 4001))))
    h <- approx(f$position, f$gap, stations)$y
    radius <- gap + .08
    target <- pmax(swept_height(stations, x, y, radius),
      swept_height(stations, c(.3, 1.7), c(1.6, 2.4), radius),
      swept_height(stations, .65, 2.9, radius))
    clearance <- c(clearance, min(h - target))
    area <- c(area, sum(spans * (head(f$gap, -1L) + tail(f$gap, -1L)) / 2))
  }
  stopifnot(all(clearance >= -1e-7), all(diff(area) >= -1e-12 * max(area)))
  cat("gap =", gap, "mm; minimum sampled surplus =", min(clearance), "mm\n")
}
cat("PASS: elbow clipping, hard clearance, duplicates, reversed endpoints and avoidance strength.\n")
