# The physical end of a leader and the centre of its word have separate
# reading directions. Across the pole only the angular direction applies.
ggchord_contour_reversed <- function(a, b) {
  angle <- atan2(a$ex * b$ey - a$ey * b$ex, a$ex * b$ex + a$ey * b$ey)
  rise <- (b$ymax + b$ymin - a$ymax - a$ymin) / 2
  angle < -.15 * pi / 180 | (sign(a$ex) == sign(b$ex) & sign(b$ex) * rise < -.15)
}

# On a crowded shoulder several words can occupy each other's only legal
# rows. Find the least displacement along the chain of measured word slots.
ggchord_contour_order_path <- function(choices, group, placed) {
  counts <- vapply(choices, nrow, integer(1))
  if (any(counts == 0L) || length(group) < 2L) return(NULL)
  edges <- vector("list", length(group) - 1L)
  touches <- function(a, b) ggchord_contour_contact(a, b, .16, .02) > 0
  for (j in seq_along(edges)) {
    a <- choices[[j]]
    b <- choices[[j + 1L]]
    left <- a$ex[1L] < 0
    signed_arc <- function(x, y) atan2(sin(y - x), cos(y - x))
    arc <- outer(atan2(a$ey, a$ex), atan2(b$ey, b$ex), signed_arc)
    # Consecutive words must occupy distinct rows and retain their source order.
    clearance <- if (left) outer(a$ymin, b$ymax, "-") else
      outer(a$ymax, b$ymin, function(x, y) y - x)
    possible <- arc >= -.15 * pi / 180 & clearance >= .01
    if (!any(possible, na.rm = TRUE)) return(NULL)
    fields <- c("bx", "by", "ex", "ey", "xmin", "xmax", "ymin", "ymax")
    edges[[j]] <- .Call(c_contour_order_edges,
      as.double(as.matrix(a[fields])), as.double(as.matrix(b[fields])),
      possible, .16, .02)
  }
  costs <- lapply(choices, "[[", "distance")
  neighbours <- utils::combn(seq_along(group), 2L)
  neighbours <- neighbours[, diff(neighbours) > 1L, drop = FALSE]
  # Adjacent routes form a chain. If more distant words touch, remove that
  # particular slot and find the next shortest path through the same rows.
  for (attempt in seq_len(32L)) {
    value <- costs[[1L]]
    previous <- vector("list", length(edges))
    for (j in seq_along(edges)) {
      allowed <- edges[[j]]
      distance <- matrix(value, nrow(allowed), ncol(allowed))
      distance[!allowed] <- Inf
      best <- max.col(-t(distance), ties.method = "first")
      value <- costs[[j + 1L]] + distance[cbind(best, seq_len(ncol(allowed)))]
      if (!any(is.finite(value))) return(NULL)
      previous[[j]] <- best
    }
    picked <- integer(length(group))
    picked[length(group)] <- which.min(value)
    for (j in rev(seq_along(edges))) picked[j] <- previous[[j]][picked[j + 1L]]
    words <- do.call(rbind, Map(function(d, k) d[k, names(placed), drop = FALSE], choices, picked))
    hit <- if (ncol(neighbours)) touches(words[neighbours[1L, ], ], words[neighbours[2L, ], ]) else logical()
    if (!any(hit)) return(words)
    busy <- as.integer(names(which.max(table(neighbours[, hit]))))
    costs[[busy]][picked[busy]] <- Inf
  }
  NULL
}

ggchord_order_contour_runs <- function(placed, marks, slots) {
  n <- nrow(placed)
  if (n < 3L) return(placed)
  bearing <- atan2(marks$uy, marks$ux)
  ordered <- order(bearing)
  following <- c(ordered[-1L], ordered[1L])
  arc <- (bearing[following] - bearing[ordered]) %% (2 * pi)
  near <- arc > 1e-6 & arc <= pi / 15
  backward <- near & ggchord_contour_reversed(placed[ordered, ], placed[following, ])
  if (!any(backward)) return(placed)
  next_id <- prev_id <- rep(NA_integer_, n)
  next_id[ordered[near]] <- following[near]
  prev_id[following[near]] <- ordered[near]
  # End a run where the reading contour changes arm or a real gap separates
  # the sources. Rotate before splitting to keep a run across ±pi intact.
  boundary <- !near | sign(placed$ex[ordered]) != sign(placed$ex[following]) |
    sign(placed$ey[ordered]) != sign(placed$ey[following])
  cut <- if (any(boundary)) which(boundary)[1L] else which.max(arc)
  along <- ((seq_len(n) + cut - 1L) %% n) + 1L
  arms <- split(ordered[along], cumsum(c(TRUE, head(boundary[along], -1L))))
  shoulder <- sqrt(marks$bx^2 + marks$by^2)
  nearby_grid <- function(i) {
    x <- placed$ex[i] + seq(-38, 38, by = 2.5)
    y <- placed$ey[i] + c(0, seq(-18, 18, by = 1.8))
    as.matrix(expand.grid(ex = x, ey = y))
  }
  # A recessed source can see only a narrow interval between two radial
  # stems. Construct the neighbouring word's candidate directly from that
  # interval and the two measured text heights.
  beside_recess <- function(i, k) {
    narrow <- slots(k, nearby_grid(k))
    local <- slots(k)
    narrow <- rbind(placed[k, ], narrow[narrow$cost < 10000, ], local[local$cost < 10000, ])
    narrow <- narrow[!duplicated(round(narrow[c("ex", "ey")])), , drop = FALSE]
    direction <- if (identical(k, prev_id[i])) 1 else -1
    above <- direction * sign(placed$ex[i]) > 0
    touching_y <- if (above) narrow$ymax + placed$ey[i] - placed$ymin[i] else
      narrow$ymin + placed$ey[i] - placed$ymax[i]
    theta <- atan2(narrow$ey, narrow$ex) + direction * .002
    oblique <- abs(sin(theta)) > .15
    do.call(rbind, lapply(c(.08, .35, .85), function(padding) {
      y <- touching_y + if (above) padding else -padding
      rbind(cbind(narrow$ex, y), cbind(y[oblique] / tan(theta[oblique]), y[oblique]))
    }))
  }
  for (arm in arms) {
    if (length(arm) < 3L) next
    prior <- head(arm, -1L)
    after <- tail(arm, -1L)
    bad <- which(ggchord_contour_reversed(placed[prior, ], placed[after, ]))
    if (!length(bad)) next
    # Begin with the reversed rows. Expand the run only when neighbouring
    # words occupy slots needed to make it readable.
    ranges <- unique(data.frame(
      lo = pmax(1L, min(bad) - c(0L, 2L, 5L)),
      hi = pmin(length(arm), max(bad) + 1L + c(0L, 2L, 5L))
    ))
    trials <- c(seq_len(nrow(ranges)), nrow(ranges))
    for (attempt in seq_along(trials)) {
      lo <- ranges$lo[trials[attempt]]
      hi <- ranges$hi[trials[attempt]]
      continuous <- attempt == length(trials)
      group <- arm[lo:hi]
      fixed <- setdiff(seq_len(n), group)
      choices <- lapply(group, function(i) {
        points <- nearby_grid(i)
        if (continuous) {
          neighbours <- intersect(c(prev_id[i], next_id[i]), group)
          recessed <- neighbours[shoulder[i] - shoulder[neighbours] > .2]
          for (k in recessed) points <- rbind(points, beside_recess(i, k))
        }
        trial <- slots(i, points)
        local <- slots(i)
        d <- rbind(placed[i, ], trial[trial$cost < 10000, ], local[local$cost < 10000, ])
        d <- d[sign(d$ex) == sign(placed$ex[i]), , drop = FALSE]
        for (k in fixed) {
          if (!nrow(d)) break
          d <- d[ggchord_contour_contact(d, placed[k, ], .16, .02) == 0, , drop = FALSE]
        }
        if (prev_id[i] %in% fixed) d <- d[!ggchord_contour_reversed(placed[prev_id[i], ], d), , drop = FALSE]
        if (next_id[i] %in% fixed) d <- d[!ggchord_contour_reversed(d, placed[next_id[i], ]), , drop = FALSE]
        d$distance <- sqrt((d$ex - placed$ex[i])^2 + (d$ey - placed$ey[i])^2)
        d <- d[order(d$distance), , drop = FALSE]
        d[!duplicated(data.frame(x = round(d$ex / 1.5), y = round(d$ey / .9))), , drop = FALSE]
      })
      move <- ggchord_contour_order_path(choices, group, placed)
      if (!is.null(move)) {
        placed[group, ] <- move
        break
      }
    }
  }
  placed
}
