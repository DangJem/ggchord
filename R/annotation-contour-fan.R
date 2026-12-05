ggchord_refine_contour_rows <- function(placed, options, marks, radius) {
  n <- nrow(marks)
  if (n < 2L) {
    return(placed)
  }
  bearing <- atan2(marks$uy, marks$ux)
  ordered <- order(bearing)
  prior <- ordered[c(n, seq_len(n - 1L))]
  delta <- (bearing[ordered] - bearing[prior]) %% (2 * pi)
  near <- delta > 1e-6 & delta <= pi / 15
  from <- prior[near]
  to <- ordered[near]
  gap <- delta[near] * radius
  if (!length(from)) {
    return(placed)
  }
  quality <- function(a, b, gap) {
    delta <- atan2(a$ex * b$ey - a$ey * b$ex, a$ex * b$ex + a$ey * b$ey)
    cy <- (b$ymax + b$ymin - a$ymax - a$ymin) / 2
    step <- sign(b$ex) * cy
    angles <- pmax(0, -delta * radius - .08)
    back <- ifelse(sign(a$ex) == sign(b$ex), pmax(0, -step - .15), 0)
    jump <- abs(sqrt(a$ex^2 + a$ey^2) - sqrt(b$ex^2 + b$ey^2))
    10 * (angles + back) + pmax(0, jump - 6 - .4 * gap)
  }
  # A correction must improve the neighbouring reading order while retaining
  # clearance for all words and routes, including those on the other arm.
  for (pass in 1:4) {
    score <- quality(placed[from, ], placed[to, ], gap)
    remaining <- which(score > .001)
    if (!length(remaining)) break
    # A row participates in at most two adjacent reading gaps.
    moves <- unique(c(from[remaining], to[remaining]))
    if (pass %% 2L == 0L) moves <- rev(moves)
    changed <- FALSE
    for (i in moves) {
      before <- which(to == i)
      after <- which(from == i)
      cost <- function(candidate) {
        penalty <- numeric(nrow(candidate))
        if (length(before)) {
          penalty <- penalty + quality(placed[from[before], ], candidate, gap[before])
        }
        if (length(after)) {
          penalty <- penalty + quality(candidate, placed[to[after], ], gap[after])
        }
        penalty
      }
      initial <- cost(placed[i, , drop = FALSE])
      if (initial < .001) next
      candidates <- options[[i]]
      scores <- cost(candidates)
      better <- which(scores < initial - .001 & candidates$cost < 10000)
      if (!length(better)) next
      better <- better[order(scores[better], candidates$cost[better])]
      other <- placed[-i, , drop = FALSE]
      for (j in better) {
        candidate <- candidates[j, , drop = FALSE]
        if (any(ggchord_contour_contact(candidate, other, .30, .10) > 0)) next
        placed[i, ] <- candidate
        changed <- TRUE
        break
      }
    }
    if (!changed) break
  }
  placed
}

ggchord_space_paired_contour_groups <- function(tasks, radius, gap) {
  h <- stats::median(tasks$h)
  ux <- tasks$direction_x
  uy <- tasks$direction_y
  for (pole in c(-1, 1)) {
    angle <- atan2(ux, pole * uy)
    sides <- split(which(abs(angle) < pi / 3), sign(angle[abs(angle) < pi / 3]))
    if (!all(c("-1", "1") %in% names(sides))) next
    cluster <- lapply(sides[c("-1", "1")], function(rows) {
      rows <- rows[order(angle[rows])]
      runs <- split(rows, cumsum(c(TRUE, radius * diff(angle[rows]) > 2 * h)))
      lapply(runs, function(at) {
        span <- diff(range(radius * uy[at]))
        list(at = at, pressure = sum(tasks$h[at] + gap) - span)
      })
    })
    dominant <- lapply(cluster, function(runs) {
      runs[[which.max(vapply(runs, `[[`, numeric(1L), "pressure"))]]
    })
    pressure <- min(vapply(dominant, `[[`, numeric(1L), "pressure"))
    # Competing runs on both shoulders can share the surrounding whitespace.
    # Each must need more than four extra printed rows before the group moves.
    amount <- min(.28 * radius, 1.24 * max(0, pressure - 4 * h))
    if (amount < gap) next
    movement <- matrix(0, nrow(tasks), 2L)
    weights <- numeric(nrow(tasks))
    for (group in dominant) {
      arc <- range(angle[group$at])
      centre <- mean(arc)
      # Apply one displacement to the entire measured cluster. The same
      # component tapers along the adjacent arc, including across the pole.
      dist <- pmax(0, arc[1L] - angle, angle - arc[2L])
      weight <- exp(-.5 * (dist / .35)^2)
      weights <- weights + weight
      movement <- movement + cbind(weight * sin(centre), weight * pole * cos(centre))
    }
    movement <- movement * (amount / pmax(1, weights))
    tasks$target_x <- tasks$target_x + movement[, 1L]
    tasks$edge_x <- tasks$edge_x + movement[, 1L]
    tasks$target_y <- tasks$target_y + movement[, 2L]
    tasks$edge_y <- tasks$edge_y + movement[, 2L]
  }
  tasks
}
