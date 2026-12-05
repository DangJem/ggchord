ggchord_refine_contour_rows <- function(placed, options, marks, radius, pair_slots) {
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
  reading_steps <- function(a, b) {
    angle <- atan2(a$ex * b$ey - a$ey * b$ex, a$ex * b$ex + a$ey * b$ey)
    height <- (b$ymax + b$ymin - a$ymax - a$ymin) / 2
    row <- ifelse(sign(a$ex) == sign(b$ex), sign(b$ex) * height, Inf)
    list(angle = angle, row = row)
  }
  quality <- function(a, b, gap) {
    step <- reading_steps(a, b)
    angles <- pmax(0, -step$angle * radius - .08)
    back <- pmax(0, -step$row - .15)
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
  # Two words can occupy one another's legal row. Move both together only
  # when the individual moves above still leave their reading order reversed.
  reversed <- ggchord_contour_reversed
  for (edge in which(reversed(placed[from, ], placed[to, ]))) {
    first <- from[edge]
    second <- to[edge]
    pair <- c(first, second)
    if (!reversed(placed[first, ], placed[second, ])) next
    free_slots <- function(i) {
      choices <- pair_slots(i, placed)
      choices <- choices[choices$cost < 10000, , drop = FALSE]
      for (k in setdiff(seq_len(n), pair)) {
        if (!nrow(choices)) break
        clear <- ggchord_contour_contact(choices, placed[k, ], .30, .10) == 0
        choices <- choices[clear, , drop = FALSE]
      }
      choices
    }
    first_slots <- free_slots(first)
    second_slots <- free_slots(second)
    # Each end must still read in order with the next word outside the pair.
    previous <- from[to == first & from != second]
    following <- to[from == second & to != first]
    if (length(previous)) {
      first_slots <- first_slots[!reversed(placed[previous, ], first_slots), , drop = FALSE]
    }
    if (length(following)) {
      second_slots <- second_slots[!reversed(second_slots, placed[following, ]), , drop = FALSE]
    }
    if (!nrow(first_slots) || !nrow(second_slots)) next
    displacement <- function(choices, i) {
      sqrt((choices$ex - placed$ex[i])^2 + (choices$ey - placed$ey[i])^2)
    }
    first_distance <- displacement(first_slots, first)
    second_distance <- displacement(second_slots, second)
    best <- Inf
    move <- NULL
    for (k in order(first_distance)) {
      if (first_distance[k] >= best) break
      first_slot <- first_slots[k, , drop = FALSE]
      distance <- first_distance[k] + second_distance
      allowed <- which(distance < best & !reversed(first_slot, second_slots) &
        ggchord_contour_contact(first_slot, second_slots, .30, .10) == 0)
      if (!length(allowed)) next
      j <- allowed[which.min(distance[allowed])]
      best <- distance[j]
      move <- rbind(first_slot, second_slots[j, , drop = FALSE])
    }
    if (!is.null(move)) placed[pair, ] <- move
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
