ggchord_clip_segments_to_labels <- function(segments, gl,
                                            units_per_inch = 0.35,
                                            padding = 0.01,
                                            include_own = FALSE,
                                            overlap = c("fade", "clip", "show"),
                                            overlap_alpha = 0.18) {
  overlap <- ggchord_match_arg(overlap)
  if (nrow(segments) == 0) return(segments)
  if (!is.numeric(overlap_alpha) || length(overlap_alpha) != 1L ||
      !is.finite(overlap_alpha) || overlap_alpha < 0 || overlap_alpha > 1) {
    ggchord_stop("overlap_alpha must be one finite number in [0, 1]")
  }
  annotate <- function(x, occluded = FALSE, alpha = 1) {
    x$occluded <- rep(occluded, nrow(x))
    x$alpha <- rep(alpha, nrow(x))
    x
  }
  if (nrow(gl) == 0 || (!isTRUE(include_own) && nrow(gl) < 2)) {
    return(annotate(segments))
  }
  if (identical(overlap, "show") && !isTRUE(include_own)) {
    return(annotate(segments))
  }
  curved <- if ("feature_label_mode" %in% names(gl)) {
    gl$feature_label_mode %in% c("inside", "adjacent") &
      !is.na(gl$text) & nzchar(gl$text)
  } else rep(FALSE, nrow(gl))
  box_parts <- list()
  box_owner <- integer()
  if (any(curved)) {
    arc <- ggchord_arc_text_layout(
      gl[curved, , drop = FALSE], units_per_inch = units_per_inch
    )
    box_parts[[length(box_parts) + 1L]] <- arc$boxes
    box_owner <- c(box_owner, which(curved)[arc$owners])
  }
  straight <- which(!curved & !is.na(gl$text) & nzchar(gl$text))
  if (length(straight)) {
    box_parts[[length(box_parts) + 1L]] <- ggchord_text_boxes(
      gl[straight, , drop = FALSE], units_per_inch = units_per_inch
    )
    box_owner <- c(box_owner, straight)
  }
  boxes <- if (length(box_parts)) do.call(rbind, box_parts) else
    ggchord_text_boxes(data.frame())
  pad <- padding * units_per_inch
  angles <- boxes$angle * 180 / pi
  out <- list()

  inside_interval <- function(origin, delta, lower, upper, tol = 1e-10) {
    if (abs(delta) < tol) {
      if (origin <= lower || origin >= upper) return(NULL)
      return(c(-Inf, Inf))
    }
    sort(c((lower - origin) / delta, (upper - origin) / delta))
  }

  for (s in seq_len(nrow(segments))) {
    dx <- segments$x1[s] - segments$x0[s]
    dy <- segments$y1[s] - segments$y0[s]
    cuts <- data.frame(start = numeric(), end = numeric(), hard = logical())
    others <- if (identical(overlap, "show")) {
      which(box_owner == segments$group[s])
    } else {
      seq_len(nrow(boxes))
    }
    if (!isTRUE(include_own)) {
      others <- others[box_owner[others] != segments$group[s]]
    }
    for (i in others) {
      # Intersect in the label's own coordinate system. Using its
      # axis-aligned bounding box over-clips diagonal leaders around rotated
      # arc labels, producing device-size-dependent gaps that are visibly
      # wider than the text itself.
      angle <- angles[i] * pi / 180
      cos_a <- cos(angle)
      sin_a <- sin(angle)
      rel_x <- segments$x0[s] - boxes$cx[i]
      rel_y <- segments$y0[s] - boxes$cy[i]
      local_x0 <- rel_x * cos_a + rel_y * sin_a
      local_y0 <- -rel_x * sin_a + rel_y * cos_a
      local_dx <- dx * cos_a + dy * sin_a
      local_dy <- -dx * sin_a + dy * cos_a
      tx <- inside_interval(local_x0, local_dx,
                            -boxes$w[i] / 2 - pad,
                            boxes$w[i] / 2 + pad)
      ty <- inside_interval(local_y0, local_dy,
                            -boxes$h[i] / 2 - pad,
                            boxes$h[i] / 2 + pad)
      if (is.null(tx) || is.null(ty)) next
      cut_start <- max(0, tx[1], ty[1])
      cut_end <- min(1, tx[2], ty[2])
      if (cut_start >= cut_end - 1e-10) next
      cuts <- rbind(
        cuts,
        data.frame(
          start = cut_start, end = cut_end,
          hard = isTRUE(include_own) && box_owner[i] == segments$group[s]
        )
      )
    }

    # A leader aimed at its own curved label stops at the first glyph envelope
    # it reaches. Treating the spaces between glyph boxes as visible holes
    # would otherwise fragment one short leader into many tiny line pieces.
    if (any(cuts$hard)) {
      first_own_hit <- min(cuts$start[cuts$hard])
      cuts <- rbind(
        cuts[!cuts$hard, , drop = FALSE],
        data.frame(start = first_own_hit, end = 1, hard = TRUE)
      )
    }

    breaks <- sort(unique(c(0, 1, cuts$start, cuts$end)))
    if (length(breaks) < 2L) next
    for (p in seq_len(length(breaks) - 1L)) {
      start <- breaks[p]
      end <- breaks[p + 1L]
      if (end - start < 1e-8) next
      midpoint <- (start + end) / 2
      covering <- cuts$start < midpoint & cuts$end > midpoint
      hard <- any(cuts$hard[covering])
      covered <- any(covering & !cuts$hard)
      if (hard || (covered && identical(overlap, "clip"))) next
      faded <- covered && identical(overlap, "fade")
      alpha <- if (faded) overlap_alpha else 1
      if (alpha <= 0) next
      piece <- segments[s, , drop = FALSE]
      piece$x0 <- segments$x0[s] + start * dx
      piece$y0 <- segments$y0[s] + start * dy
      piece$x1 <- segments$x0[s] + end * dx
      piece$y1 <- segments$y0[s] + end * dy
      piece$occluded <- faded
      piece$alpha <- alpha
      out[[length(out) + 1L]] <- piece
    }
  }
  if (length(out) == 0) return(annotate(segments[0, , drop = FALSE]))
  result <- do.call(rbind, out)
  # Draw faint pieces first. Normal pieces then remain crisp at shared
  # endpoints, and the composite geom draws all text after both kinds.
  result[order(!result$occluded, seq_len(nrow(result))), , drop = FALSE]
}

