# Restriction labels use the same radial principles as gene-label repel, with
# local site clusters so a dense MCS may rise one level without moving every
# sparse callout. Most inner label edges therefore follow one common offset
# contour; only collision-bound clusters use a nearby outer contour.
ggchord_restriction_label_lanes <- function(
    gl, seq_arcs, side = "outside", units_per_inch = .3,
    label_offset = .13) {
  frame <- ggchord_label_curve_frame(gl, seq_arcs)
  labels <- gl
  labels$.radial_bend_x <- NA_real_
  labels$.radial_bend_y <- NA_real_
  labels$.radial_parameter <- NA_real_
  directions <- rep(NA_character_, nrow(gl))
  tracks <- rep(NA_integer_, nrow(gl))
  provisional_boxes <- ggchord_text_boxes(
    labels, units_per_inch = units_per_inch
  )
  collision_boxes <- provisional_boxes
  # The final restriction label is drawn as separate bold enzyme and regular
  # coordinate grobs.  Reserve a modest composite-text margin during the
  # circular solve so the later exact metrics do not turn an apparently valid
  # main-track fan into many unnecessary radial spill tracks.
  provisional_boxes$w <- provisional_boxes$w * 1.18
  provisional_boxes$h <- provisional_boxes$h * 1.08
  arc_ids <- vapply(seq_arcs, function(arc) as.character(arc$seq_id[1L]),
    character(1))

  # Split the circle at genuine genomic gaps. Each local fan is packed near its
  # own sites, then neighbouring fans are reconciled without making a dense MCS
  # drag labels from a distant part of the plasmid.
  groups <- list()
  for (id in unique(as.character(gl$seq_id))) {
    rows <- which(as.character(gl$seq_id) == id)
    arc <- seq_arcs[[match(id, arc_ids)]]
    distance <- c(0, cumsum(sqrt(diff(arc$x)^2 + diff(arc$y)^2)))
    keep <- !duplicated(distance)
    arc <- arc[keep, , drop = FALSE]
    distance <- distance[keep]
    total <- tail(distance, 1L)
    preferred <- vapply(rows, function(i) distance[which.min(
      (arc$x - gl$anchor_x[i])^2 + (arc$y - gl$anchor_y[i])^2
    )], numeric(1))
    ord <- order(preferred, rows)
    if (length(ord) > 1L) {
      sorted <- preferred[ord]
      gaps <- c(diff(sorted), total - tail(sorted, 1L) + sorted[1L])
      cut <- which.max(gaps)
      ord <- c(if (cut < length(ord)) ord[seq.int(cut + 1L, length(ord))]
        else integer(), ord[seq_len(cut)])
    }
    groups[[length(groups) + 1L]] <- rows[ord]
  }
  # Groups remain genomic/circular clusters.  Do not split them at Cartesian
  # top/right/bottom/left boundaries: the exterior resource is a circular
  # anchor track, not four independent text rails.

  # The final restriction layout has its own circular packing pass below.  It
  # does not need the gene-label solver's independent radial tracks; starting
  # from the real site angles avoids both needless outer levels and device-size
  # failures on otherwise drawable dense plasmid maps.
  labels$.radial_bend_x <- gl$anchor_x
  labels$.radial_bend_y <- gl$anchor_y
  labels$.radial_parameter <- if ("sequence_length" %in% names(gl)) {
    gl$genomic_position / gl$sequence_length
  } else rep(NA_real_, nrow(gl))
  directions <- ifelse(gl$anchor_x < 0, "left", "right")
  tracks[] <- 1L
  labels$text <- gl$text
  boxes <- provisional_boxes
  labels$.restriction_column <- FALSE
  labels$.restriction_column_edge <- NA_real_
  labels$.restriction_column_radius <- NA_real_
  labels$.restriction_column_side <- NA_character_
  labels$.restriction_column_group <- NA_integer_
  labels$.restriction_column_index <- NA_real_
  labels$.restriction_column_center_y <- NA_real_
  labels$.restriction_rail_side <- NA_character_
  labels$.restriction_rail_edge_x <- NA_real_
  labels$.restriction_rail_edge_y <- NA_real_

  # Put every enzyme-facing text edge on one compact circular contour.  The
  # labels are packed only along that contour, in genomic order.  Horizontal
  # text then produces the characteristic stepped silhouette without a rigid
  # Cartesian column, and real sites remain encoded solely by leader roots.
  anchor_radius <- sqrt(gl$anchor_x^2 + gl$anchor_y^2)
  anchor_radius[anchor_radius <= 1e-10] <- 1
  labels$.restriction_contour <- FALSE
  labels$.restriction_contour_x <- NA_real_
  labels$.restriction_contour_y <- NA_real_
  labels$.restriction_contour_radius <- NA_real_
  labels$.restriction_base_contour_radius <- NA_real_
  labels$.restriction_fan_group <- NA_integer_
  labels$.restriction_fan_index <- NA_integer_
  labels$.restriction_fan_size <- NA_integer_
  labels$.restriction_orientation <- NA_real_
  labels$.restriction_text_sign <- NA_real_
  labels$.restriction_cut_spill <- FALSE
  radial_sign <- if (identical(side, "inside")) -1 else 1
  contour_radius_by_id <- vapply(unique(as.character(gl$seq_id)), function(id) {
    rows <- which(as.character(gl$seq_id) == id)
    base <- if (radial_sign > 0) max(anchor_radius[rows], na.rm = TRUE) else
      min(anchor_radius[rows], na.rm = TRUE)
    nominal <- base + radial_sign * max(.040, .30 * label_offset)
    if (radial_sign < 0 || length(rows) < 2L) return(nominal)
    # Horizontal labels can rotate from top/bottom into lateral sectors during
    # packing, where their full width becomes tangential. Size the dominant
    # track conservatively from that complete measured width; the bbox may
    # still extend beyond the track and remains the collision authority.
    anchor_theta <- atan2(gl$anchor_y[rows], gl$anchor_x[rows])
    tangential_width <- abs(sin(anchor_theta)) * collision_boxes$w[rows] +
      abs(cos(anchor_theta)) * collision_boxes$h[rows]
    required_arc <- sum(tangential_width + .010)
    measured <- required_arc / (2 * pi * .90)
    # Moderate maps retain a close dominant ring and let local conflicts
    # spill; very heavily annotated maps expand one common ring first. This
    # is a load class, not an identifier-specific layout branch.
    full_measured <- sum(collision_boxes$w[rows] + .010) /
      (2 * pi * .90)
    compact_radius <- min(base + .32, full_measured)
    anchor_angles <- (anchor_theta + 2 * pi) %% (2 * pi)
    quarter_fraction <- max(vapply(anchor_angles, function(angle) {
      sum(((anchor_angles - angle) %% (2 * pi)) < pi / 2)
    }, integer(1L))) / length(rows)
    dominant_radius <- if (full_measured < 2.48) compact_radius else if (
        quarter_fraction > .55) full_measured else measured
    max(nominal, dominant_radius)
  }, numeric(1))
  for (g in seq_along(groups)) {
    rows <- groups[[g]]
    if (!length(rows)) next
    id <- as.character(gl$seq_id[rows[1L]])
    ordered <- rows
    theta <- atan2(gl$anchor_y[ordered], gl$anchor_x[ordered])
    arc <- seq_arcs[[match(id, arc_ids)]]
    orientation <- attr(arc, "ggchord_path_direction") %||% -1
    if (length(ordered) > 1L) {
      delta <- atan2(sin(diff(theta)), cos(diff(theta)))
      observed <- sign(median(delta[abs(delta) > 1e-10]))
      if (is.finite(observed) && observed != 0) orientation <- observed
    }
    total <- if ("sequence_length" %in% names(gl)) {
      unique(gl$sequence_length[ordered])
    } else numeric()
    if (length(total) != 1L || !is.finite(total) || total <= 0) {
      total <- max(gl$genomic_position, na.rm = TRUE)
    }
    contour_radius <- contour_radius_by_id[id]
    preferred_angle <- numeric(length(ordered))
    if (length(ordered) > 1L) {
      # `ordered` is opened in the physical arc order.  Derive its unwrapped
      # angular parameter from that physical order rather than from raw genomic
      # subtraction: after rotation or reversed path direction the latter can
      # jump at the origin and silently reverse a subset of packed endpoints.
      angular_step <- orientation * atan2(
        sin(diff(theta)), cos(diff(theta))
      )
      angular_step[angular_step < 0] <- angular_step[angular_step < 0] +
        2 * pi
      preferred_angle <- c(0, cumsum(angular_step))
    }

    dense_fan <- all(!is.na(labels$.restriction_rail_side[ordered]))
    if (dense_fan) {
      # Four-sided rails are already packed in measured text units.  Their
      # connection edge, rather than the text centre, is the leader target.
      edge_x <- labels$.restriction_rail_edge_x[ordered]
      edge_y <- labels$.restriction_rail_edge_y[ordered]
      contour_radius <- max(sqrt(edge_x^2 + edge_y^2))
      packed_theta <- atan2(edge_y, edge_x)
      packed <- orientation * (packed_theta - theta[1L]) * contour_radius
    } else {
      # The projected tangent footprint is the amount of circular arc occupied
      # by a horizontal text box. Iterate because it changes slightly as a
      # crowded label moves around the circle.
      packed <- preferred_angle * contour_radius
      for (iteration in seq_len(4L)) {
        packed_theta <- theta[1L] + orientation * packed / contour_radius
        half_extent <- abs(sin(packed_theta)) * boxes$w[ordered] / 2 +
          abs(cos(packed_theta)) * boxes$h[ordered] / 2
        packed <- ggchord_pack_label_axis(
          preferred_angle * contour_radius, seq_along(ordered),
          half_extent, half_extent, gap = .010
        )
      }
      crowding_ratio <- sum(collision_boxes$w[ordered]) /
        (2 * pi * contour_radius)
      if (crowding_ratio > 1.25) {
        preferred_distance <- preferred_angle * contour_radius
        max_tangent_shift <- .35 * contour_radius
        packed <- pmax(preferred_distance - max_tangent_shift,
          pmin(preferred_distance + max_tangent_shift, packed))
      }
      packed_theta <- theta[1L] + orientation * packed / contour_radius
      edge_x <- contour_radius * cos(packed_theta)
      edge_y <- contour_radius * sin(packed_theta)
    }
    text_side <- if (dense_fan) labels$.restriction_rail_side[ordered] else
      ifelse(edge_x < 0, "left", "right")
    text_sign <- radial_sign * ifelse(edge_x < 0, -1, 1)
    if (!dense_fan) {
      labels$text_x[ordered] <- edge_x +
        text_sign * boxes$w[ordered] / 2
      labels$text_y[ordered] <- edge_y
    }
    labels$.restriction_contour[ordered] <- TRUE
    labels$.restriction_contour_x[ordered] <- edge_x
    labels$.restriction_contour_y[ordered] <- edge_y
    labels$.restriction_contour_radius[ordered] <- sqrt(edge_x^2 + edge_y^2)
    labels$.restriction_base_contour_radius[ordered] <- contour_radius
    labels$.restriction_fan_group[ordered] <- g
    labels$.restriction_fan_index[ordered] <- seq_along(ordered)
    labels$.restriction_fan_size[ordered] <- length(ordered)
    labels$.restriction_orientation[ordered] <- orientation
    labels$.restriction_text_sign[ordered] <- text_sign
    dense <- labels$.restriction_column[ordered]
    vertical_dense <- dense & labels$.restriction_rail_side[ordered] %in%
      c("left", "right")
    labels$.restriction_column_edge[ordered[vertical_dense]] <-
      edge_x[vertical_dense]
    directions[ordered] <- text_side

    angular_displacement <- abs(packed / contour_radius - preferred_angle)
    displacement_scale <- max(angular_displacement)
    if (!is.finite(displacement_scale) || displacement_scale <= 1e-10) {
      displacement_scale <- 1
    }
    stub <- .012 + .022 * sqrt(angular_displacement / displacement_scale)
    stub <- pmax(.012, pmin(.034, stub))
    labels$.radial_bend_x[ordered] <- gl$anchor_x[ordered] +
      frame$outward_x[ordered] * stub
    labels$.radial_bend_y[ordered] <- gl$anchor_y[ordered] +
      frame$outward_y[ordered] * stub
  }

  # Reconcile the remaining boundary collisions with local exterior tracks.
  # Moving only the later genomic label radially outward retains each fan's
  # polar position and is much more compact than forcing all labels onto one
  # ever-growing global contour.
  # Restore the real horizontal text extent before collision/track assignment.
  # The enlarged provisional boxes above are packing slack, not visible ink.
  labels$text_x <- labels$.restriction_contour_x +
    labels$.restriction_text_sign * collision_boxes$w / 2
  labels$text_y <- labels$.restriction_contour_y
  boxes <- collision_boxes
  labels$.restriction_outer_track <- 1L
  shifted_box <- function(row, text_x, text_y,
                          padding = .045 * units_per_inch) {
    # Text metrics do not change when only the circular anchor moves. Reuse
    # the measured glyph box instead of opening a grid device for every
    # candidate track of every dense restriction label.
    box <- collision_boxes[row, , drop = FALSE]
    dx <- text_x - box$x
    dy <- text_y - box$y
    for (column in c("x", "cx", "xmin", "xmax")) {
      box[[column]] <- box[[column]] + dx
    }
    for (column in c("y", "cy", "ymin", "ymax")) {
      box[[column]] <- box[[column]] + dy
    }
    for (column in c("ow", "oh", "bw", "bh")) {
      box[[column]] <- box[[column]] + 2 * padding
    }
    box$xmin <- box$xmin - padding
    box$xmax <- box$xmax + padding
    box$ymin <- box$ymin - padding
    box$ymax <- box$ymax + padding
    box
  }
  for (id in unique(as.character(gl$seq_id))) {
    rows <- which(as.character(gl$seq_id) == id)
    if (length(rows) < 2L) next
    base_radius <- unique(labels$.restriction_contour_radius[rows])
    base_radius <- base_radius[is.finite(base_radius)][1L]
    crowding_ratio <- sum(collision_boxes$w[rows]) /
      (2 * pi * base_radius)
    if (!is.finite(crowding_ratio) || crowding_ratio <= 1.25) next
    ordered <- rows[order(gl$genomic_position[rows], rows)]
    placed <- data.frame()
    for (row in ordered) {
      if (!is.na(labels$.restriction_rail_side[row])) {
        candidate_box <- shifted_box(row, labels$text_x[row],
          labels$text_y[row])
        placed <- if (!nrow(placed)) candidate_box else
          rbind(placed, candidate_box)
        next
      }
      base_radius <- labels$.restriction_contour_radius[row]
      theta <- atan2(labels$.restriction_contour_y[row],
        labels$.restriction_contour_x[row])
      chosen <- NULL
      for (track in 1:12) {
        radius <- base_radius + (track - 1L) * max(.050, boxes$h[row] * .82)
        candidate_theta <- if (track > 1L &&
            labels$.restriction_fan_index[row] == 1L) {
          members <- which(labels$.restriction_fan_group ==
            labels$.restriction_fan_group[row])
          next_row <- members[which.min(abs(
            labels$.restriction_fan_index[members] - 2L
          ))]
          last_row <- members[which.max(
            labels$.restriction_fan_index[members]
          )]
          next_theta <- atan2(labels$.restriction_contour_y[next_row],
            labels$.restriction_contour_x[next_row])
          last_theta <- atan2(labels$.restriction_contour_y[last_row],
            labels$.restriction_contour_x[last_row])
          orientation <- labels$.restriction_orientation[row]
          gap_angle <- (orientation * (next_theta - last_theta)) %% (2 * pi)
          last_theta + orientation * gap_angle * .5
        } else theta
        edge_x <- radius * cos(candidate_theta)
        edge_y <- radius * sin(candidate_theta)
        text_sign <- radial_sign * ifelse(edge_x < 0, -1, 1)
        candidate_x <- edge_x + text_sign * boxes$w[row] / 2
        candidate_y <- edge_y
        candidate_box <- shifted_box(row, candidate_x, candidate_y)
        collision <- nrow(placed) &&
          any(ggchord_oriented_box_overlaps(candidate_box, placed))
        chosen <- list(radius = radius, edge_x = edge_x, edge_y = edge_y,
          text_sign = text_sign, text_x = candidate_x,
          text_y = candidate_y, box = candidate_box, track = track)
        if (!collision) break
      }
      labels$.restriction_contour_x[row] <- chosen$edge_x
      labels$.restriction_contour_y[row] <- chosen$edge_y
      labels$.restriction_contour_radius[row] <- chosen$radius
      labels$.restriction_text_sign[row] <- chosen$text_sign
      labels$text_x[row] <- chosen$text_x
      labels$text_y[row] <- chosen$text_y
      labels$.restriction_outer_track[row] <- chosen$track
      directions[row] <- if (chosen$text_sign < 0) "left" else "right"
      if (labels$.restriction_column[row]) {
        labels$.restriction_column_edge[row] <- chosen$edge_x
      }
      placed <- rbind(placed, chosen$box)
    }
  }
  boxes <- ggchord_text_boxes(labels, units_per_inch = units_per_inch)
  labels$.text_width <- boxes$w
  labels$.text_height <- boxes$h
  labels$.text_center_x <- boxes$cx
  labels$.text_center_y <- boxes$cy
  list(labels = labels, directions = directions, tracks = tracks,
    lanes = paste(gl$seq_id, side, sep = "\r"),
    draw_segment = !is.na(gl$text) & nzchar(gl$text))
}

ggchord_restriction_text_metrics <- function(text, size, units_per_inch,
                                             parse = TRUE,
                                             fontface = "plain",
                                             family = "", lineheight = 1.2) {
  n <- length(text)
  size <- rep_len(size, n)
  fontface <- rep_len(fontface, n)
  family <- rep_len(family, n)
  lineheight <- rep_len(lineheight, n)
  width <- height <- numeric(n)
  valid <- !is.na(text) & nzchar(text)
  if (!any(valid)) return(data.frame(width = width, height = height))
  close_device <- if (dev.cur() > 1L) function() invisible(NULL) else
    ggchord_measurement_device(text = text[valid])
  on.exit(close_device())
  inches <- ggchord_text_inches(text[valid], size[valid], family[valid],
    fontface[valid], lineheight[valid], if (isTRUE(parse)) "fragment" else "text")
  width[valid] <- inches[1L, ] * units_per_inch
  height[valid] <- inches[2L, ] * units_per_inch
  data.frame(width = width, height = height)
}

