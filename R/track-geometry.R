# Project all points on a backbone together, writing their coordinates back
# in input order so overplotting, group IDs and source rows stay aligned.
ggchord_track_points <- function(d, p, layout, at_value, heights) {
  rows <- unname(which(is.finite(d$pos) & is.finite(heights)))
  if (!length(rows)) return(ggchord_empty_track_geometry())
  heights <- heights[rows]
  if (any(heights < 0 | heights > 1))
    ggchord_stop("Track values extend outside their physical band")
  pos <- d$pos[rows]
  seq_id <- d$seq_id[rows]
  sequence_length <- unname(layout$sequence_reference$lens[seq_id])
  if (any(pos < 0 | pos > sequence_length)) {
    if (p$bounds == "error")
      ggchord_stop("Track source geometry outside sequence boundaries; set bounds='clip' or adjust width")
    pos <- pmax(0, pmin(pos, sequence_length))
  }
  xy <- matrix(NA_real_, nrow = length(rows), ncol = 2L)
  for (at in split(seq_along(rows), seq_id))
    xy[at, ] <- at_value(pos[at], seq_id[at[1L]], heights[at])
  data.frame(x = xy[, 1L], y = xy[, 2L], group = seq_along(rows), source_row = rows,
    seq_id = seq_id, track_id = p$track_id, label = NA_character_, .component = "track_point")
}

ggchord_track_native_geometry <- function(d, p, layout, sc, at_value, draw_rows) {
  pieces <- list(); group <- 0L
  geom <- p$native_geom
  batch_polygons <- geom %in% c("bar", "col", "rect", "tile") && length(draw_rows) > 1L
  map_value <- function(x) ggchord_track_fraction(sc, suppressWarnings(sc$transform(x)))
  add <- function(pos, value, rows, component) {
    if (!length(pos)) return()
    mapped <- map_value(value)
    if (any(!is.finite(pos)) || any(!is.finite(mapped))) return()
    if (any(mapped < 0 | mapped > 1)) ggchord_stop("Track values extend outside their physical band")
    acc <- d$seq_id[rows[1L]]
    len <- layout$sequence_reference$lens[[acc]]
    if (any(pos < 0 | pos > len)) {
      if (p$bounds == "error") ggchord_stop("Track source geometry outside sequence boundaries; set bounds='clip' or adjust width")
      pos <- pmax(0, pmin(pos, len))
    }
    # Keep mapping and bounds validation per polygon, including user scale
    # callbacks. Project independent polygons together on their backbone.
    xy <- if (batch_polygons) cbind(pos, mapped) else at_value(pos, acc, mapped)
    group <<- group + 1L
    pieces[[length(pieces) + 1L]] <<- data.frame(x = xy[, 1], y = xy[, 2],
      group = group, source_row = rep_len(rows, length(pos)), seq_id = acc,
      track_id = p$track_id,
      label = if (p$native_geom == "text") as.character(d$label[rep_len(rows, length(pos))]) else NA_character_,
      .component = component)
  }
  path <- function(x, y, rows) {
    if (length(x) < 2L) return(list(x = x, y = y, rows = rows))
    transform <- sc$get_transformation()
    y <- transform$transform(y)
    n <- if (isTRUE(layout$collinear)) 2L else 16L
    size <- as.double(length(x) - 1L) * n
    xx <- yy <- numeric(size)
    rr <- integer(size)
    for (i in seq_len(length(x) - 1L)) {
      at <- seq.int((as.double(i) - 1) * n + 1, length.out = n)
      xx[at] <- seq(x[i], x[i+1L], length.out = n)
      yy[at] <- seq(y[i], y[i+1L], length.out = n)
      rr[at] <- c(rep(rows[i], n-1L), rows[i+1L])
    }
    list(x = xx, y = transform$inverse(yy), rows = rr)
  }
  if (geom %in% c("line", "path", "step", "area", "ribbon")) {
    band <- geom %in% c("area", "ribbon")
    # Summary statistics can return a valid centre and missing interval
    # bounds. Only the channels drawn by this geometry should break a run.
    drawable <- is.finite(d$pos) & if (band) {
      is.finite(d$track_ymin) & is.finite(d$track_ymax)
    } else is.finite(d$track_value)
    series <- split(seq_len(nrow(d)), interaction(d$seq_id, d$group, drop = TRUE))
    for (rows in series) {
      if (!identical(geom, "path")) rows <- rows[order(d$pos[rows])]
      valid <- drawable[rows]
      runs <- split(rows[valid], cumsum(!valid)[valid])
      for (run in runs) {
        if (length(run) < 2L) next
        x <- d$pos[run]
        upper <- if (band) d$track_ymax[run] else d$track_value[run]
        if (geom == "step") {
          direction <- p$native_params$direction %||% "hv"
          if (direction == "mid") {
            mid <- (head(x,-1)+tail(x,-1))/2
            x <- c(x[1], rep(mid, each=2), tail(x,1))
            upper <- rep(upper, each=2); run <- rep(run, each=2)
          } else {
            indices <- if (direction == "vh") c(1, rep(seq.int(2,length(x)), each=2)) else c(rep(seq_len(length(x)-1),each=2),length(x))
            x <- if (direction == "vh") c(rep(head(x,-1),each=2),tail(x,1)) else c(x[1],rep(tail(x,-1),each=2))
            upper <- upper[indices]; run <- run[indices]
          }
        }
        top <- path(x, upper, run)
        if (band) {
          bottom <- path(rev(d$pos[run]), rev(d$track_ymin[run]), rev(run))
          partial <- geom == "area" && !identical(p$outline, "full")
          add(c(top$x,bottom$x), c(top$y,bottom$y), c(top$rows,bottom$rows),
            if (partial) "track_area_fill" else "track_poly")
          if (partial) add(top$x, top$y, top$rows, "track_line")
          if (partial && identical(p$outline, "both"))
            add(bottom$x, bottom$y, bottom$rows, "track_line")
        } else {
          if (isTRUE(p$closed) && length(run) == length(rows) && all(valid)) {
            len <- layout$sequence_reference$lens[[d$seq_id[run[1L]]]]
            seam <- seq(tail(x, 1L), x[1L] + len, length.out = 24L)
            top$x <- c(top$x, seam %% len)
            top$y <- c(top$y, seq(tail(upper, 1L), upper[1L], length.out = 24L))
            top$rows <- c(top$rows, rep(tail(run, 1L), 24L))
          }
          add(top$x, top$y, top$rows, "track_line")
        }
      }
    }
  } else for (i in draw_rows) {
    if (geom == "text") {
      add(d$pos[i], d$track_value[i], i, "track_text")
    } else if (geom %in% c("bar", "col", "rect", "tile")) {
      n <- if (isTRUE(layout$collinear)) 2L else 32L
      pos <- seq(d$start[i], d$end[i], length.out = n)
      add(c(pos, rev(pos)), c(rep(d$track_ymin[i],n),rep(d$track_ymax[i],n)), i, "track_poly")
    } else if (geom == "segment") {
      v <- path(c(d$pos[i], d$xend[i]), c(d$track_value[i], d$yend[i]), c(i,i))
      add(v$x,v$y,v$rows,"track_line")
    } else {
      add(rep(d$pos[i],2), c(d$track_ymin[i],d$track_ymax[i]), i, "track_line")
      if (geom == "errorbar") for (y in c(d$track_ymin[i],d$track_ymax[i])) {
        v <- path(c(d$start[i],d$end[i]),c(y,y),c(i,i)); add(v$x,v$y,v$rows,"track_line")
      }
    }
  }
  if (!length(pieces)) return(ggchord_empty_track_geometry())
  result <- ggchord_rbind_fill(pieces)
  if (batch_polygons) {
    for (rows in split(seq_len(nrow(result)), result$seq_id)) {
      xy <- at_value(result$x[rows], result$seq_id[rows[1L]], result$y[rows])
      result$x[rows] <- xy[, 1L]
      result$y[rows] <- xy[, 2L]
    }
  }
  result
}
