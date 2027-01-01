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

# A straight source-space path needs vertices at changes in projection slope.
# Interpolate in transformed track-value space, preserving the source row at
# each original endpoint. Affine paths retain the existing sampling cadence.
ggchord_track_path_samples <- function(x, y, rows, n, piecewise = NULL) {
  n_seg <- length(x) - 1L
  idx1 <- seq_len(n_seg); idx2 <- idx1 + 1L
  t_seq <- seq(0, 1, length.out = n)
  if (!is.null(piecewise) && !isTRUE(piecewise$uniform)) {
    knots <- piecewise$u[which(diff(piecewise$slopes) != 0) + 1L]
    t <- lapply(idx1, function(i) {
      inside <- knots[knots > min(x[i], x[i + 1L]) & knots < max(x[i], x[i + 1L])]
      if (!length(inside)) return(t_seq)
      sort(unique(c(t_seq, (inside - x[i]) / (x[i + 1L] - x[i]))))
    })
    counts <- lengths(t)
    a <- rep(idx1, counts); b <- a + 1L
    t <- unlist(t, use.names = FALSE)
    rr <- rows[a]; rr[cumsum(counts)] <- rows[idx2]
    return(list(x = x[a] + t * (x[b] - x[a]),
      y = y[a] + t * (y[b] - y[a]), rows = rr))
  }
  xx <- as.vector(outer(t_seq, x[idx2] - x[idx1])) + rep(x[idx1], each = n)
  yy <- as.vector(outer(t_seq, y[idx2] - y[idx1])) + rep(y[idx1], each = n)
  rr <- rep(rows[idx1], each = n)
  rr[seq.int(n, n_seg * n, by = n)] <- rows[idx2]
  list(x = xx, y = yy, rows = rr)
}

ggchord_track_native_geometry <- function(d, p, layout, sc, at_value, draw_rows) {
  geom <- p$native_geom
  batch_polygons <- geom %in% c("bar", "col", "rect", "tile") && length(draw_rows) > 1L
  map_value <- function(x) ggchord_track_fraction(sc, suppressWarnings(sc$transform(x)))
  cap <- max(16L, length(draw_rows))
  x_list <- vector("list", cap); y_list <- vector("list", cap)
  grp_list <- integer(cap); src_list <- vector("list", cap)
  seq_list <- character(cap); lbl_list <- vector("list", cap)
  cmp_list <- character(cap); n_list <- integer(cap)
  count <- 0L
  group <- 0L
  is_text <- identical(geom, "text")
  grow_if_needed <- function(k) {
    if (k > cap) {
      ncap <- cap * 2L
      length(x_list) <<- ncap; length(y_list) <<- ncap
      length(grp_list) <<- ncap; length(src_list) <<- ncap
      length(seq_list) <<- ncap; length(lbl_list) <<- ncap
      length(cmp_list) <<- ncap; length(n_list) <<- ncap
      cap <<- ncap
    }
  }
  add <- function(pos, value, rows, component, mapped = NULL) {
    if (!length(pos)) return()
    mapped <- mapped %||% map_value(value)
    if (any(!is.finite(pos)) || any(!is.finite(mapped))) return()
    if (any(mapped < 0 | mapped > 1)) ggchord_stop("Track values extend outside their physical band")
    acc <- d$seq_id[rows[1L]]
    len <- layout$sequence_reference$lens[[acc]]
    if (any(pos < 0 | pos > len)) {
      if (p$bounds == "error") ggchord_stop("Track source geometry outside sequence boundaries; set bounds='clip' or adjust width")
      pos <- pmax(0, pmin(pos, len))
    }
    if (batch_polygons) {
      px <- pos; py <- mapped
    } else {
      xy <- at_value(pos, acc, mapped)
      px <- xy[, 1L]; py <- xy[, 2L]
    }
    group <<- group + 1L
    count <<- count + 1L
    k <- count
    grow_if_needed(k)
    n_p <- length(pos)
    x_list[[k]] <<- px; y_list[[k]] <<- py
    grp_list[k] <<- group
    src_v <- rep_len(rows, n_p)
    src_list[[k]] <<- src_v
    seq_list[k] <<- acc
    if (is_text) lbl_list[[k]] <<- as.character(d$label[src_v])
    cmp_list[k] <<- component
    n_list[k] <<- n_p
  }
  adaptive_v <- !isTRUE(layout$collinear) && ggchord_opt("opt_adaptive_vertices", TRUE)
  path <- function(x, y, rows, clip_segment = FALSE) {
    m <- length(x)
    if (m < 2L) return(list(x = x, y = y, rows = rows))
    transform <- sc$get_transformation()
    y <- transform$transform(y)
    acc <- d$seq_id[rows[1L]]
    len <- layout$sequence_reference$lens[[acc]]
    if (clip_segment && p$bounds == "clip" && x[1L] != x[2L] &&
        any(x < 0 | x > len)) {
      dx <- x[2L] - x[1L]
      t <- sort((c(0, len) - x[1L]) / dx)
      t <- c(max(0, t[1L]), min(1, t[2L]))
      x <- pmax(0, pmin(len, x[1L] + t * dx))
      y <- y[1L] + t * (y[2L] - y[1L])
    }
    n <- if (isTRUE(layout$collinear)) 2L else if (adaptive_v) {
      max_step <- max(abs(diff(x)), na.rm = TRUE)
      max(2L, min(16L, as.integer(ceiling(max_step / max(len, 1) * 180)) + 1L))
    } else 16L
    v <- ggchord_track_path_samples(x, y, rows, n,
      layout$sequence_reference$piecewise[[acc]])
    v$y <- transform$inverse(v$y)
    v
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
            x_end <- tail(x, 1L); x_start <- x[1L]
            if (geom == "path" && x_end < x_start) {
              seam <- seq(x_end, x_start, length.out = 24L)
            } else {
              x_target <- if (x_start < x_end) x_start + len else x_start
              seam <- seq(x_end, x_target, length.out = 24L) %% len
            }
            y_end <- tail(upper, 1L); y_start <- upper[1L]
            y_seam <- if (!is.null(sc$transform) && !is.null(sc$transform$inverse)) {
              t_end <- suppressWarnings(sc$transform$transform(y_end))
              t_start <- suppressWarnings(sc$transform$transform(y_start))
              if (is.finite(t_end) && is.finite(t_start)) {
                sc$transform$inverse(seq(t_end, t_start, length.out = 24L))
              } else seq(y_end, y_start, length.out = 24L)
            } else seq(y_end, y_start, length.out = 24L)
            top$x <- c(top$x, seam)
            top$y <- c(top$y, y_seam)
            top$rows <- c(top$rows, rep(tail(run, 1L), 24L))
          }
          add(top$x, top$y, top$rows, "track_line")
        }
      }
    }
  } else if (geom %in% c("bar", "col", "rect", "tile") && length(draw_rows) > 0L) {
    st_col <- d$start; en_col <- d$end
    ymin_col <- d$track_ymin; ymax_col <- d$track_ymax
    # Native identity scales with their default pointwise mapping and OOB
    # rules give the same fraction for a repeated endpoint. Transform all
    # endpoints together; keep custom scale methods on the ordinary path.
    standard <- ggplot2::ScaleContinuousPosition
    standard_method <- function(name)
      identical(environment(sc[[name]])$f, environment(standard[[name]])$f)
    mapped_bounds <- NULL
    if (batch_polygons && !is.function(sc$limits) &&
        all(vapply(c("transform", "map", "rescale", "get_limits", "get_transformation"),
          standard_method, logical(1))) &&
        identical(sc$get_transformation()$transform, scales::transform_identity()$transform) &&
        identical(environment(sc$oob)$f, scales::oob_censor) &&
        identical(environment(sc$rescaler)$f, scales::rescale)) {
      mapped_bounds <- matrix(map_value(c(ymin_col[draw_rows], ymax_col[draw_rows])), ncol = 2L)
    }
    polygon_values <- function(j, n) {
      if (!is.null(mapped_bounds)) rep(mapped_bounds[j, ], each = n)
    }
    if (adaptive_v) {
      lens_map <- layout$sequence_reference$lens
      seq_col <- d$seq_id
      for (j in seq_along(draw_rows)) {
        i <- draw_rows[j]
        span_frac <- abs(en_col[i] - st_col[i]) / max(lens_map[[seq_col[i]]], 1)
        ni <- max(2L, min(32L, as.integer(ceiling(span_frac * 180)) + 1L))
        pos <- seq(st_col[i], en_col[i], length.out = ni)
        add(c(pos, rev(pos)), c(rep(ymin_col[i], ni), rep(ymax_col[i], ni)), i, "track_poly",
          polygon_values(j, ni))
      }
    } else {
      n <- if (isTRUE(layout$collinear)) 2L else 32L
      t_seq <- seq(0, 1, length.out = n)
      for (j in seq_along(draw_rows)) {
        i <- draw_rows[j]
        pos <- st_col[i] + t_seq * (en_col[i] - st_col[i])
        add(c(pos, rev(pos)), c(rep(ymin_col[i], n), rep(ymax_col[i], n)), i, "track_poly",
          polygon_values(j, n))
      }
    }
  } else for (i in draw_rows) {
    if (geom == "text") {
      add(d$pos[i], d$track_value[i], i, "track_text")
    } else if (geom == "segment") {
      y2 <- if (!is.null(d$yend)) d$yend[i] else d$track_value[i]
      v <- path(c(d$pos[i], d$xend[i]), c(d$track_value[i], y2), c(i, i),
        clip_segment = TRUE)
      add(v$x, v$y, v$rows, "track_line")
    } else {
      add(rep(d$pos[i],2), c(d$track_ymin[i],d$track_ymax[i]), i, "track_line")
      if (geom == "errorbar") for (y in c(d$track_ymin[i],d$track_ymax[i])) {
        v <- path(c(d$start[i],d$end[i]),c(y,y),c(i,i)); add(v$x,v$y,v$rows,"track_line")
      }
    }
  }
  if (count == 0L) return(ggchord_empty_track_geometry())
  if (count < cap) {
    idx_k <- seq_len(count)
    x_list <- x_list[idx_k]; y_list <- y_list[idx_k]
    grp_list <- grp_list[idx_k]; src_list <- src_list[idx_k]
    seq_list <- seq_list[idx_k]; lbl_list <- lbl_list[idx_k]
    cmp_list <- cmp_list[idx_k]; n_list <- n_list[idx_k]
  }
  total_n <- sum(n_list)
  result <- list2DF(list(
    x = unlist(x_list, use.names = FALSE),
    y = unlist(y_list, use.names = FALSE),
    group = rep(grp_list, n_list),
    source_row = unlist(src_list, use.names = FALSE),
    seq_id = rep(seq_list, n_list),
    track_id = rep(p$track_id, total_n),
    label = if (is_text) unlist(lbl_list, use.names = FALSE) else rep(NA_character_, total_n),
    .component = rep(cmp_list, n_list)
  ))
  if (batch_polygons) {
    for (rows in split(seq_len(nrow(result)), result$seq_id)) {
      xy <- at_value(result$x[rows], result$seq_id[rows[1L]], result$y[rows])
      result$x[rows] <- xy[, 1L]
      result$y[rows] <- xy[, 2L]
    }
  }
  result
}
