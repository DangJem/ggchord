# Local x is distance along a display instance and y is its transverse
# displacement. No biological orientation is encoded in the frame matrix.
ggchord_path_transform <- function(x, y, ids, frames) {
  at <- match(ids, frames$key)
  along <- x - frames$axis_min[at]
  across <- y - frames$source_y[at]
  cbind(x = frames$origin_x[at] + along * frames$tx[at] + across * frames$nx[at],
        y = frames$origin_y[at] + along * frames$ty[at] + across * frames$ny[at])
}

ggchord_reference_path <- function(layout, id) {
  if (length(id) != 1L || !id %in% layout$seqs)
    ggchord_stop("Select one known display instance for a reference path")
  limit <- unname(layout$sequence_reference$lens[id])
  domain <- c(0, limit)
  curved <- !isTRUE(layout$collinear) || isTRUE(layout$curved_backbone)
  samples <- if (curved) max(65L, length(layout$sequence_reference$refs[[id]]$angles)) else 2L
  point <- function(u) ggchord_path_frame(layout, id, u)$xy
  frame <- function(u) ggchord_panel_backbone_frame(layout, id, u)
  clip <- function(a, b) {
    if (!is.finite(a) || !is.finite(b) || a > b) ggchord_stop("Invalid path interval")
    if (a > limit || b < 0) return(numeric())
    c(max(0, a), min(limit, b))
  }
  interval <- function(a, b) {
    endpoints <- clip(a, b)
    if (!length(endpoints)) return(matrix(numeric(), ncol = 2L))
    pw <- layout$sequence_reference$piecewise
    pw_u <- if (!is.null(pw) && !is.null(pw[[id]])) pw[[id]]$u else numeric()
    inner <- pw_u[pw_u > endpoints[1L] & pw_u < endpoints[2L]]
    if (curved) {
      n <- max(2L, ceiling(diff(endpoints) / limit * (samples - 1L)) + 1L)
      u_pts <- seq(endpoints[1L], endpoints[2L], length.out = n)
      if (length(inner)) u_pts <- sort(unique(c(u_pts, inner)))
    } else {
      u_pts <- c(endpoints[1L], inner, endpoints[2L])
    }
    point(u_pts)
  }
  is_pt <- ggchord_cell_width(id, layout) == 0
  boundary <- function(u) {
    if (any(!is.finite(u) | u < 0 | u > limit | (!is_pt & u != trunc(u))))
      ggchord_stop("Boundary outside reference")
    point(u)
  }
  offset <- function(u, mm) {
    f <- frame(u)
    f$xy + f$normal * (mm * ggchord_track_units(f$normal, layout))
  }
  inverse <- function(xy) {
    if (length(xy) != 2L || any(!is.finite(xy))) return(NA_real_)
    ends <- boundary(domain)
    if (sum((ends[1L, ] - ends[2L, ])^2) < 1e-16 &&
        sum((ends[1L, ] - xy)^2) < 1e-16)
      ggchord_stop("Ambiguous seam: both 0 and the reference length match")
    if (!curved && isTRUE(layout$collinear) && !isTRUE(layout$radial_projected)) {
      # Exact closed-form inverse for straight collinear paths (including piecewise scaling).
      p0 <- ends[1L, ]; p1 <- ends[2L, ]
      dvec <- p1 - p0
      len2 <- sum(dvec^2)
      if (is.finite(len2) && len2 > 0) {
        frac <- sum((as.numeric(xy) - p0) * dvec) / len2
        if (is.finite(frac) && frac >= -1e-12 && frac <= 1 + 1e-12) {
          proj <- p0 + frac * dvec
          if (sum((as.numeric(xy) - proj)^2) <= 1e-16) {
            frac <- max(0, min(1, frac))
            ref <- layout$sequence_reference
            disp_len <- unname((ref$display_lens %||% ref$lens)[id])
            d_val <- frac * disp_len
            u_val <- if (!is.null(ref$piecewise)) {
              ggchord_piecewise_inverse(d_val, id, ref$piecewise)
            } else d_val
            return(max(0, min(limit, u_val)))
          }
        }
      }
      return(NA_real_)
    }
    ggchord_query_inverse(as.numeric(xy), domain, samples, point)
  }
  list(domain = function() domain, point = point, tangent = function(u) frame(u)$tangent,
    normal = function(u) frame(u)$normal, offset = offset, project_interval = interval,
    project_boundary = boundary, inverse = inverse, clip = clip,
    bounds = function() apply(interval(0, limit), 2L, range))
}
