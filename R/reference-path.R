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
    n <- if (curved) max(2L, ceiling(diff(endpoints) / limit * (samples - 1L)) + 1L) else 2L
    point(seq(endpoints[1L], endpoints[2L], length.out = n))
  }
  is_cont <- ggchord_is_continuous_unit(layout$seq_unit %||% layout$sequence_reference$seq_unit)
  boundary <- function(u) {
    if (any(!is.finite(u) | u < 0 | u > limit | (!is_cont && u != trunc(u))))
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
    ggchord_query_inverse(as.numeric(xy), domain, samples, point)
  }
  list(domain = function() domain, point = point, tangent = function(u) frame(u)$tangent,
    normal = function(u) frame(u)$normal, offset = offset, project_interval = interval,
    project_boundary = boundary, inverse = inverse, clip = clip,
    bounds = function() apply(interval(0, limit), 2L, range))
}
