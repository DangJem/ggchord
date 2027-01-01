# A supplied frequency table is an observation in its own right. Validate
# group totals before computing information; do not silently normalise it.
ggchord_logo_frequencies <- function(x, needs_counts) {
  caller <- "geom_logo()"
  ggchord_require_columns(x, c("column", "alphabet", "letter", "frequency"), caller)
  ggchord_project_integer(x$column, "column", caller)
  x$letter <- toupper(x$letter)
  alphabet <- as.character(unique(x$alphabet))
  if (nrow(x) && (length(alphabet) != 1L || !alphabet %in% c("DNA", "RNA", "AA") ||
      any(!x$letter %in% ggchord_canonical_letters(alphabet)) ||
      anyDuplicated(x[c("column", "letter")])))
    ggchord_stop(caller, ": use distinct standard letters per column from one alphabet")
  index <- match(x$column, unique(x$column))
  f <- x$frequency
  if (!is.numeric(f) || any(is.nan(f) | (!is.na(f) & (!is.finite(f) | f < 0 | f > 1))))
    ggchord_stop(caller, ": frequencies must lie in [0, 1]")
  tolerance <- sqrt(.Machine$double.eps)
  sum_by_col <- function(value) if (length(index))
    as.numeric(rowsum(as.numeric(value), index, reorder = FALSE))[index] else numeric()
  for (field in intersect(c("count", "n_canonical"), names(x))) {
    values <- x[[field]]
    if (!is.numeric(values) || any(!is.finite(values) | values < 0 | values != trunc(values)))
      ggchord_stop(caller, ": ", field, " must contain nonnegative integer counts")
  }
  if (!is.null(x$count)) {
    n <- sum_by_col(x$count)
    if (!is.null(x$n_canonical) && any(x$n_canonical != n))
      ggchord_stop(caller, ": counts disagree with n_canonical")
    x$n_canonical <- n
  }
  n <- x$n_canonical
  if (needs_counts && is.null(n))
    ggchord_stop(caller, ": supply count or n_canonical for counts or small-sample correction")
  if (!is.null(n)) {
    if (any(n != n[match(index, index)]))
      ggchord_stop(caller, ": n_canonical must be constant within a column")
    if (any(is.na(f) & n > 0) || any(!is.na(f) & f > 0 & n == 0))
      ggchord_stop(caller, ": missing frequencies require an empty column")
    expected <- replace(f, is.na(f), 0) * n
    if (is.null(x$count)) x$count <- round(expected)
    if (any(abs(expected - x$count) > tolerance * pmax(n, 1)))
      ggchord_stop(caller, ": frequencies disagree with integer counts")
  } else if (anyNA(f)) {
    ggchord_stop(caller, ": supply n_canonical = 0 for columns without standard letters")
  }
  total <- sum_by_col(replace(f, is.na(f), 0))
  if (any(abs(total - 1) > tolerance & (if (is.null(n)) TRUE else n > 0)))
    ggchord_stop(caller, ": column frequencies must sum to one")
  x
}

ggchord_logo_frequency_table <- function(data) {
  is.data.frame(data) && "frequency" %in% names(data) &&
    !all(ggchord_alignment_columns %in% names(data))
}

ggchord_logo_weight_table <- function(data) {
  is.data.frame(data) && "weight" %in% names(data) &&
    !all(ggchord_alignment_columns %in% names(data))
}

ggchord_logo_weights <- function(x) {
  caller <- "geom_logo()"
  ggchord_require_columns(x, c("column", "alphabet", "letter", "weight"), caller)
  ggchord_project_integer(x$column, "column", caller)
  x$letter <- toupper(x$letter)
  alphabet <- as.character(unique(x$alphabet))
  if (nrow(x) && (length(alphabet) != 1L || !alphabet %in% c("DNA", "RNA", "AA") ||
      any(!x$letter %in% ggchord_canonical_letters(alphabet)) ||
      anyDuplicated(x[c("column", "letter")])))
    ggchord_stop(caller, ": use distinct standard letters per column from one alphabet")
  w <- x$weight
  if (!is.numeric(w) || any(is.nan(w) | (!is.na(w) & !is.finite(w))))
    ggchord_stop(caller, ": weights must contain finite numbers or NA")
  x
}

ggchord_grid_logo_data <- function(alignment, method = "probability", correction = FALSE,
    alphabet = NULL, gap_chars = c("-", ".")) {
  method <- ggchord_match_choice(method, c("count", "probability", "bits", "weight"), "method")
  ggchord_check_correction(correction)
  if (correction && method != "bits")
    ggchord_stop("geom_logo(): correction applies to method = 'bits'")
  if (method == "weight") {
    if (!ggchord_logo_weight_table(alignment))
      ggchord_stop("geom_logo(): method = 'weight' requires a table with column, letter, and weight")
    x <- as.data.frame(alignment)
    if (!is.null(alphabet)) {
      if ("alphabet" %in% names(x) && any(!is.na(x$alphabet) & x$alphabet != alphabet))
        ggchord_stop("geom_logo(): alphabet parameter conflicts with weight table")
      x$alphabet <- rep(alphabet, nrow(x))
    }
    if (!"alphabet" %in% names(x) || (nrow(x) && all(is.na(x$alphabet))))
      ggchord_stop("geom_logo(): specify alphabet = 'DNA', 'RNA', or 'AA'")
    x <- ggchord_logo_weights(x)
    if (!nrow(x)) {
      x$height <- x$ymin <- x$ymax <- numeric()
      attr(x, "min_height") <- 0
      attr(x, "max_height") <- 1
      return(x)
    }
    w <- replace(as.numeric(x$weight), is.na(x$weight), 0)
    x$height <- w
    x$ymin <- rep(0, nrow(x))
    x$ymax <- rep(0, nrow(x))
    pos_idx <- which(w > 0)
    if (length(pos_idx)) {
      ord <- pos_idx[order(x$column[pos_idx], w[pos_idx], x$letter[pos_idx], method = "radix")]
      cs <- stats::ave(w[ord], x$column[ord], FUN = cumsum)
      x$ymax[ord] <- cs
      x$ymin[ord] <- cs - w[ord]
    }
    neg_idx <- which(w < 0)
    if (length(neg_idx)) {
      # Stack negative weights downward from 0: smallest magnitude closest to 0.
      ord <- neg_idx[order(x$column[neg_idx], -w[neg_idx], x$letter[neg_idx], method = "radix")]
      cs <- stats::ave(w[ord], x$column[ord], FUN = cumsum)
      x$ymin[ord] <- cs
      x$ymax[ord] <- cs - w[ord]
    }
    x <- x[order(x$column, x$ymin, x$letter, method = "radix"), , drop = FALSE]
    rownames(x) <- NULL
    min_h <- min(0, x$ymin)
    max_h <- max(0, x$ymax)
    if (max_h - min_h <= 0) max_h <- 1
    attr(x, "min_height") <- min_h
    attr(x, "max_height") <- max_h
    return(x)
  }
  x <- if (ggchord_logo_frequency_table(alignment)) {
    freq <- as.data.frame(alignment)
    if (!is.null(alphabet)) {
      if ("alphabet" %in% names(freq) && any(!is.na(freq$alphabet) & freq$alphabet != alphabet))
        ggchord_stop("geom_logo(): alphabet parameter conflicts with frequency table")
      freq$alphabet <- rep(alphabet, nrow(freq))
    }
    if (!"alphabet" %in% names(freq) || all(is.na(freq$alphabet)))
      ggchord_stop("geom_logo(): specify alphabet = 'DNA', 'RNA', or 'AA'")
    ggchord_logo_frequencies(freq, method == "count" || correction)
  } else {
    cells <- if (inherits(alignment, "ggchord_alignment")) alignment_cells(alignment) else as.data.frame(alignment)
    if (!is.null(alphabet)) {
      if ("alphabet" %in% names(cells) && any(!is.na(cells$alphabet) & cells$alphabet != alphabet))
        ggchord_stop("geom_logo(): alphabet parameter conflicts with cell table")
      cells$alphabet <- rep(alphabet, nrow(cells))
    }
    if (!"alphabet" %in% names(cells) || all(is.na(cells$alphabet)))
      ggchord_stop("geom_logo(): specify alphabet = 'DNA', 'RNA', or 'AA'")
    alignment_frequencies(cells, gap_chars = gap_chars, require_alignment_id = FALSE)
  }
  if (!nrow(x)) {
    x$height <- x$ymin <- x$ymax <- numeric()
    attr(x, "min_height") <- 0
    attr(x, "max_height") <- 1
    return(x)
  }
  index <- match(x$column, unique(x$column))
  p <- replace(x$frequency, is.na(x$frequency), 0)
  if (method == "bits") {
    k <- length(ggchord_canonical_letters(as.character(x$alphabet[1L])))
    entropy <- -as.numeric(rowsum(p * log2(replace(p, p == 0, 1)), index, reorder = FALSE))
    information <- ggchord_information(entropy[index], k, x$n_canonical, correction)
    x$height <- p * information
    limit <- log2(k)
  } else if (method == "count") {
    x$height <- x$count
    limit <- max(1, x$n_canonical)
  } else {
    x$height <- p
    limit <- 1
  }
  # Smallest letter at the base. Ties use a stable alphabetic order.
  x <- x[order(index, x$height, x$letter, method = "radix"), , drop = FALSE]
  x$ymax <- stats::ave(x$height, x$column, FUN = cumsum)
  x$ymin <- x$ymax - x$height
  rownames(x) <- NULL
  attr(x, "min_height") <- 0
  attr(x, "max_height") <- limit
  x
}

# Original, unit-square outlines. Each glyph has one outer path and, where
# needed, one counter. Stretching both paths preserves the exact data height
# independently of device fonts, font metrics and output resolution.
ggchord_logo_paths <- local({
  outline <- function(...) matrix(c(...), ncol = 2L, byrow = TRUE)
  arc <- function(cx, cy, rx, ry, from, to) {
    theta <- seq(from, to, length.out = 33L) * pi / 180
    cbind(cx + rx * cos(theta), cy + ry * sin(theta))
  }
  bowl <- function(tail) rbind(outline(0,0, 0,100),
    arc(61,68,39,32,90,-90), tail)
  eyes <- rbind(outline(24,55, 24,81), arc(59,68,16,13,90,-90))
  glyph <- list(
    A = list(outline(0,0, 36,100, 64,100, 100,0, 74,0, 68,19, 32,19, 26,0),
      outline(38,38, 50,76, 62,38)),
    C = list(rbind(arc(50,50,50,50,36,324), arc(50,50,26,31,324,36))),
    D = list(rbind(outline(0,0, 0,100), arc(46,50,54,50,90,-90)),
      rbind(outline(25,20, 25,80), arc(44,50,30,30,90,-90))),
    E = list(outline(0,0, 0,100, 100,100, 100,80, 26,80, 26,60, 89,60,
      89,41, 26,41, 26,20, 100,20, 100,0)),
    F = list(outline(0,0, 0,100, 100,100, 100,80, 26,80, 26,59, 88,59,
      88,39, 26,39, 26,0)),
    G = list(rbind(arc(50,50,50,50,37,315), outline(100,14, 100,54, 50,54,
      50,36, 76,36, 76,29), arc(50,50,26,31,309,37))),
    H = list(outline(0,0, 0,100, 25,100, 25,61, 75,61, 75,100, 100,100,
      100,0, 75,0, 75,40, 25,40, 25,0)),
    I = list(outline(0,0, 0,20, 36,20, 36,80, 0,80, 0,100, 100,100,
      100,80, 64,80, 64,20, 100,20, 100,0)),
    K = list(outline(0,0, 0,100, 25,100, 25,59, 69,100, 100,100, 55,56,
      100,0, 68,0, 38,40, 25,28, 25,0)),
    L = list(outline(0,0, 0,100, 26,100, 26,21, 100,21, 100,0)),
    M = list(outline(0,0, 0,100, 29,100, 50,43, 71,100, 100,100, 100,0,
      78,0, 78,65, 59,10, 41,10, 22,65, 22,0)),
    N = list(outline(0,0, 0,100, 25,100, 76,36, 76,100, 100,100, 100,0,
      75,0, 24,64, 24,0)),
    P = list(bowl(outline(24,36, 24,0)), eyes),
    Q = list(rbind(arc(50,53,50,47,296,661), outline(100,0, 73,0)),
      rbind(arc(50,53,26,28,308,652), outline(48,43, 64,43))),
    R = list(bowl(outline(71,37, 100,0, 71,0, 46,36, 24,36, 24,0)), eyes),
    S = list(outline(1,29, 25,29, 28,22, 38,18, 53,17, 68,19, 75,24, 75,30,
      69,35, 57,38, 29,43, 15,48, 6,56, 2,66, 3,77, 9,87, 21,95, 34,99,
      51,100, 69,99, 83,94, 93,86, 98,73, 73,73, 68,80, 60,82, 48,83,
      34,81, 27,76, 27,70, 32,65, 44,62, 72,57, 86,52, 96,43, 100,32,
      99,21, 93,12, 83,5, 69,1, 50,0, 31,1, 16,6, 6,15)),
    T = list(outline(0,100, 100,100, 100,79, 63,79, 63,0, 37,0, 37,79, 0,79)),
    U = list(rbind(outline(0,100), arc(50,38,50,38,180,360),
      outline(100,100, 75,100), arc(50,38,25,18,360,180), outline(25,100))),
    V = list(outline(0,100, 27,100, 50,29, 73,100, 100,100, 64,0, 36,0)),
    W = list(outline(0,100, 23,100, 33,36, 43,100, 57,100, 67,36, 77,100,
      100,100, 80,0, 57,0, 50,47, 43,0, 20,0)),
    Y = list(outline(0,100, 29,100, 50,62, 71,100, 100,100, 63,40, 63,0,
      37,0, 37,40))
  )
  lapply(glyph, function(parts) {
    xy <- do.call(rbind, parts)
    xy <- sweep(xy, 2L, apply(xy, 2L, min), "-")
    xy <- sweep(xy, 2L, apply(xy, 2L, max), "/")
    list(xy = xy, sizes = vapply(parts, nrow, integer(1)))
  })
})

ggchord_grid_logo_grob <- function(letter, xmin, xmax, ymin, ymax, fill, alpha = NA_real_) {
  if (!length(letter)) return(nullGrob())
  select <- which(is.finite(ymin) & is.finite(ymax) & ymin != ymax)
  if (!length(select)) return(nullGrob())
  paths <- ggchord_logo_paths[toupper(letter[select])]
  if (any(vapply(paths, is.null, logical(1)))) ggchord_stop("Unknown logo letter")
  xy <- do.call(rbind, lapply(paths, "[[", "xy"))
  sizes <- vapply(paths, function(g) nrow(g$xy), integer(1))
  at <- rep(select, sizes)
  ink <- scales::alpha(fill, alpha)
  grid::pathGrob(
    x = xmin[at] + (xmax[at] - xmin[at]) * xy[, 1L],
    y = ymin[at] + (ymax[at] - ymin[at]) * xy[, 2L],
    id.lengths = unlist(lapply(paths, "[[", "sizes"), use.names = FALSE),
    pathId.lengths = sizes, rule = "evenodd",
    gp = gpar(col = NA, fill = rep_len(ink, length(letter))[select]))
}
#' Draw a sequence logo in each grid block
#'
#' Use an existing alignment or supply one row per column and standard
#' letter with `column`, `letter`, `alphabet` and `frequency`. Columns with
#' observations sum to one. Counts and correction require `count` or
#' `n_canonical`. Gaps, ambiguous letters and stops are excluded.
#' Explicitly unaligned [as_ggchord_grid()] tables are rejected; convert them
#' with [as_ggchord_alignment()] or supply a precomputed frequency table.
#' @param mapping Visual aesthetics. Fill defaults to the letter.
#' @param data An alignment cell table, a frequency table, or a data function. The
#'   default derives frequencies from the full registered alignment, before any display selection.
#' @param method Stack glyphs by `"probability"`, `"count"`, information
#'   in `"bits"` (uniform background), or precomputed signed `"weight"` values
#'   supplied via a `weight` column (positive weights stack above zero and
#'   negative weights stack below zero). Weight logos draw the zero baseline
#'   across each run of declared visible columns, including columns with zero
#'   weight and wholly nonnegative or all-zero logos.
#' @param correction For bits, subtract the small-sample term
#'   `(K - 1) / (2 * log(2) * n_canonical)` before flooring at zero.
#' @param alphabet Optional symbol alphabet (`"DNA"`, `"RNA"`, or `"AA"`).
#'   Required when not already carried by the alignment or cell table.
#' @param gap_chars Single-character gap symbols excluded from residue counts.
#' @param ... Fixed visual parameters such as fill and alpha.
#' @inheritParams geom_grid
#' @return A glyph layer for [coord_grid()].
#' @export
#' @examples
#' alignment <- as_ggchord_alignment(c(A = "ACG", B = "ATG"), "DNA")
#' ggchord(alignment) +
#'   geom_grid() +
#'   geom_logo(method = "bits") +
#'   coord_grid()
geom_logo <- function(mapping = NULL, data = NULL, ..., method = "probability",
    correction = FALSE, alphabet = NULL, gap_chars = c("-", "."), na.rm = FALSE,
    show.legend = NA, inherit.aes = FALSE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "alpha")
  method <- ggchord_match_choice(method, c("probability", "count", "bits", "weight"), "method")
  ggchord_check_correction(correction)
  if (!is.null(alphabet))
    alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  gap_chars <- ggchord_validate_gap_chars(gap_chars, "geom_logo()")
  if (inherits(data, "ggchord_alignment")) data <- alignment_cells(data)
  if (!is.null(data) && !is.data.frame(data) && !is.function(data) && !rlang::is_formula(data))
    ggchord_stop("Supply a prepared cell table, ggchord_alignment, or a data function")
  mapping <- ggchord_local_mapping(mapping, character(), "geom_logo()") %||% aes()
  if ("alphabet" %in% names(mapping))
    ggchord_stop("geom_logo(): pass alphabet as a layer parameter (alphabet = ...), not inside aes()")
  if ("alignment_id" %in% names(mapping))
    ggchord_stop("geom_logo(): alignment_id is not an aesthetic")
  roles <- intersect(names(mapping), c("seq_id", "pos", "letter", "instance_id", "source_pos",
    "strand", "frequency", "count", "n_canonical", "weight"))
  address <- mapping[roles]
  mapping[roles] <- NULL
  ggchord_fixed_conflict(mapping, names(list(...)), "geom_logo()")
  if (is.null(mapping$fill)) mapping$fill <- quo(letter)
  dots <- list(...)
  for (field in c("xmin", "xmax", "ymin", "ymax", "label"))
    if (field %in% c(names(mapping), names(dots)))
      ggchord_stop("geom_logo(): ", field, " comes from the frequency table")
  defaults <- aes(xmin = .grid_xmin, xmax = .grid_xmax, ymin = .grid_ymin,
    ymax = .grid_ymax, label = letter)
  for (field in names(defaults)) mapping[[field]] <- defaults[[field]]
  if ("fill" %in% names(dots)) mapping$fill <- NULL
  layer <- ggplot2::layer(mapping = mapping, data = data, geom = GeomGridLogo,
    stat = "identity", position = "identity", show.legend = show.legend,
    inherit.aes = inherit.aes, params = c(list(na.rm = na.rm), dots))
  layer$ggchord_address <- address
  layer$grid_logo <- list(method = method, correction = correction,
    alphabet = alphabet, gap_chars = gap_chars)
  layer$ggchord_layer_id <- ggchord_declared_id(id)
  layer
}

GeomGridLogo <- ggproto("GeomGridLogo", ggplot2::Geom,
  required_aes = c("xmin", "xmax", "ymin", "ymax", "label"),
  default_aes = ggplot2::aes(fill = "grey20", alpha = NA_real_),
  draw_key = function(data, params, size) {
    # ggplot2 4.0.0 only reads the colour fallback of draw_key_rect().
    # Keep its full, borderless key and alpha rather than substituting a polygon.
    if (!is.na(data$fill %||% NA)) {
      data$colour <- data$fill
      data$fill <- NA
    }
    ggplot2::draw_key_rect(data, params, size)
  },
  draw_panel = function(data, panel_params, coord, na.rm = FALSE, zero_lines = NULL) {
    if (!inherits(coord, "CoordGrid")) ggchord_stop("geom_logo(): use coord_grid()")
    glyphs <- if (nrow(data)) {
      projected <- coord$transform(data, panel_params)
      ggchord_grid_logo_grob(projected$label, projected$xmin, projected$xmax,
        projected$ymin, projected$ymax, projected$fill, projected$alpha)
    } else grid::nullGrob()
    if (is.data.frame(zero_lines) && nrow(zero_lines)) {
      zp <- coord$transform(zero_lines, panel_params)
      baseline <- grid::segmentsGrob(
        x0 = zp$x, y0 = zp$y, x1 = zp$xend, y1 = zp$yend,
        gp = grid::gpar(col = "#64748B", lwd = 0.8)
      )
      return(grid::grobTree(baseline, glyphs))
    }
    glyphs
  })
