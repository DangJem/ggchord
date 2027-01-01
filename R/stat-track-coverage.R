#' Summarise interval coverage in sequence windows
#'
#' Each window uses inclusive, one-based endpoints in the reference sequence's
#' bp or aa units. Omitted interval/window units inherit that reference. A
#' discrete input style can form groups; use `aes(group = ...)` to choose them
#' explicitly or `aes(fill = after_stat(coverage))` to colour the pooled result.
#' Fixing a layer's fill also removes its inherited fill mapping before grouping.
#' Fixed-scale sample facets compute each observed series independently.
#' Give sample columns names distinct from statistical and geometry fields.
#' `after_stat()` expressions then see all statistical rows in the layer.
#' @inheritParams geom_track
#' @param mapping Grouping and visual mappings. Use `aes(y = after_stat(mean_depth))`
#'   for depth instead of union coverage, or `aes(fill = after_stat(coverage))`
#'   to colour a full-band interval.
#' @param data A table with `seq_id`, `start` and `end`, or a function that
#'   returns such a table. Each row supplies an inclusive source interval.
#' @param geom Track geometry, e.g. `"track_col"`, `"track_line"`, or
#'   `"track_interval"` for a full-band interval coloured by a window
#'   statistic. `"track_tile"` instead uses a numerical height.
#' @param position Uses `"identity"` by default. `NULL` or
#'   [ggplot2::position_identity()] also uses identity placement. Facet by
#'   group to compare coverage fractions when groups cover the same positions.
#' @param windows A data frame of `seq_id`, `start`, `end` and optional unique
#'   `window_id` and `domain_type`. Windows may overlap. Each independently
#'   records its contributing interval rows. Window coordinates refer to the
#'   input reference, including the local coordinates of a focused reference.
#' @param binwidth A positive whole number of sequence units, starting at 1.
#'   Supply exactly one of `binwidth` and `windows`.
#' @param bounds Use `"error"` (default) to reject source intervals that extend
#'   outside their reference, or `"clip"` to count only the part inside the
#'   reference. Explicit windows must lie within their reference in either mode.
#' @param empty_domain Policy for each registered reference in a panel with no
#'   input intervals. `"zero"` (default) reports zero counts, `"na"` reports
#'   missing measurements, and `"drop"` omits those windows. Discrete style
#'   mappings still group observed intervals. With `"zero"` or `"na"`, an
#'   empty reference contributes one series per panel with missing input
#'   styles and no source members. With an explicit `group` mapping or fixed
#'   `group`, only observed groups are reported.
#' @param ... Track geometry parameters, including fixed styles.
#' @return A track layer. Exported statistics include `window_id`, local
#'   `window_start` and `window_end`, original `source_seq_id`, `source_start`,
#'   `source_end`, `domain_type`, the actual window length `denominator`, and
#'   `domain_status` (`"observed"`, `"zero"`, or `"missing"`).
#'   `covered` counts the interval union, `depth_sum` counts overlapping
#'   lengths with multiplicity, and `source_rows` indexes the layer source
#'   table. Dividing the two counts by `denominator` gives `coverage` and
#'   `mean_depth`. Windows without a hit in an observed group have zero counts.
#' @export
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' intervals <- genes[c("seq_id", "start", "end")]
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) + geom_seq() +
#'   layout_track("coverage", thickness = 5) +
#'   stat_coverage(
#'     aes(seq_id = seq_id, start = start, end = end),
#'     data = intervals, binwidth = 100, track = "coverage"
#'   ) +
#'   scale_y_continuous(limits = c(0, 1),
#'                     labels = scales::label_percent()) +
#'   coord_collinear()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_track_line(
#'     aes(seq_id = seq_id, start = start, end = end, y = after_stat(mean_depth)),
#'     data = intervals, stat = "coverage", binwidth = 100
#'   ) +
#'   coord_collinear()
stat_coverage <- function(mapping = NULL, data = NULL, geom = "track_col",
    position = "identity", ..., binwidth = NULL, windows = NULL, bounds = "error",
    empty_domain = "zero", track = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (!is.character(geom) || length(geom) != 1L || !startsWith(geom, "track_"))
    ggchord_stop("stat_coverage(): choose a compatible track geometry")
  empty_domain <- ggchord_match_arg(empty_domain, c("zero", "na", "drop"))
  geom_track(mapping, data, geom = sub("^track_", "", geom), stat = "coverage",
    position = position, track = track, ..., binwidth = binwidth, windows = windows,
    bounds = bounds, empty_domain = empty_domain, na.rm = na.rm,
    show.legend = show.legend, inherit.aes = inherit.aes, id = id)
}

ggchord_coverage_grid <- function(sequences, binwidth, windows, observed) {
  dom_map <- ggchord_domain_types(sequences, "stat_coverage()")
  w_map <- ggchord_cell_widths(sequences, "stat_coverage()")
  if (is.null(windows)) {
    parts <- lapply(observed, function(i) {
      sid <- as.character(sequences$seq_id[i])
      L <- sequences$length[i]
      w <- unname(w_map[sid])
      if (w == 1) {
        if (binwidth < 1 || binwidth != floor(binwidth))
          ggchord_stop("Coverage on cell-domain sequences requires positive whole binwidth")
        start <- as.double(seq(1, L, by = binwidth))
        end <- pmin(start + binwidth - 1, L)
      } else {
        start <- as.double(seq(0, L, by = binwidth))
        if (length(start) > 1L && tail(start, 1L) >= L) start <- start[-length(start)]
        end <- pmin(start + binwidth, L)
      }
      data.frame(seq_id = sid, start = start, end = end, stringsAsFactors = FALSE)
    })
    windows <- ggchord_rbind_fill(parts)
    if (is.null(windows)) windows <- data.frame(seq_id = character(), start = numeric(), end = numeric())
  }
  ggchord_require_columns(windows, c("seq_id", "start", "end"), "Coverage windows")
  ggchord_check_interval_domain(windows, dom_map, "Coverage windows")
  index <- match(windows$seq_id, sequences$seq_id)
  if (anyNA(index)) ggchord_stop("Coverage windows contain an unknown reference accession in seq_id",
    ggchord_input_rows(is.na(index)))
  w_row <- unname(w_map[as.character(windows$seq_id)])
  is_pt_row <- w_row == 0
  for (key in c("start", "end")) {
    value <- windows[[key]]
    bad <- if (is.numeric(value)) {
      !is.finite(value) | (!is_pt_row & value != floor(value))
    } else rep(TRUE, nrow(windows))
    if (!is.numeric(value) || any(bad))
      ggchord_stop("Coverage windows require valid ", key, " coordinates for each sequence domain", ggchord_input_rows(bad))
  }
  bad <- ifelse(
    is_pt_row,
    windows$start < 0 | windows$start >= windows$end | windows$end > sequences$length[index],
    windows$start < 1 | windows$start > windows$end | windows$end > sequences$length[index]
  )
  if (any(bad)) ggchord_stop("Coverage windows must lie within each sequence reference domain", ggchord_input_rows(bad))
  start <- as.double(windows$start)
  end <- as.double(windows$end)
  source <- ggchord_focus_source(sequences)
  id <- if (!is.null(windows$window_id)) as.character(windows$window_id) else
    if (length(start)) paste(windows$seq_id, start, end, sep = ":") else character()
  bad <- is.na(id) | !nzchar(id) | duplicated(id) | duplicated(id, fromLast = TRUE)
  if (any(bad)) ggchord_stop("Coverage windows need unique non-missing window_id values", ggchord_input_rows(bad))
  grid <- data.frame(window_id = id, window_start = start, window_end = end,
    source_seq_id = source$seq_id[index], source_start = source$origin[index] + start - w_row,
    source_end = source$origin[index] + end - w_row,
    domain_type = unname(dom_map[as.character(windows$seq_id)]),
    cell_width = w_row,
    denominator = end - start + w_row, stringsAsFactors = FALSE)
  split(grid, factor(index, levels = seq_len(nrow(sequences))))
}

ggchord_coverage_windows <- function(data, grid, empty_domain = "zero") {
  w <- if ("cell_width" %in% names(grid) && nrow(grid)) grid$cell_width[1L] else 1
  sentinel_only <- nrow(data) > 0L && all(data$.ggchord_source_index == 0L)
  if (sentinel_only) {
    grid$xmin <- grid$window_start - w
    grid$xmax <- grid$window_end
    grid$x <- (grid$xmin + grid$xmax) / 2
    grid$start <- grid$window_start
    grid$end <- grid$window_end
    grid$width <- grid$denominator
    is_na <- identical(empty_domain, "na")
    fill_num <- if (is_na) NA_real_ else 0
    grid$covered <- rep(fill_num, nrow(grid))
    grid$depth_sum <- rep(fill_num, nrow(grid))
    grid$coverage <- rep(fill_num, nrow(grid))
    grid$mean_depth <- rep(fill_num, nrow(grid))
    grid$n_interval <- rep(if (is_na) NA_integer_ else 0L, nrow(grid))
    grid$domain_status <- rep(if (is_na) "missing" else "zero", nrow(grid))
    grid$.ggchord_group_rows <- I(vector("list", nrow(grid)))
    return(grid)
  }
  ord <- order(data$xmin, method = "radix")
  left <- data$xmin[ord]
  right <- data$xmax[ord]
  pairs <- ggchord_interval_overlap_pairs(left, right, grid$window_start, grid$window_end)
  n_win <- nrow(grid)
  intersections <- vector("list", n_win)
  if (length(pairs$window)) {
    pw_ord <- order(pairs$window, pairs$input, method = "radix")
    pw <- pairs$window[pw_ord]
    pi <- pairs$input[pw_ord]
    sp <- split(pi, pw)
    intersections[as.integer(names(sp))] <- sp
  }
  hits <- vector("list", n_win)
  covered <- depth_sum <- numeric(n_win)
  for (j in seq_len(n_win)) {
    i <- intersections[[j]]
    if (is.null(i) || !length(i)) next
    member <- data$.ggchord_source_index[ord[i]]
    a <- pmax(left[i], grid$window_start[j])
    b <- pmin(right[i], grid$window_end[j])
    eff_len <- b - a + w
    keep_hit <- eff_len > 0
    if (!any(keep_hit)) next
    i <- i[keep_hit]; member <- member[keep_hit]; a <- a[keep_hit]; b <- b[keep_hit]
    hits[[j]] <- sort(unique(member[!is.na(member)]))
    # Ordinary intervals contribute their clipped lengths directly. Only
    # multiple segments belonging to one observation need a second union.
    repeated <- duplicated(member) | duplicated(member, fromLast = TRUE)
    single <- !repeated & !is.na(member)
    depth_sum[j] <- sum(pmax(0, b[single] - a[single] + w))
    if (any(repeated)) {
      part_groups <- split(which(repeated), member[repeated])
      depth_sum[j] <- depth_sum[j] + sum(vapply(part_groups, function(at) {
        aa <- a[at]; bb <- b[at]
        sum(pmax(0, bb - pmax(aa - w, c(aa[1L] - w, head(cummax(bb), -1L)))))
      }, numeric(1)))
    }
    previous_end <- c(a[1L] - w, head(cummax(b), -1L))
    covered[j] <- sum(pmax(0, b - pmax(a - w, previous_end)))
  }
  grid$xmin <- grid$window_start - w
  grid$xmax <- grid$window_end
  grid$x <- (grid$xmin + grid$xmax) / 2
  grid$start <- grid$window_start
  grid$end <- grid$window_end
  grid$width <- grid$denominator
  grid$covered <- covered
  grid$depth_sum <- depth_sum
  grid$coverage <- covered / grid$denominator
  grid$mean_depth <- depth_sum / grid$denominator
  grid$n_interval <- lengths(hits)
  grid$domain_status <- rep("observed", nrow(grid))
  grid$.ggchord_group_rows <- I(hits)
  grid
}

StatGgchordCoverage <- ggproto("StatGgchordCoverage", ggplot2::Stat,
  required_aes = c("xmin", "xmax", ".ggchord_source_index", ".ggchord_reference"),
  dropped_aes = c("xmin", "xmax", ".ggchord_source_index", ".ggchord_reference"),
  default_aes = ggplot2::aes(y = after_stat(coverage)),
  compute_group = function(data, scales, window_grid, empty_domain = "zero") {
    ggchord_coverage_windows(data, window_grid[[data$.ggchord_reference[1L]]], empty_domain = empty_domain)
  })

ggchord_coverage_input <- function(input, mapping, sequences, bounds, index) {
  raw <- input
  is_pt_seq <- ggchord_cell_width(sequences$seq_id, sequences) == 0
  bad <- ifelse(
    is_pt_seq,
    !is.finite(sequences$length) | sequences$length <= 0,
    !is.finite(sequences$length) | sequences$length < 1 | sequences$length != floor(sequences$length)
  )
  if (any(bad)) ggchord_stop("Coverage requires valid positive sequence lengths in the reference table",
    ggchord_input_rows(bad))
  is_pt_row <- is_pt_seq[index]
  for (name in c("start", "end")) {
    q <- mapping[[name]]
    if (is.null(q)) ggchord_require_columns(raw, name, "geom_track(stat='coverage')")
    if (ggchord_has_stage(q)) ggchord_stop("Coverage endpoints must be available before statistics")
    value <- if (is.null(q)) input[[name]] else ggchord_eval_input_mapping(name, q, input, "Coverage intervals")
    if (is.character(value) || is.factor(value)) value <- suppressWarnings(as.numeric(as.character(value)))
    if (!length(value) %in% c(1L, nrow(raw)))
      ggchord_stop("Coverage ", name, " must supply one coordinate per interval (got ",
        length(value), " for ", nrow(raw), " rows)")
    value <- rep_len(value, nrow(raw))
    bad <- if (is.numeric(value)) {
      !is.finite(value) | (!is_pt_row & value != floor(value))
    } else rep(TRUE, nrow(raw))
    if (!is.numeric(value) || any(bad)) ggchord_stop("Coverage ", name,
      " must supply valid coordinates for each interval", ggchord_input_rows(bad))
    raw[[paste0(".coverage_", name)]] <- as.double(value)
  }
  bad <- raw$.coverage_start > raw$.coverage_end
  if (any(bad)) ggchord_stop("Coverage requires start <= end; split origin-crossing intervals before aggregation",
    ggchord_input_rows(bad))
  min_pos <- ifelse(is_pt_row, 0, 1)
  bad <- raw$.coverage_start < min_pos | raw$.coverage_end > sequences$length[index]
  if (bounds == "error" && any(bad))
    ggchord_stop("Coverage interval outside sequence length in start/end; use bounds='clip' to intersect it with the sequence",
      ggchord_input_rows(bad))
  raw
}
