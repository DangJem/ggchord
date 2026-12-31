#' Format genomic base-pair positions and scale lengths
#'
#' Returns a labelling function compatible with [scale_seq_continuous()],
#' [annotation_seq_scalebar()], and standard ggplot2 continuous axes.
#'
#' @param unit Unit policy: `"auto"` chooses `"bp"`, `"kb"`, `"Mb"`, or `"Gb"`
#'   per value magnitude, or force a fixed unit (`"bp"`, `"kb"`, `"Mb"`, `"Gb"`).
#' @param accuracy Optional rounding increment in the displayed unit (for
#'   example `0.1` or `1`). When `NULL`, trailing fractional zeros are trimmed.
#' @param big.mark Thousands separator passed to [format()].
#' @param space Separator between the number and unit suffix (default `" "`).
#' @return A function taking a numeric vector and returning formatted character
#'   labels.
#' @export
#' @examples
#' fmt <- label_bp()
#' fmt(c(0, 500, 1000, 250000, 1.5e6, 2e9))
#'
#' fmt_kb <- label_bp(unit = "kb", accuracy = 0.1)
#' fmt_kb(c(0, 1250, 50000))
label_bp <- function(unit = c("auto", "bp", "kb", "Mb", "Gb"), accuracy = NULL,
                     big.mark = ",", space = " ") {
  ggchord_check_argument_names(sys.call(), sys.function())
  unit <- ggchord_match_arg(unit)
  if (!is.null(accuracy) && (!is.numeric(accuracy) || length(accuracy) != 1L ||
      !is.finite(accuracy) || accuracy <= 0)) {
    ggchord_stop("label_bp(): accuracy must be NULL or a positive finite scalar")
  }
  if (!is.character(big.mark) || length(big.mark) != 1L || is.na(big.mark)) {
    ggchord_stop("label_bp(): big.mark must be a single character string")
  }
  if (!is.character(space) || length(space) != 1L || is.na(space)) {
    ggchord_stop("label_bp(): space must be a single character string")
  }
  divisors <- c(bp = 1, kb = 1e3, Mb = 1e6, Gb = 1e9)
  function(x) {
    if (!length(x)) return(character(0))
    if (!is.numeric(x)) ggchord_stop("label_bp(): breaks must be numeric")
    out <- rep(NA_character_, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    vals <- x[ok]
    mag <- if (is.null(accuracy)) abs(round(vals, 6)) else abs(vals)
    chosen <- if (identical(unit, "auto")) {
      ifelse(mag >= 1e9, "Gb",
        ifelse(mag >= 1e6, "Mb",
          ifelse(mag >= 1e3, "kb", "bp")))
    } else {
      rep(unit, length(vals))
    }
    scaled <- vals / unname(divisors[chosen])
    if (!is.null(accuracy)) {
      scaled <- round(scaled / accuracy) * accuracy
      if (identical(unit, "auto")) {
        ladder <- c("bp", "kb", "Mb", "Gb")
        step_up <- abs(scaled) >= 1000 & chosen != "Gb"
        while (any(step_up)) {
          nxt <- ladder[match(chosen[step_up], ladder) + 1L]
          chosen[step_up] <- nxt
          scaled[step_up] <- round((vals[step_up] / unname(divisors[nxt])) / accuracy) * accuracy
          step_up <- abs(scaled) >= 1000 & chosen != "Gb"
        }
      }
      digits <- max(0L, ceiling(-log10(accuracy) - 1e-12))
      num_str <- formatC(scaled, format = "f", digits = digits, big.mark = big.mark)
    } else {
      num_str <- vapply(scaled, function(v) {
        s <- format(round(v, 6), big.mark = big.mark, scientific = FALSE, trim = TRUE)
        if (grepl("\\.", s)) s <- sub("\\.?0+$", "", s)
        s
      }, character(1))
    }
    formatted <- paste0(num_str, space, chosen)
    if (identical(unit, "auto")) {
      formatted[vals == 0] <- "0"
    }
    out[ok] <- formatted
    out
  }
}
