#' Format numeric positions and lengths with units
#'
#' Returns a labelling function compatible with [scale_seq_continuous()],
#' [annotation_seq_scalebar()], and standard ggplot2 continuous axes.
#'
#' @param unit Either a single base unit string (for example `"cM"`, `"aa"`,
#'   `"bp"`, `"m"`, or `""`) or a named positive numeric vector defining a
#'   custom unit ladder in source units (for example
#'   `c(bp = 1, kb = 1e3, Mb = 1e6, Gb = 1e9)` or `c(Mb = 1e6)`).
#' @param prefix SI magnitude prefix policy when `unit` is a single character
#'   string: `"none"` (default, no scaling), `"auto"` (automatic `""`, `"k"`,
#'   `"M"`, `"G"`, `"T"` scaling), or a fixed SI prefix (`"k"`, `"M"`, `"G"`,
#'   `"T"`).
#' @param accuracy Optional rounding increment in the displayed unit (for
#'   example `0.1` or `1`). When `NULL`, trailing fractional zeros are trimmed.
#' @param big.mark Thousands separator passed to [format()].
#' @param space Separator between the number and unit suffix (default `" "`).
#' @return A function taking a numeric vector and returning formatted character
#'   labels.
#' @export
#' @examples
#' # Fixed unit without scaling
#' label_unit("cM")(c(0, 12.5, 120))
#' label_unit("aa")(c(1, 350, 3418))
#'
#' # Automatic SI prefixes on any base unit
#' label_unit("bp", prefix = "auto")(c(0, 500, 1000, 1.5e6, 2e9))
#'
#' # Custom unit ladder (e.g. genomics bp/kb/Mb/Gb shorthand or time)
#' fmt_bp <- label_unit(c(bp = 1, kb = 1e3, Mb = 1e6, Gb = 1e9))
#' fmt_bp(c(0, 500, 1000, 250000, 1.5e6, 2e9))
#'
#' # Single fixed scaled unit with explicit rounding accuracy
#' label_unit(c(kb = 1e3), accuracy = 0.1)(c(0, 1250, 50000))
label_unit <- function(unit = "", prefix = c("none", "auto", "k", "M", "G", "T"),
                       accuracy = NULL, big.mark = ",", space = " ") {
  ggchord_check_argument_names(sys.call(), sys.function())
  prefix_supplied <- !missing(prefix)
  prefix <- ggchord_match_arg(prefix)
  if (!is.null(accuracy) && (!is.numeric(accuracy) || length(accuracy) != 1L ||
      !is.finite(accuracy) || accuracy <= 0)) {
    ggchord_stop("label_unit(): accuracy must be NULL or a positive finite scalar")
  }
  if (!is.character(big.mark) || length(big.mark) != 1L || is.na(big.mark)) {
    ggchord_stop("label_unit(): big.mark must be a single character string")
  }
  if (!is.character(space) || length(space) != 1L || is.na(space)) {
    ggchord_stop("label_unit(): space must be a single character string")
  }

  si_divisors <- c("1" = 1, k = 1e3, M = 1e6, G = 1e9, T = 1e12)
  names(si_divisors)[1L] <- ""

  if (is.character(unit)) {
    if (length(unit) != 1L || is.na(unit)) {
      ggchord_stop("label_unit(): character unit must be a single non-missing string")
    }
    if (identical(prefix, "none")) {
      divisors <- 1
      suffixes <- unit
      multi_tier <- FALSE
    } else if (identical(prefix, "auto")) {
      divisors <- unname(si_divisors)
      suffixes <- paste0(names(si_divisors), unit)
      multi_tier <- TRUE
    } else {
      divisors <- unname(si_divisors[[prefix]])
      suffixes <- paste0(prefix, unit)
      multi_tier <- FALSE
    }
  } else if (is.numeric(unit)) {
    if (prefix_supplied && !identical(prefix, "none")) {
      ggchord_stop("label_unit(): prefix applies only when unit is a single character string")
    }
    nms <- names(unit)
    if (!length(unit) || is.null(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms) ||
        any(!is.finite(unit)) || any(unit <= 0) || anyDuplicated(as.numeric(unit))) {
      ggchord_stop("label_unit(): numeric unit must be a named vector of distinct positive finite divisors")
    }
    ord <- order(as.numeric(unit))
    divisors <- unname(as.numeric(unit[ord]))
    suffixes <- nms[ord]
    multi_tier <- length(divisors) > 1L
  } else {
    ggchord_stop("label_unit(): unit must be a single character string or a named positive numeric vector")
  }

  K <- length(divisors)
  if (!is.null(accuracy)) {
    # The increment can have a fractional mantissa (e.g. .125 or 2.5).
    parts <- strsplit(sprintf("%.14e", accuracy), "e", fixed = TRUE)[[1L]]
    mantissa <- sub("0+$", "", sub("^[^.]+\\.", "", parts[1L]))
    digits <- min(324L, max(0L, nchar(mantissa) - as.integer(parts[2L])))
    round_increment <- function(value) {
      ratio <- value / accuracy
      finite <- is.finite(ratio)
      value[finite] <- round(ratio[finite]) * accuracy
      value
    }
  }
  function(x) {
    if (!length(x)) return(character(0))
    if (!is.numeric(x)) ggchord_stop("label_unit(): breaks must be numeric")
    out <- rep(NA_character_, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    vals <- as.numeric(x[ok])
    if (multi_tier) {
      mag <- abs(vals)
      idx <- pmax(1L, findInterval(mag, divisors))
    } else {
      idx <- rep.int(1L, length(vals))
    }
    scaled <- vals / divisors[idx]
    if (!is.null(accuracy)) {
      scaled <- round_increment(scaled)
      if (multi_tier && K > 1L) {
        repeat {
          step_up <- idx < K & (abs(scaled) * divisors[idx] >= divisors[pmin(K, idx + 1L)] * (1 - 1e-12))
          if (!any(step_up)) break
          idx[step_up] <- idx[step_up] + 1L
          scaled[step_up] <- round_increment(vals[step_up] / divisors[idx[step_up]])
        }
      }
      scaled[scaled == 0] <- 0
      num_str <- formatC(scaled, format = "f", digits = digits, big.mark = big.mark)
    } else {
      format_auto <- function(sig_digits) {
        sc <- signif(vals / divisors[idx], sig_digits)
        cur_idx <- idx
        if (multi_tier && K > 1L) {
          repeat {
            step_up <- cur_idx < K & (abs(sc) * divisors[cur_idx] >= divisors[pmin(K, cur_idx + 1L)] * (1 - 1e-12))
            if (!any(step_up)) break
            cur_idx[step_up] <- cur_idx[step_up] + 1L
            sc[step_up] <- signif(vals[step_up] / divisors[cur_idx[step_up]], sig_digits)
          }
        }
        sc[sc == 0] <- 0
        # Consistent scientific formatting on homogeneous tiny/huge tiers to
        # avoid mid-axis switches (e.g. 5e-7 vs 0.000001), while keeping mixed
        # scale vectors (e.g. 1e-7 alongside 500) readable in fixed notation.
        use_sci <- logical(length(sc))
        for (tier in unique(cur_idx)) {
          at <- which(cur_idx == tier & sc != 0)
          if (!length(at)) next
          av <- abs(sc[at])
          if ((any(av < 1e-6) && all(av < 1e-4)) || (any(av >= 1e15) && all(av >= 1e12))) {
            use_sci[at] <- TRUE
          } else {
            use_sci[at] <- av < 1e-6 | av >= 1e15
          }
        }
        ns <- vapply(seq_along(sc), function(j) {
          v <- sc[j]
          if (v == 0) return("0")
          if (use_sci[j]) {
            return(format(v, digits = sig_digits, scientific = TRUE, trim = TRUE))
          }
          s <- format(v, digits = sig_digits, big.mark = big.mark, scientific = FALSE, trim = TRUE)
          if (grepl("\\.", s)) s <- sub("\\.?0+$", "", s)
          s
        }, character(1))
        list(scaled = sc, idx = cur_idx, num_str = ns)
      }
      # Clean IEEE-754 representation artifacts at 10 sig digits; bump to 15
      # only if distinct input values would otherwise collapse to duplicate labels.
      res <- format_auto(10L)
      if (length(vals) > 1L) {
        uniq_in <- !duplicated(vals)
        if (anyDuplicated(paste0(res$num_str[uniq_in], "|", suffixes[res$idx[uniq_in]]))) {
          res <- format_auto(15L)
        }
      }
      scaled <- res$scaled
      idx <- res$idx
      num_str <- res$num_str
    }
    chosen <- suffixes[idx]
    has_suf <- nzchar(chosen)
    formatted <- ifelse(has_suf, paste0(num_str, space, chosen), num_str)
    # Displayed zero is scale-invariant: format uniformly without a unit suffix
    # across single-tier, multi-tier, and explicit accuracy rounding.
    formatted[scaled == 0] <- if (is.null(accuracy)) "0" else
      formatC(0, format = "f", digits = digits, big.mark = big.mark)
    out[ok] <- formatted
    out
  }
}
