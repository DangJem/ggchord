interval_recip_overlap <- function(a1, a2, b1, b2, width = 1) {
  lo <- max(min(a1, a2), min(b1, b2))
  hi <- min(max(a1, a2), max(b1, b2))
  if (hi < lo) return(0)
  ovl <- hi - lo + width
  denom <- max(abs(a2 - a1) + width, abs(b2 - b1) + width)
  # Equal zero-width point intervals describe the same source position.
  if (denom == 0) return(1)
  ovl / denom
}

#' @export
print.ggchord_validation <- function(x, ...) {

  cat(sprintf("ggchord data validation: %s (%d errors, %d warnings)\n",
    if (x$valid) "valid" else "invalid", x$summary[["errors"]], x$summary[["warnings"]]))
  if (nrow(x$issues)) print(x$issues, row.names = FALSE)
  invisible(x)
}

#' @export
summary.ggchord_validation <- function(object, ...) {

  object$summary
}

#' @export
as.data.frame.ggchord_validation <- function(x, row.names = NULL, optional = FALSE, ...) {

  x$issues
}
