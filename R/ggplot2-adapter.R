# Internal boundary for the private ggplot2 operations that must agree with
# GeomText and StatBin. Resolve lazily: unrelated graphics remain available
# if a future ggplot2 version changes one of these private contracts.
ggchord_ggplot2_private <- function(name) {
  required <- switch(name,
    compute_just = c("just", "a", "b", "angle"),
    compute_bins = c("x", "scale", "breaks", "binwidth", "bins", "center", "boundary", "closed"),
    bin_cut = c("x", "bins"),
    ggchord_stop("Internal error: unregistered ggplot2 adapter ", name))
  fn <- get0(name, envir = asNamespace("ggplot2"), inherits = FALSE, mode = "function")
  if (is.null(fn) || !all(required %in% names(formals(fn))))
    ggchord_stop("Unsupported private ggplot2 interface '", name, "' in ggplot2 ",
      as.character(utils::packageVersion("ggplot2")),
      ". Use a verified ggplot2 version or report this compatibility issue.")
  fn
}
