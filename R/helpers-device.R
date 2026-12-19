# Open a private text-measurement device and return its cleanup function.
# dev.off() selects the next open device, not necessarily the device that was
# active before this one. Nested measurement inside a preview must restore the
# preview explicitly, otherwise layout continues on the IDE's smaller device.
ggchord_measurement_device <- function(text = NULL, ...) {
  previous <- dev.cur()
  unicode <- is.null(text) || any(grepl("[^\\x01-\\x7F]", text,
    perl = TRUE), na.rm = TRUE)
  path <- NULL
  opened <- FALSE
  on.exit(if (!opened && !is.null(path)) unlink(path))
  if (!unicode) {
    # Keep the established metrics for ordinary ASCII-only layout requests.
    grDevices::pdf(NULL, ...)
  } else {
    # Base PDF uses single-byte font encodings on some platforms. Its text
    # bounds can fail before drawing a Unicode label such as lacZ-alpha.
    # These devices measure the original string without changing the caller's
    # chosen output device or transliterating its biological annotation.
    path <- tempfile("ggchord-measure-", fileext = ".pdf")
    if (isTRUE(capabilities("aqua"))) {
      grDevices::quartz(type = "pdf", file = path, ...)
    } else if (isTRUE(capabilities("cairo"))) {
      grDevices::cairo_pdf(filename = path, ...)
    } else if (.Platform$OS.type == "windows") {
      path <- sub("[.]pdf$", ".png", path)
      args <- list(...)
      args$filename <- path
      args$width <- args$width %||% 7
      args$height <- args$height %||% 7
      args$units <- "in"
      args$res <- 144
      do.call(grDevices::png, args)
    } else if (requireNamespace("svglite", quietly = TRUE)) {
      path <- sub("[.]pdf$", ".svg", path)
      svglite::svglite(file = path, ...)
    } else if (!is.null(text)) ggchord_stop(
      "Unicode text measurement needs a Unicode-capable graphics device; ",
      "use an R build with Cairo support or install the optional svglite package"
    ) else {
      # Unknown preview contents do not by themselves require an optional
      # backend on a platform where ordinary ASCII PDF measurement works.
      path <- NULL
      grDevices::pdf(NULL, ...)
    }
  }
  owned <- dev.cur()
  opened <- TRUE
  closed <- FALSE
  function() {
    if (closed) return(invisible(NULL))
    closed <<- TRUE
    on.exit({
      if (!is.null(path)) unlink(path)
      if (previous %in% grDevices::dev.list()) grDevices::dev.set(previous)
    })
    if (owned %in% grDevices::dev.list()) grDevices::dev.off(owned)
    invisible(NULL)
  }
}

ggchord_render_text_cache <- function() {
  device <- dev.cur()
  if (device == 1L) return(NULL)
  cache <- new.env(parent = emptyenv())
  cache$device <- device
  cache$values <- new.env(hash = TRUE, parent = emptyenv())
  cache$count <- 0L
  cache
}

# Device text in inches does not depend on the panel's native range. Reuse
# only during one render on its original device, in the root viewport. Every
# measurement below supplies its own size, face, family and line height.
ggchord_measure_inches <- function(text, size, family, face, lineheight, kind,
    measure, extra = NULL) {
  n <- length(text)
  direct <- function() vapply(seq_len(n), measure, numeric(2L))
  cache <- .ggchord_render_state$text_metrics
  if (!n || is.null(cache) || !identical(dev.cur(), cache$device) ||
      !is.null(grid::current.vpPath()) || !is.character(text) || is.object(text) ||
      (!is.null(extra) && (!is.character(extra) || is.object(extra))) ||
      is.object(family) || is.object(face) || is.object(size) || is.object(lineheight))
    return(direct())
  keys <- ggchord_annotation_key(text, extra %||% "", kind, typeof(face), face,
    family, sprintf("%a", size), sprintf("%a", lineheight),
    sprintf("%a", grid::get.gpar("cex")$cex))
  values <- cache$values
  vapply(seq_along(keys), function(i) {
    key <- keys[[i]]
    if (nchar(key, type = "bytes") > 8192L) return(measure(i))
    result <- values[[key]]
    if (is.null(result)) {
      result <- measure(i)
      # Keep transient memory bounded on maps with many unique names.
      if (cache$count < 4096L) {
        values[[key]] <- result
        cache$count <- cache$count + 1L
      }
    }
    result
  }, numeric(2L))
}


ggchord_text_inches <- function(text, size, family, face, lineheight, mode) {
  mode <- rep_len(mode, length(text))
  ggchord_measure_inches(text, size, family, face, lineheight, mode, function(i) {
    label <- switch(mode[i],
      expression = parse(text = text[i]),
      fragment = tryCatch(parse(text = text[i])[[1L]], error = function(e) text[i]),
      text[i])
    grob <- textGrob(label, gp = gpar(fontsize = size[i] * (72.27 / 25.4),
      fontfamily = family[i], fontface = face[i], lineheight = lineheight[i]))
    c(convertWidth(grobWidth(grob), "inches", valueOnly = TRUE),
      convertHeight(grobHeight(grob), "inches", valueOnly = TRUE))
  })
}

# Convert absolute device units without opening a graphics device. Keep the
# names in a flexible parameter so layout can resolve them against instances.
ggchord_physical_mm <- function(value, caller, nonnegative = FALSE) {
  keys <- names(value)
  if (length(keys) && (anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)))
    ggchord_stop(caller, ": expected unique, nonempty keys")
  if (inherits(value, "unit")) {
    conversion <- c(mm = 1, cm = 10, inches = 25.4, points = 25.4 / 72.27,
      picas = 25.4 / 6.0225, bigpts = 25.4 / 72)
    unit_type <- unitType(value)
    if (any(!unit_type %in% names(conversion)))
      ggchord_stop(caller, ": use absolute physical units")
    value <- setNames(as.numeric(value) * unname(conversion[unit_type]), names(value))
  }
  if (is.list(value)) return(lapply(value, ggchord_physical_mm,
    caller = caller, nonnegative = nonnegative))
  if (!is.numeric(value) || !length(value) || any(!is.finite(value)) ||
      (nonnegative && any(value < 0))) ggchord_stop(caller, ": invalid physical size")
  value
}
