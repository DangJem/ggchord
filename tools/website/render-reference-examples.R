# Capture each visible result at the expression that produced it.
args <- commandArgs(trailingOnly = TRUE)
inputs <- jsonlite::fromJSON(args[[1]], simplifyVector = FALSE)
output_dir <- args[[2]]
plot_width <- 1000L
plot_height <- 625L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
build_lib <- Sys.getenv("GGCHORD_BUILD_LIB", "")
if (nzchar(build_lib) && dir.exists(build_lib)) {
  .libPaths(c(build_lib, .libPaths()))
  suppressPackageStartupMessages(library(ggchord))
} else {
  pkgload::load_all(".", export_all = FALSE, attach_testthat = FALSE, quiet = TRUE)
}
initial_search <- search()

highlight <- function(source) {
  markup <- downlit::highlight(source, classes = downlit::classes_pandoc())
  if (is.na(markup)) stop("Unable to highlight reference code")
  # Downlit adds documentation links by default. Keep its token spans and the
  # terminal newline, which is omitted by its line splitter.
  markup <- gsub("<a\\b[^>]*>|</a>", "", markup, perl = TRUE)
  if (endsWith(source, "\n")) markup <- paste0(markup, "\n")
  doc <- xml2::read_html(paste0("<pre><code>", markup, "</code></pre>"), encoding = "UTF-8")
  if (!identical(xml2::xml_text(xml2::xml_find_first(doc, "//code")), source))
    stop("Syntax highlighting changed the reference code")
  markup
}

render <- function(topic, entry) {
  sources <- entry$sources
  parsed <- parse(text = sources$en, keep.source = TRUE)
  if (!identical(parse(text = sources$en, keep.source = FALSE),
                 parse(text = sources$zh, keep.source = FALSE))) {
    stop("Code changed during comment translation")
  }
  # Split at expression boundaries; retain whitespace for full-example copying.
  lines <- lapply(sources, function(s) strsplit(s, "\n", fixed = TRUE)[[1L]])
  ends <- vapply(attr(parsed, "srcref"), function(ref) as.integer(ref)[3L], integer(1))
  env <- new.env(parent = globalenv())
  work <- tempfile("reference-plot-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  device <- NULL
  open_png <- function(...) {
    ragg::agg_png(file.path(work, "%04d.png"),
      width = plot_width, height = plot_height, res = 120, background = "transparent")
    device <<- grDevices::dev.cur()
  }
  close_png <- function() {
    if (!is.null(device) && device %in% grDevices::dev.list()) grDevices::dev.off(device)
    device <<- NULL
  }
  old_options <- options(device = open_png, width = 98, max.print = 240)
  on.exit({ close_png(); options(old_options) }, add = TRUE)
  # library() changes the process search path even when eval() uses a fresh
  # environment. Detach this example's packages while retaining their namespaces.
  on.exit({
    for (attached in base::setdiff(search(), initial_search)) {
      detach(attached, character.only = TRUE, unload = FALSE)
    }
    if (!identical(search(), initial_search)) stop("Example changed the initial R search path")
  }, add = TRUE)
  steps <- list()
  image_count <- 0L
  first <- 1L
  for (i in seq_along(parsed)) {
    console <- capture.output({
      result <- withVisible(eval(parsed[[i]], env))
      if (result$visible && ggplot2::is_ggplot(result$value)) {
        ggplot2::ggsave(file.path(work, "visible-%04d.png"), result$value,
          width = plot_width / 120, height = plot_height / 120, units = "in",
          dpi = 120, device = ragg::agg_png)
      } else if (result$visible) print(result$value)
    })
    close_png()
    figures <- character()
    for (file in sort(list.files(work, full.names = TRUE))) {
      pixels <- png::readPNG(file, native = TRUE)
      if (any(pixels != pixels[1L])) {
        image_count <- image_count + 1L
        name <- sprintf("%s-%02d.png", topic, image_count)
        if (!file.copy(file, file.path(output_dir, name))) stop("Cannot store ", name)
        figures <- c(figures, name)
      }
      unlink(file)
    }
    console <- trimws(paste(console, collapse = "\n"), whitespace = "[\r\n]")
    last <- if (i == length(parsed)) length(lines$en) else ends[[i]]
    if (nzchar(console) || length(figures) || i == length(parsed)) {
      code <- lapply(lines, function(x) {
        highlight(paste0(paste(x[first:last], collapse = "\n"), "\n"))
      })
      steps[[length(steps) + 1L]] <- list(from = first, to = last,
        code = code, console = console, figures = as.list(figures))
      first <- last + 1L
    }
  }
  if (!any(vapply(steps, function(s) nzchar(s$console) || length(s$figures) > 0L, logical(1))))
    stop("Example has no visible result")
  list(signature = highlight(entry$signature), steps = steps)
}

topics <- names(inputs$topics)
evaluate_topic <- function(topic) {
  tryCatch(render(topic, inputs$topics[[topic]]),
    error = function(error) error)
}
results <- lapply(topics, evaluate_topic)
names(results) <- topics
failed <- vapply(results, function(result) is.null(result) ||
  inherits(result, c("error", "try-error")), logical(1))
messages <- lapply(results[failed], function(result) {
  if (inherits(result, "error")) conditionMessage(result) else
    if (is.null(result)) "Example produced no result" else as.character(result)[1L]
})
jsonlite::write_json(list(topics = results[!failed], errors = messages,
  width = plot_width, height = plot_height), file.path(output_dir, "results.json"), auto_unbox = TRUE)
