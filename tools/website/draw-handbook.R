# Draw each published script in a fresh session with a single local package installation.
check_fusion_strand <- function(composition) {
  find_grobs <- function(grob, match) {
    if (match(grob)) return(list(grob))
    children <- if (inherits(grob, "gtable")) grob$grobs else grob$children
    unlist(lapply(children, find_grobs, match = match), recursive = FALSE)
  }
  text_labels <- function(grob) {
    texts <- find_grobs(grob, function(grob) inherits(grob, "text"))
    unlist(lapply(texts, function(text) as.character(text$label)), use.names = FALSE)
  }
  guides <- find_grobs(composition, function(grob) {
    if (!inherits(grob, "gtable")) return(FALSE)
    titles <- grob$grobs[grob$layout$name == "title"]
    any(vapply(titles, function(title) "Strand" %in% text_labels(title), logical(1)))
  })
  if (length(guides) != 1L) stop("case-fusion: expected one visible Strand legend")
  guide <- guides[[1L]]
  labels <- unlist(lapply(guide$grobs[startsWith(guide$layout$name, "label-")], text_labels))
  keys <- guide$grobs[startsWith(guide$layout$name, "key-")]
  if (length(keys) != 2L || length(labels) != 2L || !setequal(labels, c("+", "-")))
    stop("case-fusion: Strand must have one positive and one negative key")
  for (i in seq_along(keys)) {
    marks <- find_grobs(keys[[i]], function(grob) {
      !inherits(grob, c("gTree", "null", "zeroGrob")) &&
        !startsWith(grob$name, "legend.key.")
    })
    if (length(marks) != 1L || !inherits(marks[[1L]], "polygon"))
      stop("case-fusion: Strand key ", labels[i], " must draw only its gene arrow")
    mark <- marks[[1L]]
    fill <- mark$gp$fill
    if (!length(fill) || !any(grDevices::col2rgb(fill, alpha = TRUE)[4L, ] > 0L))
      stop("case-fusion: Strand key ", labels[i], " must show a filled gene arrow")
    x <- unique(data.frame(x = as.numeric(mark$x), y = as.numeric(mark$y)))$x
    left <- sum(x == min(x))
    right <- sum(x == max(x))
    points <- if (labels[i] == "+") right == 1L && left > 1L else left == 1L && right > 1L
    if (!points) stop("case-fusion: Strand key ", labels[i], " points in the wrong direction")
  }
}

checked_fusion_grob <- function(plot) {
  # Build and check the same grob on the actual export device before drawing.
  grid::recordGrob({
    grob <- build_fusion(fusion)$grob
    check_strand(grob)
    grid::grid.draw(grob, recording = FALSE)
  }, list(fusion = plot, build_fusion = getFromNamespace("ggchord_build_fusion", "ggchord"),
    check_strand = check_fusion_strand))
}

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[[1L]])
out <- normalizePath(args[[2L]], mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
specs <- jsonlite::fromJSON(file.path(root, "website/handbook-examples.json"), simplifyVector = FALSE)
if (length(args) < 3L || args[[3L]] != "--example") {
  ids <- if (length(args) > 2L) args[-c(1L, 2L)] else names(specs)
  build_lib <- Sys.getenv("GGCHORD_BUILD_LIB", "")
  if (nzchar(build_lib) && dir.exists(build_lib)) {
    lib <- build_lib
  } else {
    lib <- tempfile("handbook-library-")
    dir.create(lib)
    install <- system2(file.path(R.home("bin"), "R"),
                       c("CMD", "INSTALL", "--no-docs", "--no-html", "-l", shQuote(lib), shQuote(root)))
    if (install != 0L) stop("Could not install the current package for the website examples")
  }
  script <- file.path(root, "tools/website/draw-handbook.R")
  run <- function(id) {
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", shQuote(script), shQuote(root), shQuote(out),
                        "--example", shQuote(lib), shQuote(id)))
    if (status == 0L) cat("Rendered", id, "\n")
    status
  }
  jobs <- suppressWarnings(as.integer(Sys.getenv("GGCHORD_RENDER_JOBS", "6")))
  if (is.na(cores <- jobs) || cores < 1L) cores <- 6L
  cores <- min(cores, length(ids))
  status <- if (.Platform$OS.type == "unix" && cores > 1L) {
    parallel::mclapply(ids, run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(ids, run)
  }
  if (!all(vapply(status, identical, logical(1), 0L))) stop("Handbook example failed")
} else {
  .libPaths(c(args[[4L]], .libPaths()))
  id <- args[[5L]]
  spec <- specs[[id]]
  work <- tempfile("handbook-example-")
  dir.create(work)
  setwd(root)
  plan_file <- file.path(work, "plan.json")
  status <- system2("python3", c("-m", "tools.website.handbook", shQuote(id), "--plan"), stdout = plan_file)
  if (status != 0L) stop(id, ": could not prepare the published example")
  plan <- jsonlite::fromJSON(plan_file, simplifyVector = FALSE)
  setwd(work)
  write_result <- function(value, kind, stem, dimensions = NULL) {
    if (kind == "data") {
      writeLines(capture.output(print(value)), file.path(out, paste0(stem, ".txt")), useBytes = TRUE)
      return(invisible())
    }
    if (is.list(value) && inherits(value[["diagnostics"]], "ggchord_diagnostics"))
      value <- value[["plot"]]
    if (!ggplot2::is_ggplot(value) && !inherits(value, c("grob", "gtable")))
      stop(id, ": expected a plot")
    if (identical(stem, "case-fusion")) value <- checked_fusion_grob(value)
    width <- if (is.null(dimensions$width)) spec$width else dimensions$width
    height <- if (is.null(dimensions$height)) spec$height else dimensions$height
    ggplot2::ggsave(file.path(out, paste0(stem, ".png")), value, width = width, height = height,
                    dpi = spec$dpi, units = "in", bg = spec$background, limitsize = FALSE)
  }
  lesson <- new.env(parent = .GlobalEnv)
  evaluate <- function(code) eval(parse(text = code, keep.source = FALSE), envir = lesson)
  for (step in plan$steps) {
    evaluate(step$chunk)
    write_result(evaluate(step$expression), step$kind, paste(id, step$key, sep = "--"), spec$step_sizes[[step$key]])
  }
  write_result(evaluate(plan$final), spec$kind, id)
}
