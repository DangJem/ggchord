# Run from the package root. The optional argument is a Git revision with the
# row-wise site renderer. Only that function is read from the baseline.
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
revision <- if (length(args)) args[[1L]] else "c3ccaf2b"
ns <- asNamespace("ggchord")
old_source <- system2("git", c("show", shQuote(paste0(revision, ":R/geom-restriction-site.R"))), stdout = TRUE)
stopifnot(is.null(attr(old_source, "status")))
site_def <- Filter(function(expr) is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
  identical(expr[[2L]], as.name("ggchord_site_geometry")), as.list(parse(text = old_source)))
stopifnot(length(site_def) == 1L)
previous <- eval(site_def[[1L]][[3L]], ns)
current <- ns$ggchord_site_geometry

reference <- data.frame(accver = c("X", "Y"), length = c(1000L, 750L), sequence_unit = "bp", topology = "linear")
rows <- seq_len(250L)
# A known top (or sole bottom) boundary has the same number as pos. This
# isolates performance from the intentional correction to residue centres.
marks <- data.frame(accver = rep(reference$accver, each = 125L), pos = rows,
  cut_top = rows, cut_bottom = rows + 4L)
missing_top <- seq(1L, nrow(marks), by = 7L)
marks$cut_top[missing_top] <- NA_integer_
marks$cut_bottom[missing_top] <- rows[missing_top]
marks$cut_bottom[setdiff(seq(1L, nrow(marks), by = 11L), missing_top)] <- NA_integer_
new_plot <- function() ggchord(reference) + geom_seq() + coord_chord() + scale_seq_continuous(guide = "none")
plot <- new_plot()
layout <- get_chord_layout(plot)
for (shape in c("cut", "lollipop")) {
  layer <- geom_restriction_site(data = marks, shape = shape)
  run <- function(renderer) renderer(layer, marks, layout, plot)
  stopifnot(identical(run(current), run(previous)))
  elapsed <- matrix(NA_real_, nrow = 5L, ncol = 2L, dimnames = list(NULL, c("old", "new")))
  for (i in seq_len(nrow(elapsed))) {
    for (name in if (i %% 2L) c("old", "new") else c("new", "old")) {
      renderer <- if (name == "old") previous else current
      elapsed[i, name] <- system.time(invisible(run(renderer)))[["elapsed"]]
    }
  }
  cat(shape, "250 source records, geometry only, median elapsed seconds\n")
  print(apply(elapsed, 2L, median))
}

# Render a representative cut plot with each renderer in the same native
# build pipeline. Restore the original namespace binding even after failure.
raster <- function(renderer) {
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  name <- "ggchord_site_geometry"
  was_locked <- bindingIsLocked(name, ns)
  if (was_locked) unlockBinding(name, ns)
  assign(name, renderer, ns)
  on.exit({
    assign(name, current, ns)
    if (was_locked) lockBinding(name, ns)
  }, add = TRUE)
  p <- new_plot() + geom_restriction_site(data = marks[seq(1L, nrow(marks), by = 5L), ])
  ggsave(file, p, device = ragg::agg_png, width = 6, height = 4, dpi = 120)
  png::readPNG(file, native = TRUE)
}
stopifnot(identical(raster(current), raster(previous)))

near <- function(x, y) isTRUE(all.equal(unname(as.numeric(x)), unname(as.numeric(y)), tolerance = 1e-8))
short <- data.frame(accver = "A", length = 5L, sequence_unit = "bp", topology = "circular")
sites <- data.frame(accver = "A", pos = 1:5)
cuts <- data.frame(accver = "A", pos = c(1L, 1L, 2L, 5L, 5L),
  cut_top = c(0L, 1L, 2L, 5L, NA), cut_bottom = c(NA, 1L, NA, NA, NA))
region <- data.frame(accver = "A", start = c(1L, 1L), end = c(2L, 1L))
base <- ggchord(short) + geom_seq() + geom_feature(data = sites, id = "sites") +
  geom_feature(data = cuts, id = "cuts") + geom_seq_region(data = region, id = "range")
for (orientation in c(1, -1)) {
  p <- base + layout_sequences(orientation = orientation) + scale_seq_continuous(guide = "none")
  d <- ggplot_build(p + coord_collinear())$data
  left <- d[[1L]]$x[1L]; right <- tail(d[[1L]]$x, 1L)
  project <- function(x) min(left,right) + abs(right-left) * (if (orientation == 1) x else 5-x) / 5
  stopifnot(all(d[[2L]]$.shape_spec == "tick"), all(d[[3L]]$.shape_spec == "cut"),
    near(unique(d[[2L]]$x), project(1:5 - .5)), near(unique(d[[3L]]$x), project(c(0, 1, 2, 5, 4.5))))
  regions <- split(d[[4L]]$x, d[[4L]]$group)
  stopifnot(near(range(regions[[1L]]), sort(project(c(0, 2)))),
    near(range(regions[[2L]]), sort(project(c(0, 1)))))
  d <- ggplot_build(p + coord_circular(start_angle = 37))$data
  centres <- do.call(rbind, lapply(split(d[[2L]][c("x", "y")], d[[2L]]$group), colMeans))
  vertices <- as.matrix(d[[3L]][c("x", "y")])
  contacts <- vertices[c(1L,3L,6L,7L,9L), , drop = FALSE]
  unit <- function(x) x / sqrt(sum(x^2))
  stopifnot(near(contacts[1L, ], contacts[5L, ]), near(contacts[2L, ], contacts[3L, ]),
    near(unit(centres[1L, ]), unit(unit(contacts[1L, ]) + unit(contacts[2L, ]))),
    near(unit(centres[2L, ]), unit(unit(contacts[2L, ]) + unit(contacts[4L, ]))))
}

# A full-width single-residue column or interval shares its centre with the
# site and with the source-coordinate sample of a quantitative track.
values <- transform(sites, value = c(1, 3, 2, 4, 3))
point_plot <- ggchord(short) + geom_seq() + geom_site(data = sites, shape = "point") +
  geom_track_point(data = values) + geom_track_col(data = values, width = 1) +
  geom_track_interval(data = transform(sites, start = pos, end = pos)) +
  scale_seq_continuous(guide = "none") + coord_collinear()
d <- ggplot_build(point_plot)$data
stopifnot(near(d[[2L]]$x, d[[3L]]$x))
bands <- Filter(function(layer) identical(unique(layer$.component), "track_poly"), d)
stopifnot(length(bands) == 2L)
for (band in bands) {
  centres <- vapply(split(band$x, band$group), function(x) mean(range(x)), numeric(1))
  stopifnot(near(d[[2L]]$x, centres))
}
cat("Identical cut vertices and decoded PNG pixels. Residues, boundaries and sample centres verified.\n")
