# Rscript --vanilla windows.R BASELINE_LIBRARY OUTPUT_DIRECTORY
# The two byte-compiled functions share one namespace of unchanged dependencies.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages(library(ggchord))
stopifnot(normalizePath(find.package("ggchord")) == normalizePath(file.path(args[1], "ggchord")))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
updated <- new.env(parent = asNamespace("ggchord"))
sys.source("R/focus-track.R", updated)
for (name in ls(updated)) updated[[name]] <- compiler::cmpfun(updated[[name]])
methods <- list(before = focus_ggchord_track, after = updated$focus_ggchord_track)
refs <- data.frame(accver = c("A", "B"), length = 100000L)
windows <- data.frame(accver = rep(refs$accver, each = 12L),
  start = rep(seq(1000L, 78000L, by = 7000L), 2L), locus_id = paste0("w", 1:24))
windows$end <- windows$start + 9999L
compare <- function(data, windows, type, boundary = "trim", sequences = refs) {
  x <- lapply(methods, function(f) f(data, sequences, windows, type, boundary))
  if (!identical(x$before, x$after)) {
    print(all.equal(x$before, x$after))
    stop("Window outputs differ, including attributes or storage types")
  }
  x$after
}
timings <- list()
for (n in c(400L, 2000L)) {
  signal <- data.frame(accver = rep(refs$accver, length.out = n),
    pos = as.integer(seq(25, 99900, length.out = n)), value = seq_len(n) %% 11L)
  result <- compare(signal, windows, "point")
  for (round in 1:7) {
    for (version in if (round %% 2L) names(methods) else rev(names(methods))) {
      gc(FALSE)
      calls <- if (version == "after") 100L else 3L
      t0 <- proc.time()[["elapsed"]]
      for (j in seq_len(calls)) methods[[version]](signal, refs, windows, "point")
      elapsed <- (proc.time()[["elapsed"]] - t0) / calls
      timings[[length(timings) + 1L]] <- data.frame(rows = n, windows = nrow(windows),
        hits = nrow(result), round, version, calls, elapsed)
    }
  }
}
# Exercise inclusivity, duplicate placements, overlapping long intervals,
# source coordinates, factors, list columns, empty inputs and repeated focus.
win <- data.frame(accver = c("B","A","A","A"), start = c(8,10,30,10),
  end = c(10,30,50,10), locus_id = c("b/1","first","second","one-point"))
intervals <- data.frame(accver = factor(c("A","A","B","B","A","A","A")),
  start = c(30,1,8,90,50,10,10), end = c(30,60,10,91,51,10,10),
  value = c(5,3,6,2,1,4,7))
intervals$tag <- I(as.list(seq_len(nrow(intervals))))
points <- transform(intervals, pos = start)
matrix_track <- points
matrix_track$sample_time <- as.POSIXlt(as.Date("2024-01-01") + seq_len(nrow(points)))
attr(matrix_track, "experiment") <- "sample"
matrix_track$measurements <- I(matrix(seq_len(2L * nrow(points)), ncol = 2L))
for (data in list(matrix_track, tibble::as_tibble(matrix_track))) {
  invisible(compare(data, win, "point"))
}
for (boundary in c("trim","drop")) for (type in c("interval","point")) {
  dat <- if (type == "interval") intervals else points
  focused <- compare(dat, win, type, boundary)
  invisible(compare(tibble::as_tibble(dat), win, type, boundary))
  invisible(compare(dat[FALSE, ], win, type, boundary))
  invisible(compare(dat[dat$start == 90, ], win, type, boundary))
  originals <- data.frame(accver = win$locus_id, length = win$end - win$start + 1,
    .source_accver = win$accver, .source_origin = win$start, .source_length = 100000)
  next_win <- data.frame(accver = "first", start = 1, end = 5, locus_id = "nested")
  invisible(compare(focused, next_win, type, boundary, originals))
}
set.seed(17)
for (i in 1:15) {
  dat <- data.frame(accver = sample(refs$accver, 75, TRUE), start = sample(1:100, 75, TRUE))
  dat$end <- dat$start + sample(0:120, 75, TRUE)
  dat$.source_row <- sample(c(NA_integer_,1:15), 75, TRUE)
  dat$.truncated_left <- sample(c(TRUE,FALSE,NA), 75, TRUE)
  win <- data.frame(accver = sample(refs$accver, 20, TRUE), start = sample(1:150, 20, TRUE),
    locus_id = paste0("part", 1:20))
  win$end <- win$start + sample(0:20, 20, TRUE)
  for (boundary in c("trim","drop")) invisible(compare(dat, win, "interval", boundary))
}
timings <- do.call(rbind, timings)
write.csv(timings, file.path(out, "windows.csv"), row.names = FALSE)
print(aggregate(elapsed ~ rows + hits + version, timings, median))
