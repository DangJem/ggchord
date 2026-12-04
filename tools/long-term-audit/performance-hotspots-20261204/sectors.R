# Rscript --vanilla sectors.R BASELINE_LIBRARY TEMP_DIRECTORY OUTPUT_DIRECTORY
# Capture the first 14 actual sector searches from the dense example.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages({library(ggchord); library(ggplot2)})
stopifnot(normalizePath(find.package("ggchord")) == normalizePath(file.path(args[1], "ggchord")))
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
count <- 14L
files <- file.path(args[2], sprintf("case-%02d.rds", seq_len(count)))
if (!all(file.exists(files))) {
  index <- 0L
  trace("ggchord_choose_circular_callouts", where = asNamespace("ggchord"), print = FALSE,
    tracer = quote({
      index <<- index + 1L
      saveRDS(list(options = options, angles = angles, beam_width = beam_width, ordered = ordered,
                   crossing_cost = crossing_cost), files[index], compress = FALSE)
      if (index == count) stop(structure(list(message = "Sector capture complete"), class = c("capture_complete","error","condition")))
    }))
  recipe <- new.env()
  sys.source(system.file("examples/plasmid-map.R", package = "ggchord"), recipe)
  r <- flagship_circular_example$dense
  ragg::agg_png(tempfile(fileext = ".png"),16.5,8,units="in",res=144,background="#FFFCF5")
  p <- recipe$draw_plasmid_map(r$seq_data, r$features, r$sites, r$primers, feature_linewidth = .18)
  tryCatch(invisible(ggplot_gtable(ggplot_build(p))), error = function(e) {
    if (index != count) stop(e)
  })
  invisible(grDevices::dev.off())
  untrace("ggchord_choose_circular_callouts",where=asNamespace("ggchord"))
}
old <- getFromNamespace("ggchord_choose_circular_callouts","ggchord")
new <- new.env(parent=asNamespace("ggchord"))
sys.source("R/helpers-label-routing.R",new)
for (key in ls(new)) if (is.function(new[[key]])) new[[key]] <- compiler::cmpfun(new[[key]])
measure <- function(f, input) {
  gc(FALSE)
  start <- proc.time()[["elapsed"]]
  result <- do.call(f,input)
  list(result = result, time = proc.time()[["elapsed"]] - start)
}
rows <- lapply(seq_along(files), function(i) {
  input <- readRDS(files[i])
  options <- lengths(input$options)
  methods <- list(before=old, after=new$ggchord_choose_circular_callouts)
  if (i %% 2L == 0L) methods <- rev(methods)
  result <- lapply(methods, measure, input = input)
  stopifnot(identical(result$before$result,result$after$result))
  data.frame(sector=i, labels=length(options), alternatives=sum(options),
             before=result$before$time, after=result$after$time, same_selection=TRUE)
})
write.csv(do.call(rbind,rows), file.path(args[3],"sectors.csv"),row.names=FALSE)
