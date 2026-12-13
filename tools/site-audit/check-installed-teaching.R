# Explicit development validation of package teaching entry points.
# Set R_LIBS to the temporary library containing the installed development build.
# This is not part of the default tests or the formal release matrix.
suppressPackageStartupMessages({
  library(ggchord)
  library(ggplot2)
})
recipe <- system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE)
local({
  grDevices::pdf(file = NULL, width = 7, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  utils::example("aes", package = "ggchord", local = TRUE, ask = FALSE,
    run.dontrun = FALSE, run.donttest = FALSE)
  shell <- new.env()
  suppressPackageStartupMessages(sys.source(recipe, shell))
  reference <- data.frame(seq_id = "A", length = 100L, seq_unit = "bp",
    topology = "circular")
  features <- data.frame(seq_id = "A", start = c(15L, 50L), end = c(30L, 63L),
    type = c("CDS", "rep_origin"), feature_id = c("f1", "f2"),
    strand = c("+", "."), label = c("gene", "origin"))
  plot <- shell$draw_plasmid_map(reference, features)
  stopifnot(ggplot2::is_ggplot(plot), length(ggplot2::ggplot_build(plot)$data) > 1L)
  print(plot)
})
cat("PASS: installed aes help example and circular teaching recipe build and render\n")

# The bilingual source check compares the two ordered R chunk streams. Run one
# stream here, without launching an installer from inside the installed test.
offline <- readLines("vignettes/ggchord_vignette.Rmd", encoding = "UTF-8")
local({
  open <- grep('^\\x60\\x60\\x60\\{r ', offline)
  close <- grep('^\\x60\\x60\\x60$', offline)
  stopifnot(length(open) > 2L)
  work <- tempfile("ggchord-offline-teaching-")
  dir.create(work)
  previous <- setwd(work)
  on.exit({setwd(previous); unlink(work, recursive = TRUE)}, add = TRUE)
  grDevices::pdf(file = NULL, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)
  env <- new.env()
  for (start in open) {
    label <- sub('^\\x60\\x60\\x60\\{r ([^,}]+).*$', '\\1', offline[start])
    if (label %in% c("setup", "workflow-1")) next
    end <- min(close[close > start])
    result <- withVisible(eval(parse(text = offline[seq.int(start + 1L, end - 1L)]), env))
    if (result$visible && ggplot2::is_ggplot(result$value)) print(result$value)
    cat("PASS offline teaching:", label, "\n")
  }
  stopifnot(file.exists("comparison.png"), file.size("comparison.png") > 0)
})
