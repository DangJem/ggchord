# From the checkout root: Rscript --vanilla path/to/benchmark.R OUTPUT_DIRECTORY
options(device = function(...) grDevices::pdf(NULL))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
packages <- c("ggplot2", "gggenes", "gggenomes", "circlize", "ragg", "png",
              "GenomicRanges", "IRanges", "S4Vectors", "Biostrings")
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE))
library(ggplot2)
packages <- c("ggchord", packages)
inputs <- sort(c("DESCRIPTION", "NAMESPACE", list.files("R", pattern = "[.]R$", full.names = TRUE)))
checksums <- vapply(inputs, function(f) digest::digest(file = f, algo = "sha256"), "")
source_hash <- digest::digest(paste(inputs, checksums, collapse = "\n"), serialize = FALSE, algo = "sha256")
writeLines(c(R.version.string, paste(Sys.info()[c("sysname", "release", "machine")], collapse = " "),
  system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
  paste("package source SHA256", source_hash),
  vapply(packages, function(p) paste(p, as.character(packageVersion(p))), "")),
  file.path(out, "environment.txt"))

refs <- data.frame(accver = c("A", "B"), length = 100000L)
peer_refs <- data.frame(seq_id = refs$accver, bin_id = refs$accver, length = refs$length)
ink <- "#216263"
no_axis <- function(p) p + scale_seq_continuous(guide = "none") + theme_void()
fixtures <- function(n, min_span = 2L) {
  step <- floor(99000 / n)
  start <- seq_len(n) * step - step %/% 2L
  end <- start + max(min_span, step %/% 3L)
  shifted <- c(seq_len(n)[-1], 1L)
  hits <- data.frame(qaccver = "A", qstart = start, qend = end, saccver = "B",
    sstart = start[shifted], send = end[shifted], qstrand = "+", sstrand = "+")
  genes <- data.frame(accver = rep(refs$accver, each = n %/% 2L),
    start = rep(start[seq(1L, n, by = 2L)], 2L), end = rep(end[seq(1L, n, by = 2L)], 2L),
    strand = rep(c("+", "-"), length.out = n))
  links <- data.frame(seq_id = hits$qaccver, start = hits$qstart, end = hits$qend,
    seq_id2 = hits$saccver, start2 = hits$sstart, end2 = hits$send, strand = "+")
  list(hits = hits, genes = genes, links = links)
}

circles <- function(hits) {
  on.exit(circlize::circos.clear())
  graphics::par(mar = rep(0, 4))
  circlize::circos.par(cell.padding = rep(0, 4), track.margin = c(0, 0), gap.degree = 4)
  circlize::circos.initialize(refs$accver, xlim = cbind(1, refs$length))
  circlize::circos.track(ylim = c(0, 1), track.height = 0.02, bg.border = NA,
    panel.fun = function(x, y) {
      bounds <- circlize::get.cell.meta.data("xlim")
      circlize::circos.lines(bounds, c(0, 0), col = "black")
    })
  for (i in seq_len(nrow(hits))) {
    circlize::circos.link("A", c(hits$qstart[i], hits$qend[i]),
      "B", c(hits$sstart[i], hits$send[i]), col = ink, border = NA)
  }
}

plot_tasks <- function(task, d) {
  if (task == "arrows") return(list(
    ggchord = function() no_axis(ggchord(refs) + geom_seq(geometry = "line") +
      geom_gene(data = d$genes, fill = ink, position = position_feature_offset(0)) + coord_collinear()),
    gggenes = function() ggplot() +
      geom_segment(aes(x = 1, xend = length, y = accver, yend = accver), data = refs) +
      gggenes::geom_gene_arrow(aes(xmin = start, xmax = end, y = accver, forward = strand == "+"),
        data = d$genes, fill = ink) + theme_void()))
  if (task == "collinear") return(list(
    ggchord = function() no_axis(ggchord(refs) + geom_seq(geometry = "line") +
      geom_link_ribbon(data = d$hits, route = "straight", fill = ink) + coord_collinear()),
    gggenomes = function() gggenomes::gggenomes(seqs = peer_refs, links = d$links) +
      gggenomes::geom_seq() + gggenomes::geom_link(fill = ink, offset = 0) +
      guides(x = "none", y = "none") + theme_void()))
  if (task == "chord") return(list(
    ggchord = function() no_axis(ggchord(refs) + geom_seq(geometry = "line") +
      geom_link_ribbon(data = d$hits, fill = ink) + coord_chord()),
    circlize = function() circles(d$hits)))
  if (task == "dotplot") return(list(
    ggchord = function() ggchord(refs) + geom_alignment_segment(data = d$hits, colour = ink, alpha = 1, linewidth = .5) +
      layout_dotplot(x_order = "A", y_order = "B") + coord_dotplot() + theme_void(),
    ggplot2 = function() ggplot(d$hits, aes(x = qstart, y = sstart, xend = qend, yend = send)) +
      geom_segment(colour = ink, linewidth = .5) + coord_fixed(xlim = c(1, 100000), ylim = c(1, 100000)) + theme_void()))
  stop("Unknown plot task")
}

# One open device covers construction, build, gtable, drawing and file close.
# circlize emits graphics as it processes the intervals, so only its total is comparable.
draw <- function(make, engine, file) {
  clock <- function() proc.time()[["elapsed"]]
  t0 <- clock()
  ragg::agg_png(file, width = 800, height = 600, units = "px", res = 100, background = "white")
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device))
  if (engine == "circlize") {
    make()
    grDevices::dev.off()
    return(c(total = clock() - t0, setup = NA, build = NA, gtable = NA, raster_close = NA))
  }
  plot <- make()
  t1 <- clock()
  built <- ggplot_build(plot)
  t2 <- clock()
  table <- ggplot_gtable(built)
  t3 <- clock()
  grid::grid.newpage()
  grid::grid.draw(table)
  grDevices::dev.off()
  t4 <- clock()
  c(total = t4-t0, setup = t1-t0, build = t2-t1, gtable = t3-t2, raster_close = t4-t3)
}

# Check the raster separately from the stopwatch. All four comparisons request
# coloured observations; the reference backbone alone cannot satisfy this check.
check_image <- function(file) {
  image <- png::readPNG(file)
  stopifnot(identical(dim(image)[1:2], c(600L, 800L)),
    sum(image[,,2] - image[,,1] > 0.06) >= 20)
}

observations <- function(task, n, engine, make) {
  if (engine == "circlize") return(data.frame(task, n, engine, layer_rows = NA, marks = n))
  layers <- ggplot_build(make())$data
  mark <- if (task == "dotplot") layers[[1L]] else layers[[length(layers)]]
  marks <- if (engine == "ggchord" && task != "dotplot") length(unique(mark$group)) else nrow(mark)
  stopifnot(marks == n)
  data.frame(task, n, engine, layer_rows = nrow(mark), marks)
}

rows <- list()
samples <- list()
geometry <- list()
file <- tempfile(fileext = ".png")
for (task in c("arrows", "collinear", "chord", "dotplot")) {
  for (n in if (task == "dotplot") c(64L, 1024L) else c(24L, 120L)) {
    methods <- plot_tasks(task, fixtures(n, min_span = if (task == "dotplot") 750L else 2L))
    for (engine in names(methods)) {
      draw(methods[[engine]], engine, file)
      check_image(file)
      geometry[[length(geometry) + 1L]] <- observations(task, n, engine, methods[[engine]])
    }
    for (round in 1:4) {
      for (engine in if (round %% 2L) names(methods) else rev(names(methods))) {
        gc(FALSE)
        times <- draw(methods[[engine]], engine, file)
        rows[[length(rows) + 1L]] <- data.frame(task, n, engine, round, as.list(times))
        check_image(file)
      }
    }
    if (n == 120L || n == 1024L) {
      profile <- tempfile()
      Rprof(profile, interval = .01)
      for (i in 1:3) draw(methods$ggchord, "ggchord", file)
      Rprof(NULL)
      p <- summaryRprof(profile)
      hot <- p$by.total
      package_entries <- grep('"((ggchord[_.]|compute_chord_|prepare_ggchord)[^":]*|.*ggchord[^"]*)"$', rownames(hot))
      selected <- head(package_entries, 15L)
      samples[[length(samples) + 1L]] <- data.frame(task, sampled_s = p$sampling.time,
        call = gsub('"','',rownames(hot)[selected]), inclusive_pct = hot$total.pct[selected])
    }
    message(task, " ", n)
  }
}
write.csv(do.call(rbind, rows), file.path(out, "plot-seconds.csv"), row.names = FALSE)
write.csv(do.call(rbind, geometry), file.path(out, "geometry.csv"), row.names = FALSE)
write.csv(do.call(rbind, samples), file.path(out, "profiles.csv"), row.names = FALSE)

# Compare the same public result columns, including source row and window.
# The overlap comparator starts with identical plain R tables on every call.
focus_ir <- function(signal, windows) {
  point <- GenomicRanges::GRanges(signal$accver, IRanges::IRanges(signal$pos, width = 1L))
  window <- GenomicRanges::GRanges(windows$accver, IRanges::IRanges(windows$start, windows$end))
  hits <- GenomicRanges::findOverlaps(point, window)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  data.frame(accver = windows$locus_id[j], pos = signal$pos[i] - windows$start[j] + 1L,
    value = signal$value[i], source_position = signal$pos[i], input_row = i)
}
focus_gg <- function(signal, windows) {
  x <- focus_ggchord_track(signal, refs, windows, type = "point")
  data.frame(accver = x$accver, pos = x$pos, value = x$value,
    source_position = x$source_position, input_row = data_report(x)$lineage$input_row)
}

rows <- list()
compare_data <- function(task, size, methods, batch = 1L) {
  reference <- methods[[1L]]()
  stopifnot(isTRUE(all.equal(reference, methods[[2L]](), check.attributes = FALSE)))
  for (round in 1:4) {
    for (engine in if (round %% 2L) names(methods) else rev(names(methods))) {
      gc(FALSE)
      start <- proc.time()[["elapsed"]]
      for (i in seq_len(batch)) methods[[engine]]()
      elapsed <- (proc.time()[["elapsed"]] - start) / batch
      rows[[length(rows) + 1L]] <<- data.frame(task, size, output_rows = nrow(reference),
        engine, round, batch, elapsed)
    }
  }
}
for (n in c(400L, 2000L)) {
  signal <- data.frame(accver = rep(refs$accver, length.out = n),
    pos = as.integer(seq(25, 99900, length.out = n)), value = seq_len(n) %% 11L)
  windows <- data.frame(accver = rep(refs$accver, each = 12L),
    start = rep(seq(1000L, 78000L, by = 7000L), 2L), locus_id = paste0("w", 1:24))
  windows$end <- windows$start + 9999L
  compare_data("focus-24-windows", n, list(ggchord = function() focus_gg(signal, windows),
    GenomicRanges = function() focus_ir(signal, windows)))
}
fasta <- tempfile(fileext = ".fa")
for (n in c(32L, 256L)) {
  writeLines(as.vector(rbind(paste0(">s", seq_len(n)), rep(strrep("ACGT", 250L), n))), fasta)
  compare_data("FASTA-1000bp-records", n, list(
    ggchord = function() {
      d <- read_fasta_lengths(fasta, sequence_unit = "bp")
      data.frame(accver = d$accver, length = d$length)
    },
    Biostrings = function() {
      d <- Biostrings::fasta.index(fasta, seqtype = "DNA")
      data.frame(accver = d$desc, length = d$seqlength)
    }), batch = 50L)
}
write.csv(do.call(rbind, rows), file.path(out, "data-seconds.csv"), row.names = FALSE)
