# Rscript --vanilla render.R INSTALLED_LIBRARY OUTPUT dense|arrows|arrows-small|edges RENDER_ID [export]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5)
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages({library(ggchord); library(ggplot2)})
stopifnot(normalizePath(find.package("ggchord")) == normalizePath(file.path(args[1], "ggchord")))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
case <- match.arg(args[3], c("dense", "arrows", "arrows-small", "edges"))
stem <- file.path(out, paste(case, args[4], sep = "-"))
if (case == "dense") {
  recipe <- new.env()
  sys.source(system.file("examples/plasmid-map.R", package = "ggchord"), recipe)
  ref <- flagship_circular_example$dense
  make <- function() recipe$draw_plasmid_map(ref$seq_data, ref$features, ref$sites, ref$primers,
                                              feature_linewidth = .18)
  width <- 16.5; height <- 8; dpi <- 144; background <- "#FFFCF5"
} else if (case == "edges") {
  refs <- data.frame(accver = c("A", "B"), length = c(100, 80))
  genes <- data.frame(accver = c("A","A","B","B"), start = c(8,47,24,69),
                      end = c(18,48,52,69), strand = c("-","+","-","+"),
                      feature_id = letters[1:4])
  genes$segments <- list(NULL, NULL, data.frame(start = c(24,43), end = c(29,52)), NULL)
  loci <- data.frame(accver = refs$accver, start = c(12,10), end = c(80,72),
                     locus_id = c("A_window","B_window"))
  focused <- focus_ggchord_data(ggchord_data(refs, features = list(genes = genes)), loci)
  make <- function() ggchord(focused$sequences) +
    layout_sequences(orientation = c(A_window = -1, B_window = 1)) + geom_seq() +
    geom_gene(data = focused$features$genes, shape = shape_feature("arrow", head_length = 2)) +
    geom_feature(data = focused$features$genes[2, ], shape = "diamond") + coord_collinear(axis = "y")
  width <- 8; height <- 6; dpi <- 100; background <- "white"
} else {
  n <- if (case == "arrows") 120L else 24L
  s <- seq_len(n) * floor(99000 / n) - floor(99000 / n) %/% 2L
  starts <- rep(s[seq(1L, n, by = 2L)], 2L)
  refs <- data.frame(accver = c("A","B"), length = 100000L)
  genes <- data.frame(accver = rep(refs$accver, each = n %/% 2L), start = starts,
                      end = starts + max(2L, floor(99000 / n) %/% 3L),
                      strand = rep(c("+", "-"), length.out = n))
  make <- function() ggchord(refs) + geom_seq(geometry = "line") +
    geom_gene(data = genes, fill = "#216263", position = position_feature_offset(0)) +
    coord_collinear() + scale_seq_continuous(guide = "none") + theme_void()
  width <- 8; height <- 6; dpi <- 100; background <- "white"
}
ragg::agg_png(tempfile(fileext = ".png"), width = 4, height = 3, units = "in", res = 100)
print(ggplot(data.frame(x = 1, y = 1, label = "A"), aes(x, y, label = label)) + geom_text())
invisible(grDevices::dev.off())
if (case != "dense") invisible(ggplot_build(make()))
if ("export" %in% args) {
  result <- export_ggchord_layout(make(), stages = c("source","mapped","statistic","position","geometry"),
                                  width = width, height = height, device = "png", dpi = dpi)
  saveRDS(result, paste0(stem, "-export.rds"), compress = FALSE)
  quit(status = 0)
}
clock <- function() unname(proc.time()[c("elapsed","user.self","sys.self")])
invisible(gc())
t0 <- clock()
ragg::agg_png(paste0(stem, ".png"), width, height, units = "in", res = dpi, background = background)
p <- make()
t1 <- clock()
b <- ggplot_build(p)
t2 <- clock()
table <- ggplot_gtable(b)
t3 <- clock()
grid::grid.newpage()
grid::grid.draw(table)
invisible(grDevices::dev.off())
t4 <- clock()
l <- attr(table, "ggchord_render_layout")
fields <- intersect(names(l), c("annotation_positions","body_positions","layer_geometry",
                                 "backbone_bounds","axis_geometry","restriction_sites"))
stopifnot("layer_geometry" %in% fields)
saveRDS(c(l[fields], l$render_context[c("panel_mm","units_per_mm","refinement_passes")]),
        paste0(stem, "-geometry.rds"), compress = FALSE)
row <- data.frame(case, id=args[4], setup=t1[1]-t0[1], build=t2[1]-t1[1],
                  gtable=t3[1]-t2[1], draw=t4[1]-t3[1], total=t4[1]-t0[1],
                  cpu=sum(t4[2:3]-t0[2:3]), labels=NROW(l$annotation_positions),
                  sha256=digest::digest(paste0(stem,".png"), algo="sha256", file=TRUE))
write.csv(row, paste0(stem, ".csv"), row.names = FALSE)
print(row)
