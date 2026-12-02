# From the checkout root: Rscript --vanilla tools/long-term-audit/layout-optimization-20261202/inspect.R results.csv
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
  library(ggplot2)
})
seqs <- data.frame(accver = c("A", "B"), length = c(1000, 1200), sample = c("one", "two"))
genes <- data.frame(accver = seqs$accver, start = c(120, 300), end = c(200, 400),
  strand = c("+", "-"), label = c("a", "b"), feature_id = c("g1", "g2"), sample = seqs$sample)
base <- ggchord(seqs) + geom_seq() + geom_gene(data = genes, id = "body") +
  geom_gene_label(aes(label = label), anchor_layer = "body", id = "lab")
linear <- base + coord_collinear()
radial <- base + coord_radial_synteny(fit = "labels")
cases <- list(linear = linear, radial = radial,
  facets = base + facet_wrap(vars(sample)) + coord_circular(fit = "labels"),
  fusion = ggchord_fusion(list(left = linear, right = radial)))
stages <- c("source", "mapped", "statistic", "position", "geometry")
query <- data.frame(source_accver = "A", source_position = 150)
inspect <- function(plot, path) {
  layers <- if (is.null(path)) "lab" else data.frame(layer_id = "lab", panel_path = I(list(path)))
  list(export = export_ggchord_layout(plot, layers = layers, stages = stages,
      width = 6, height = 4, device = "pdf"),
    diagnostic = diagnose_ggchord(plot, width = 6, height = 4, device = "pdf"),
    position = map_ggchord_position(plot, query, panel = path, width = 6, height = 4, device = "pdf"))
}
# Warm both code paths. Each timed measurement captures fresh inputs.
invisible(inspect(linear, NULL))
invisible(inspect(measure_ggchord_layout(linear, 6, 4, device = "pdf"), NULL))
rows <- list()
for (case in names(cases)) {
  plot <- cases[[case]]
  path <- if (case == "fusion") "right"
  for (repetition in 1:3) {
    methods <- if (repetition %% 2L) c("separate", "shared") else c("shared", "separate")
    answers <- list()
    for (method in methods) {
      invisible(gc())
      start <- proc.time()[["elapsed"]]
      value <- if (method == "shared") measure_ggchord_layout(plot, 6, 4, device = "pdf") else plot
      ready <- proc.time()[["elapsed"]]
      answers[[method]] <- inspect(value, path)
      end <- proc.time()[["elapsed"]]
      rows[[length(rows) + 1L]] <- data.frame(case, repetition, method,
        measurement_seconds = ready - start, inspection_seconds = end - ready,
        total_seconds = end - start)
    }
    stopifnot(identical(answers$separate, answers$shared))
  }
}
write.csv(do.call(rbind, rows), args[1L], row.names = FALSE)
