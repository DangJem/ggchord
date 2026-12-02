# From the repository root: Rscript --vanilla tools/long-term-audit/performance-20261202/extra-workflows.R <output.csv>
# Device-independent lookups and one small statistical export. No map images are saved.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(pkgload::load_all(quiet = TRUE, helpers = FALSE, export_all = FALSE))
grDevices::pdf(NULL)

refs <- data.frame(accver = c("A", "B"), length = 1000L,
  sequence_unit = "bp", topology = "linear")
intervals <- data.frame(accver = rep(refs$accver, each = 80L),
  start = rep(seq(1L, 949L, by = 12L), 2L), type = "region")
intervals$end <- intervals$start + 21L
loci <- data.frame(accver = c("A", "A", "B"), start = c(70, 350, 200),
  end = c(440, 650, 500), locus_id = c("A1", "A2", "B1"))
bundle <- ggchord_data(refs, features = list(regions = intervals))
signal <- data.frame(accver = rep(refs$accver, each = 200L),
  pos = rep(seq(1L, 996L, by = 5L), 2L), value = seq_len(400L) %% 7L)

alignment <- read_aligned_fasta("examples/alignment/opuntia-aligned.fasta", alphabet = "DNA")
gap <- which(alignment$is_gap)[1L]
sampled <- round(seq(1L, nrow(alignment), length.out = 30L))
queries <- alignment[c(sampled, gap, 1L), c("accver", "alignment_column")]
queries$alignment_column[32L] <- max(alignment$alignment_column) + 1L

covplot <- ggchord(refs) + geom_seq() + layout_track("depth", thickness = 5) +
  stat_coverage(data = intervals, binwidth = 100, track = "depth", id = "coverage") +
  coord_collinear()
leaf <- ggchord(refs) + geom_seq() + coord_collinear()
composition <- ggchord_fusion(list(left = leaf, right = leaf))
by_panel <- data.frame(source_accver = rep(refs$accver, each = 8L),
  source_position = rep(seq(10, 80, by = 10), 2L))
by_panel$source_accver[16L] <- "missing"

workflows <- list(
  focus_features = function() focus_ggchord_data(bundle, loci)$features$regions,
  focus_track = function() focus_ggchord_track(signal, refs, loci, type = "point"),
  alignment_lookup = function() map_alignment_position(alignment, queries,
    from = "alignment", to = "source"),
  track_statistic = function() export_ggchord_layout(covplot, layers = "coverage",
    stages = "statistic")$statistic[[1L]]$data,
  fusion_panel_lookup = function() map_ggchord_position(composition, by_panel,
    from = "source", to = "local", panel = "right")
)
observed <- lapply(workflows, function(f) f())
window_index <- match(observed$focus_track$accver, loci$locus_id)
stopifnot(nrow(observed$focus_features) > 0L,
  setequal(observed$focus_features$accver, loci$locus_id),
  all(observed$focus_features$start >= 1),
  all(observed$focus_track$source_position == observed$focus_track$pos + loci$start[window_index] - 1),
  all(observed$alignment_lookup$input_row == seq_len(nrow(queries))),
  identical(tail(observed$alignment_lookup$reason, 2L), c("gap", "not_present")),
  nrow(observed$track_statistic) == 20L,
  all(observed$track_statistic$coverage >= 0 & observed$track_statistic$coverage <= 1),
  sum(observed$track_statistic$depth_sum) == sum(intervals$end - intervals$start + 1),
  all(head(observed$fusion_panel_lookup$pos, -1L) == head(by_panel$source_position, -1L)),
  tail(observed$fusion_panel_lookup$reason, 1L) == "not_present")
size <- c(nrow(intervals), nrow(signal), nrow(alignment), nrow(intervals), nrow(by_panel))
run <- function(i) {
  task <- workflows[[i]]
  ms <- replicate(5L, {
    gc(FALSE)
    t <- proc.time()[["elapsed"]]
    task()
    round(1000 * (proc.time()[["elapsed"]] - t), 2L)
  })
  data.frame(workflow = names(workflows)[i], input_rows = size[i],
    output_rows = nrow(observed[[i]]), repeats = length(ms),
    min_ms = min(ms), median_ms = median(ms), max_ms = max(ms))
}
results <- do.call(rbind, lapply(seq_along(workflows), run))
write.csv(results, args[[1L]], row.names = FALSE)
print(results, row.names = FALSE)
invisible(grDevices::dev.off())
