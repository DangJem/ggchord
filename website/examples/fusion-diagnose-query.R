library(ggchord)

seqs <- data.frame(seq_id = "A", length = 1000, domain_type = "cell")
genes <- data.frame(
  seq_id = "A",
  start = c(180, 320, 740),
  end = c(280, 440, 860),
  strand = c("+", "-", "+")
)

overview <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
  coord_collinear()

comp <- fusion_magnify_auto(
  overview,
  region = data.frame(seq_id = "A", start = 150, end = 480),
  expand = 80,
  level = "feature",
  layout = layout_fusion_grid(ncol = 1, heights = c(1, 1), gap = 6)
)

diag <- diagnose_ggchord(comp, width = 8, height = 4, units = "in", device = "pdf")
exp_res <- export_ggchord_layout(
  comp,
  stages = c("source", "geometry"),
  width = 8, height = 4, units = "in", device = "pdf"
)

list(
  measurement_status = exp_res$measurement$status,
  n_issues = nrow(diag$issues),
  zoom_region = exp_res$geometry$zoom_regions[, c(
    "seq_id", "start", "end",
    "detail_start", "detail_end",
    "effective_level", "level_reason", "window_status"
  )]
)
