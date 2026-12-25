library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "GFGPGMTVETVV", S2 = "GFGPGMTVETIV", S3 = "GFGPGLTVETVV", S4 = "GFGPGLSVETIL"),
  alphabet = "AA", alignment_id = "corr"
)

base_p <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("AA", palette = "chemistry", guide = "none") +
  coord_grid(ratio = 1.0)

p_raw <- base_p + geom_logo(method = "bits", correction = FALSE) + labs(title = "bits | correction = FALSE")
p_cor <- base_p + geom_logo(method = "bits", correction = TRUE) + labs(title = "bits | correction = TRUE")

ggchord_fusion(list(raw = p_raw, cor = p_cor), layout = layout_fusion_grid(ncol = 1, gap = 3))
