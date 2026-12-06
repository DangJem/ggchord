library(ggchord)
library(ggplot2)

# @section setup
roles <- c("B", "G", "F", "P", "S", "L", "R")
subsets <- lapply(seq_along(roles), function(n) {
  combn(roles, n, simplify = FALSE)
})
entries <- do.call(c, subsets)
labels <- vapply(entries, paste, collapse = "+", FUN.VALUE = "")
reference <- data.frame(accver = c(labels, "target"), length = 100)

for_role <- function(role) {
  present <- vapply(entries, function(entry) role %in% entry, logical(1))
  labels[present]
}

intervals <- function(role, start, end) {
  data.frame(accver = for_role(role), start = start, end = end, strand = "+")
}

backbones <- data.frame(accver = for_role("B"), length = 100)
sites <- data.frame(accver = for_role("S"), pos = 45)
links <- data.frame(qaccver = for_role("L"), qpos = 45, saccver = "target", spos = 55)
ribbons <- data.frame(
  qaccver = for_role("R"), qstart = 20, qend = 33,
  saccver = "target", sstart = 30, send = 45
)

atlas <- ggchord(reference) +
  geom_seq(aes(colour = accver), data = backbones, geometry = "line") +
  geom_gene(aes(fill = accver), data = intervals("G", 15, 30), position = "identity") +
  geom_feature(aes(fill = accver), data = intervals("F", 35, 60), position = "identity") +
  geom_primer(aes(fill = accver), data = intervals("P", 65, 85), position = "identity") +
  geom_site(aes(colour = accver), data = sites, shape = "diamond") +
  geom_link_line(aes(colour = qaccver), data = links, linewidth = 0.8) +
  geom_link_ribbon(aes(fill = qaccver), data = ribbons, gap = 0, alpha = 0.55) +
  coord_chord() +
  scale_seq_continuous(guide = "none") +
  theme(
    legend.position = "right",
    legend.key.width = grid::unit(18, "mm"),
    legend.key.height = grid::unit(10, "mm"),
    legend.key.spacing = grid::unit(1, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.text = element_text(size = 10)
  )

atlas_page <- function(sizes) {
  keys <- labels[lengths(entries) %in% sizes]
  plot <- atlas + scale_colour_manual(
    aesthetics = c("colour", "fill"),
    values = setNames(rep("#347D83", length(labels)), labels),
    limits = labels, breaks = keys, name = NULL,
    guide = guide_legend(ncol = 4, position = "right")
  )
  table <- ggplotGrob(plot)
  box <- table$grobs[[which(table$layout$name == "guide-box-right")]]
  guide <- box$grobs[[which(box$layout$name == "guides")]]
  columns <- unique(guide$layout$l[startsWith(guide$layout$name, "label-")])
  guide$widths[columns] <- grid::unit(26, "mm")
  guide$vp <- NULL
  grid::grobTree(guide, vp = grid::viewport(x = grid::unit(.5, "npc") - grid::unit(3, "mm"),
    width = sum(guide$widths), height = sum(guide$heights)))
}

singles_pairs <- atlas_page(1:2)
# @step singles-pairs plot singles_pairs
triples <- atlas_page(3)
# @step triples plot triples
fours <- atlas_page(4)
# @step fours plot fours
dense <- atlas_page(5:7)
dense
