# Render homepage preview figures from website/home-previews.json.
pkgload::load_all(quiet = TRUE)
source("tools/site-flagships.R")
source("tools/home-previews.R")
home <- jsonlite::read_json("website/home-previews.json")
for (row in home) {
  ggplot2::ggsave(row$file, get(row$object), width = row$width, height = row$height,
    units = "in", dpi = row$dpi, bg = home_paper)
}
