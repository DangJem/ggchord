# Run from the repository root. Print this device's observations as a TSV.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
library(ggplot2)
registry <- jsonlite::read_json("website/flexible-parameters.json")
refs <- data.frame(accver = c("A", "B"), length = 100)
features <- data.frame(
  accver = rep(refs$accver, each = 4),
  start = c(10, 11, 42, 73), end = c(38, 45, 61, 83),
  strand = "+", feature_id = paste0("f", 1:8), category = c("g", "g", "g", "h"),
  lane = c(1, 2, 2, 3), frame = c(1, 2, 2, 3)
)
pairs <- data.frame(qaccver = c("A", "B"), qstart = c(10, 35), qend = c(25, 50),
  saccver = c("B", "A"), sstart = c(5, 70), send = c(20, 85), qstrand = "+", sstrand = "+")
points <- data.frame(qaccver = c("A", "B"), qpos = c(20, 60),
  saccver = c("B", "A"), spos = c(35, 15))
signal <- data.frame(accver = rep(refs$accver, each = 2), pos = c(20, 40, 30, 50), value = c(0, 2, 2, 0))
base <- ggchord(refs)
rows <- base + geom_seq_arrow() + coord_collinear()

position_plot <- function(api, field, value) {
  args <- setNames(list(value), field)
  p <- base + geom_seq() + coord_collinear()
  data <- features
  mapping <- switch(api,
    position_feature_by_category = aes(position_category = category),
    position_feature_manual_lanes = aes(position_lane = lane),
    position_reading_frames = aes(position_frame = frame),
    position_transcript_lanes = aes(position_unit = feature_id),
    aes())
  if (api == "position_site_spread") {
    sites <- if (field == "max_displacement")
      data.frame(accver = c("A", "A", "B"), pos = c(30, 30, 50), site_id = letters[1:3])
    else data.frame(accver = c("A", "A", "B", "B"), pos = c(25, 26, 62, 63), site_id = letters[1:4])
    args$side <- "both"
    return(p + geom_site(data = sites, size = if (field == "max_displacement") 3 else 2,
      position = do.call(api, args)))
  }
  if (api == "position_link_endpoints")
    return(p + geom_link_line(data = points, position = do.call(api, args)))
  if (api == "position_feature_follow") {
    p <- p + geom_feature(data = data, id = "target", position = position_feature_avoid_overlap())
    args$layer <- "target"
    args$by <- "feature_id"
  }
  if (api == "position_transcript_lanes") args$compact <- TRUE
  if (api %in% c("position_plasmid_inside", "position_plasmid_outside")) {
    p <- ggchord(refs[1,, drop = FALSE]) + geom_seq() + coord_circular()
    data <- if (field == "padding") data.frame(accver = "A", start = c(2, 26, 53, 75),
      end = c(24, 48, 72, 90), feature_id = letters[1:4]) else subset(features, accver == "A")
  }
  p + geom_feature(mapping, data = data, position = do.call(api, args))
}

geometry_plot <- function(api, field, value) {
  args <- setNames(list(value), field)
  if (api == "segment_ggchord_data") {
    loci <- data.frame(accver = "A", start = c(1,40), end = c(30,70),
      locus_id = c("left", "right"), row_id = "row1")
    seg <- segment_ggchord_data(ggchord_data(refs[1,, drop = FALSE]), loci, orientation = value)
    return(ggchord(seg$data$sequences) + geom_seq_arrow() + seg$layout + coord_collinear())
  }
  if (api == "layout_sequences") {
    coord <- if (field == "row_gap") coord_collinear() else coord_chord()
    return(base + geom_seq_arrow() + do.call(api, args) + coord)
  }
  if (api == "geom_seq_break") {
    windows <- data.frame(accver = c("A", "B"), instance_id = c("first", "last"),
                          start = c(1, 20), end = c(75, 100))
    return(base + layout_sequences(windows = windows) + geom_seq_arrow() +
      do.call(geom_seq_break, args) + coord_collinear())
  }
  if (api == "geom_seq") {
    args$geometry <- "band"
    return(base + do.call(api, args) + coord_collinear())
  }
  if (api == "geom_link_ribbon") {
    args$data <- pairs
    return(base + geom_seq_arrow() + do.call(api, args) + coord_chord())
  }
  if (api %in% c("geom_feature", "geom_gene", "geom_primer", "geom_seq_region")) {
    args$data <- features
    return(rows + do.call(api, args))
  }
  if (api %in% c("layout_label_fixed", "layout_label_repel")) {
    if (field == "along") args$offset <- 5
    if (field != "side") args$side <- "negative" else args$offset <- 6
    return(base + geom_seq_arrow() + geom_seq_label(label_layout = do.call(api, args)) +
      coord_chord(fit = "labels"))
  }
  if (api == "layout_dotplot") {
    args$x_order <- args$y_order <- refs$accver
    return(base + geom_alignment_segment(data = pairs) + do.call(api, args) + coord_dotplot())
  }
  if (api == "layout_track")
    return(rows + geom_track_col(aes(x = pos, y = value), data = signal, width = 4, track = "s") +
      do.call(api, c(list(id = "s"), args)))
  stopifnot(api == "add_track")
  track_layer <- geom_track_col(aes(x = pos, y = value), data = signal, width = 4)
  rows + do.call(api, c(list(track_layer), args))
}

observe <- function(plot) {
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  tryCatch({
    ggsave(file, plot, width = 7, height = 5, dpi = 72)
    unname(tools::md5sum(file))
  }, error = function(e) paste("ERROR", conditionMessage(e)))
}

values <- c(size = 4, orientation = -1, x_orientation = -1, y_orientation = -1, x_gap = 12,
  y_gap = 12, angular_gap = 30, row_gap = 15, radius = .75, curvature = .6, thickness = 7,
  gap = 7, offset = 6, along = 8, max_displacement = 7, lane_gap = 4, padding = 6,
  clearance = 6, band_gap = 6, lane_pitch = 6, query_offset = 6, subject_offset = 6)
results <- list()
for (api in names(registry)) for (field in names(registry[[api]])) {
  make_plot <- if (startsWith(api, "position_")) position_plot else geometry_plot
  value <- if (field == "side") "negative" else unname(values[[field]])
  if (api == "position_site_spread" && field == "padding") value <- 1
  if (startsWith(api, "position_plasmid_") && field == "padding") value <- 12
  keyed <- c(A = value)
  control <- eval(formals(getExportedValue("ggchord", api))[[field]])
  equivalent <- as.list(keyed)
  if (api == "segment_ggchord_data") {
    keyed <- c(right = -1)
    equivalent <- c(left = 1, right = -1)
  } else if (startsWith(api, "position_")) {
    equivalent <- list(sequence = keyed)
    if (field == "max_displacement") control <- 0
  } else if (api == "layout_sequences") {
    equivalent <- list(source = keyed)
  } else if (api == "layout_dotplot") {
    equivalent <- c(B = if (endsWith(field, "orientation")) 1 else 0, keyed)
  } else if (startsWith(api, "layout_label_") && field != "side") {
    keyed <- c(A = 8, B = 4)
    equivalent <- as.list(keyed)
    control <- c(A = 4, B = 8)
  }
  run <- function(arg) observe(make_plot(api, field, arg))
  results[[length(results) + 1L]] <- data.frame(api, parameter = field,
    keyed = run(keyed), equivalent = run(equivalent), control = run(control),
    unknown_reference = run(c(X = value)))
}
write.table(do.call(rbind, results), file = stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
