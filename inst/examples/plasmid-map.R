library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

# Reuse this recipe with one reference and an ordinary interval table.
# start/end are one-based and inclusive. Joined locations use segments.
draw_plasmid_map <- function(sequence, features, sites = NULL, primers = NULL,
                             overview = FALSE, outside_features = character(),
                             feature_linewidth = 0.32) {
  sequence <- as_ggchord_seq(sequence, seq_unit = "bp", topology = "circular")
  if (nrow(sequence) != 1L) stop("Select one reference for this map.")
  features <- as_ggchord_feature(features, seq_unit = "bp")
  for (observations in list(features, sites, primers)) {
    if (NROW(observations) && (!"seq_id" %in% names(observations) ||
        any(!observations$seq_id %in% sequence$seq_id))) {
      stop("Each observation must belong to the selected reference.")
    }
  }

  # Explicit source styles win. For a plain table choose a stable colour
  # by type, and draw an arrow only when the source supplies direction.
  types <- as.character(features$type)
  if (!length(types)) types <- rep(NA_character_, nrow(features))
  defaults <- unname(pal_feature_type(types)[types])
  if (is.null(features$feature_color)) features$feature_color <- defaults
  features$feature_color <- coalesce(as.character(features$feature_color), defaults, "#B8BDC3")
  shape <- if_else(features$strand == ".", "block", "arrow_block")
  if (is.null(features$feature_shape)) features$feature_shape <- shape
  features$feature_shape <- coalesce(as.character(features$feature_shape), shape)
  if (is.null(features$label)) features$label <- features$anno
  if (is.null(features$label)) features$label <- rep(NA_character_, nrow(features))
  include <- !is.na(features$label) & nzchar(features$label)
  if (overview) include <- include & types %in% c("CDS", "rep_origin")
  external <- rep(FALSE, nrow(features))
  if (length(outside_features)) {
    if (!all(outside_features %in% features$feature_id[include]))
      stop("outside_features must match feature_id values in the labelled features.")
    external <- features$feature_id %in% outside_features
  }
  features$inner_label <- if_else(include & !external, as.character(features$label), NA_character_)
  features$outer_label <- if_else(include & external, as.character(features$label), NA_character_)
  # Order complete entities by their actual source segments, as in the
  # established catalogue. Position still resolves ties by stable source keys.
  features$placement_span <- vapply(seq_len(nrow(features)), function(i) {
    segments <- features$segments[[i]]
    if (is.null(segments) || !nrow(segments)) segments <- features[i, c("start", "end")]
    sum(ifelse(segments$start <= segments$end,
      segments$end - segments$start + 1,
      sequence$length[[1L]] - segments$start + 1 + segments$end))
  }, numeric(1))
  features$placement_priority <- features$placement_span
  if (!is.null(features$display_priority)) {
    if (!is.numeric(features$display_priority) && !is.logical(features$display_priority))
      stop("display_priority must be numeric or logical.")
    rank_keys <- data.frame(priority = coalesce(as.numeric(features$display_priority), 0),
      span = features$placement_span)
    features$placement_priority <- dense_rank(rank_keys)
  }
  lanes <- position_lanes(side = "inside", clearance = 0.6, order = "priority")
  p <- ggchord(sequence, aes(seq_id = seq_id, length = length, topology = topology)) +
    geom_seq(shape = "double", thickness = 1.4, linewidth = 0.52, colour = "#292826") +
# @section feature-layer
    geom_feature(
      aes(
        seq_id = seq_id, start = start, end = end, strand = strand,
        fill = feature_color, shape = feature_shape,
        position_priority = placement_priority
      ),
      data = features, id = "annotations", thickness = 5.3, position = lanes,
      colour = "#393635", linewidth = feature_linewidth, segment_boundaries = TRUE
    ) +
# @section style-scales
    scale_fill_identity() +
    scale_shape_identity() +
    geom_seq_label_circle_center(
      aes(label = paste0(seq_id, "\n", comma(length), " bp")),
      size = 3.55, fontface = "bold"
    ) +
    scale_seq_continuous(
      name = NULL, labels = label_comma(),
      guide = guide_seq_axis(side = "negative")
    ) +
    layout_annotations(preset = "circular_inside") +
    coord_circular(fit = "labels", clip = "off") +
    theme_ggchord_plasmid()
  if (any(include & !external)) p <- p +
    geom_feature_label(
      aes(label = inner_label, fill = feature_color),
      repeats = "collect", layer = "annotations",
      size = if (overview) 3.6 else 3.0,
      outside_size = if (overview) NULL else 3.3,
      segment_colour = "#77736E", segment_linewidth = 0.20,
      label_layout = label_repel(
        region = "on_feature", fallback = c("inside", "outside"),
        side = if (overview) "positive" else "both",
        offset = if (overview) 3 else 0
      )
    )
  if (overview) return(p)

  if (any(include & external)) {
    p <- p +
      geom_feature_label(
        aes(label = outer_label, fill = feature_color),
        repeats = "collect", layer = "annotations", size = 3.3,
        fontface = "bold", segment_colour = "#77736E", segment_linewidth = 0.20,
        label_layout = label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.6, fit = "none"
        )
      )
  }

  if (NROW(sites)) {
    # Keep each contributing record identifiable when the file has no IDs.
    if (is.null(sites$site_id)) sites$site_id <- paste0("row-", seq_len(nrow(sites)))
    if (is.null(sites$enzyme)) sites$enzyme <- sites$label
    if (is.null(sites$enzyme)) stop("Supply an enzyme or label for each cut.")
    if (is.null(sites$cut_top)) sites$cut_top <- NA_real_
    if (is.null(sites$cut_bottom)) sites$cut_bottom <- NA_real_
    # Group the labels at shared cut boundaries, retaining the member site IDs.
    # @section site-labels
    site_labels <- sites |>
      mutate(cut_boundary = coalesce(cut_top, cut_bottom)) |>
      filter(!is.na(cut_boundary)) |>
      group_by(seq_id, cut_boundary) |>
      summarise(
        across(any_of("pos"), first),
        cut_top = first(cut_top),
        cut_bottom = first(cut_bottom),
        enzymes = paste(unique(enzyme), collapse = " – "),
        source_members = list(site_id),
        site_id = first(site_id),
        .groups = "drop"
      ) |>
      mutate(
        enzyme_label = enzymes,
        coordinate_label = paste0("(", cut_boundary, ")"),
        label = paste(enzymes, coordinate_label)
      )
    # @section cut-layers
    p <- p +
      geom_site_label(
        aes(seq_id = seq_id, boundary = cut_boundary, label = label),
        data = site_labels, layer = NULL, id = "cut_labels",
        size = 3, colour = "#383535",
        segment_colour = "#8A8177", segment_linewidth = 0.19,
        label_layout = label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.6, fit = "none"
        )
      )
  }
  if (NROW(primers)) {
    primers <- primers |>
      mutate(label = paste0(label, " (", start, "–", end, ")"))
    p <- p +
      geom_primer(
        aes(seq_id = seq_id, start = start, end = end, strand = strand),
        data = primers, id = "primers",
        shape = shape_spec("arrow", head_length = 0.8), fill = "#7852A2",
        colour = "#7852A2", thickness = 0.76
      ) +
      geom_primer_label(
        aes(label = label), layer = "primers", size = 3, fontface = "bold", colour = "#7852A2",
        segment_colour = "#8D65BB", segment_linewidth = 0.26,
        label_layout = label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.7, fit = "none"
        )
      )
  }
  p
}
