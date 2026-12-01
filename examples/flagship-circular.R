library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

draw_reference_map <- function(reference, overview = FALSE, outside_features = character(),
                               feature_linewidth = 0.18) {
  sequence <- as_ggchord_seq(reference$seq_data, topology = "circular")
  features <- reference$features
  # Order complete entities by their actual source segments, as in the
  # established catalogue. Position still resolves ties by stable source keys.
  features$placement_span <- vapply(seq_len(nrow(features)), function(i) {
    segments <- features$segments[[i]]
    if (is.null(segments) || !nrow(segments)) segments <- features[i, c("start", "end")]
    sum(ifelse(segments$start <= segments$end,
      segments$end - segments$start + 1,
      sequence$length[[1L]] - segments$start + 1 + segments$end))
  }, numeric(1))
  lanes <- position_plasmid_inside(clearance = 0.6, lane_gap = 1.3, order = "priority")
  p <- ggchord(sequence) +
    geom_seq(geometry = "double", thickness = 1.4, linewidth = 0.52, colour = "#292826") +
    geom_feature(
      aes(
        fill = feature_color, shape = feature_shape,
        position_priority = placement_span
      ),
      data = features, id = "annotations", thickness = 5.3, position = lanes,
      colour = "#393635", linewidth = feature_linewidth, segment_boundaries = TRUE
    ) +
    scale_fill_identity() +
    scale_shape_identity() +
    geom_seq_label_center(
      aes(label = paste0(accver, "\n", comma(length), " bp")),
      size = 3.55, fontface = "bold"
    ) +
    scale_seq_continuous(
      name = NULL, labels = label_comma(),
      guide = guide_seq_axis(side = "negative")
    ) +
    layout_annotations(scenario = "plasmid") +
    coord_circular(fit = "labels", clip = "off") +
    theme_ggchord_plasmid()
  label_data <- if (overview) filter(features, type %in% c("CDS", "rep_origin")) else features
  external_labels <- filter(label_data, feature_id %in% outside_features)
  label_data <- filter(label_data, !feature_id %in% outside_features)
  p <- p +
    geom_feature_label(
      aes(label = label, fill = feature_color),
      data = label_data, anchor_layer = "annotations",
      size = if (overview) 3.6 else 3.0,
      outer_size = if (overview) NULL else 3.3,
      segment_colour = "#77736E", segment_linewidth = 0.20,
      label_layout = layout_label_repel(
        region = "on_feature", fallback = c("inside", "outside"),
        side = if (overview) "positive" else "both",
        offset = if (overview) 3 else 0
      )
    )
  if (overview) return(p)

  if (nrow(external_labels)) {
    p <- p +
      geom_feature_label(
        aes(label = label, fill = feature_color),
        data = external_labels, anchor_layer = "annotations", size = 3.3,
        fontface = "bold", segment_colour = "#77736E", segment_linewidth = 0.20,
        label_layout = layout_label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.6, fit = "none"
        )
      )
  }

  if (nrow(reference$sites)) {
    # Group the labels at shared cut boundaries, retaining the member site IDs.
    site_labels <- reference$sites |>
      mutate(cut_boundary = coalesce(cut_top, cut_bottom)) |>
      filter(!is.na(cut_boundary)) |>
      group_by(accver, cut_boundary) |>
      summarise(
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
    p <- p +
      geom_restriction_site(data = reference$sites, id = "cuts", size = 1, colour = "#383535") +
      geom_site_label(
        aes(label = label), data = site_labels, anchor_layer = "cuts",
        size = 3, colour = "#383535",
        segment_colour = "#8A8177", segment_linewidth = 0.19,
        label_layout = layout_label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.6, fit = "none"
        )
      )
  }
  if (nrow(reference$primers)) {
    primers <- reference$primers |>
      mutate(label = paste0(label, " (", start, "–", end, ")"))
    p <- p +
      geom_primer(
        data = primers, id = "primers",
        shape = shape_feature("arrow", head_length = 0.8), fill = "#7852A2",
        colour = "#7852A2", thickness = 0.76
      ) +
      geom_primer_label(
        aes(label = label), anchor_layer = "primers", size = 3, fontface = "bold", colour = "#7852A2",
        segment_colour = "#8D65BB", segment_linewidth = 0.26,
        label_layout = layout_label_repel(
          region = "outside", orientation = "horizontal",
          offset = 2.7, fit = "none"
        )
      )
  }
  p
}

reference <- flagship_circular_example$references[["pUC19"]]
draw_reference_map(reference)
