#' Plotting, data and output contracts
#'
#' [ggchord()] and [geom_seq()] offer two ways to declare the same
#' authoritative reference. Build geometry against that reference even when
#' a plot draws no backbone or uses several backbone layers. Pass feature,
#' link and track observations to their respective layers.
#'
#' @section Plot components:
#' Use [layout_sequences()] for order, display orientation, physical distances
#' and source windows. Use a coordinate system for projection and viewport,
#' a Position for local placement and a label layout for text arrangement.
#' For Dotplot, [layout_dotplot()] defines the query and subject axes.
#' The native ggplot2 facet functions divide observations among panels.
#'
#' Use ordinary ggplot2 aesthetics and visual scales. In a visual mapping,
#' `.data$type` reads the layer's column and
#' `.env$type` reads the variable in the mapping's environment. [scale_for()]
#' assigns a separate visual scale to explicitly named layers.
#' [layout_track()] declares a physical container, [`scale_y_continuous()`][ggplot2::scale_y_continuous]
#' controls its numerical height, and [ggplot2::guide_axis()] explains the
#' resulting scale. [theme_ggchord()] controls appearance.
#'
#' @section Coordinates and identity:
#' Source intervals are one-based and closed. Keep biological strand
#' separate from display orientation. Put relative alignment evidence in the data
#' columns `direction` or `relative_strand`; use layout to change display direction.
#' For link conversion, grouping and ribbon layout, supply one code per row
#' in each direction column. Known codes must agree with each other and
#' with a known strand pair. The codes `same`, `forward`, `+` and `1` agree;
#' `opposite`, `reverse`, `-` and `-1` denote the other direction.
#' Missing values, an empty string, `.`, `?`, `*`, `0` and `unknown` add no
#' evidence and do not override known codes in another column.
#' Interbase cut coordinates count
#' from the boundary before the first residue. Use bp or aa according to
#' the original sequence. Position offsets and track thickness are in mm.
#' Give each referenced layer an explicit identifier. Source entity,
#' display instance and Fusion panel path have separate identities.
#'
#' @section Reproducible output:
#' [export_ggchord_layout()] reports availability for the five stages
#' `source`, `mapped`, `statistic`, `position` and `geometry`.
#' Position records describe logical placements. Supply output dimensions
#' to inspect the rendered geometry, or reuse [measure_ggchord_layout()].
#' [map_ggchord_position()] queries source, local and display coordinates.
#' Preview a composition at saved dimensions with [view_ggchord()] and
#' save it with [ggplot2::ggsave()].
#'
#' @seealso [ggchord_data_contract], [ggchord_layout_contract]
#' @name ggchord_api_contract
NULL
