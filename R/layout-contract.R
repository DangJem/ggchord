#' Reference frames, display instances and rendered geometry
#'
#' A reference frame records the complete length and unit of each
#' accession. A display instance identifies one rendering of the reference
#' or a source window. Several instances may draw the same source interval.
#'
#' @section Stages:
#' [export_ggchord_layout()] returns five optional stages. Source contains
#' the table selected for the layer. Mapped contains the resolved data
#' roles. Statistic contains computed records and their source membership.
#' Position contains the authoritative body and label placements, their
#' policies, regions, offsets and final states. Geometry contains projected
#' components. Position coordinates use panel-local mm, while source anchors
#' retain their biological coordinate type. Stage status distinguishes a
#' successful empty table from an unavailable or failed stage. Give the
#' geometry stage explicit dimensions and a device for measured results.
#'
#' @section Coordinate spaces:
#' [map_ggchord_position()] converts between source, local and display
#' space. Use the instance ID for a particular occurrence of a repeated
#' window. Dotplot lookups select the appropriate query or subject axis.
#' Use a panel path to address each level of a Fusion. Unrepresented
#' positions carry a reason alongside their missing result.
#'
#' @section Units and provenance:
#' Keep source coordinates and physical geometry separate. Sequence
#' lengths, windows and intervals use the declared bp or aa unit. Physical
#' thickness, spacing and offsets use mm. The measurement record describes
#' the device or assumptions used for a result. Aggregates and cropped
#' entities retain the original rows or their member sets.
#'
#' @seealso [ggchord_api_contract], [ggchord_data_contract],
#'   [export_ggchord_layout()], [diagnose_ggchord()]
#' @name ggchord_layout_contract
NULL
