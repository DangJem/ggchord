# Imports used by implementation code. The public aes() re-export is documented below.
#' @importFrom ggplot2 aes after_stat continuous_scale
#' @importFrom ggplot2 discrete_scale el_def element_blank element_line element_rect element_text
#' @importFrom ggplot2 expansion ggplot ggplotGrob ggplot_build ggplot_gtable ggproto
#' @importFrom ggplot2 ggproto_parent guide_axis guide_colourbar guide_coloursteps
#' @importFrom ggplot2 guide_legend guides is_waiver labs last_plot layer margin position_identity
#' @importFrom ggplot2 rel scale_colour_gradientn scale_colour_manual scale_fill_gradientn
#' @importFrom ggplot2 scale_fill_identity scale_fill_manual scale_x_continuous scale_y_continuous
#' @importFrom ggplot2 set_last_plot stage theme theme_void update_ggplot waiver
#' @importFrom grDevices col2rgb dev.cur dev.size
#' @importFrom grid convertHeight convertUnit convertWidth gList gpar grid.draw grobHeight
#' @importFrom grid grobTree grobWidth is.unit nullGrob polygonGrob popViewport pushViewport
#' @importFrom grid rectGrob segmentsGrob textGrob unit unitType viewport
#' @importFrom rlang abort as_label as_name as_string eval_tidy get_env get_expr is_call is_quosure
#' @importFrom rlang is_reference is_string is_symbol new_quosure quo quo_set_expr sym
#' @importFrom scales alpha
#' @importFrom stats approx ave complete.cases median setNames
#' @importFrom utils globalVariables head modifyList tail
NULL

#' Map data to visual properties
#'
#' Use the original [ggplot2::aes()] function to map columns in a layer's
#' data to visual properties such as colour, fill or size. Load ggchord to
#' make these mappings directly. Supply a constant style outside aes().
#'
#' @name aes
#' @usage aes(x, y, ...)
#' @param x,y Optional horizontal and vertical position mappings.
#' @param ... Other aesthetic mappings, evaluated in the layer data.
#' @return A ggplot2 aesthetic mapping.
#' @examples
#' refs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
#' ggchord(refs) + geom_seq(aes(colour = seq_id)) + coord_collinear()
#' @export
ggplot2::aes
