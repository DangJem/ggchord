#' Colour residue cells by alphabet
#'
#' @param alphabet DNA, RNA or AA.
#' @param name Fill legend title. The default is the alphabet name.
#' @param values Optional named colours overriding the defaults for those symbols.
#' @param na.value Colour for missing or unmapped values.
#' @param guide A standard discrete guide.
#' @param palette For DNA and RNA, choose `"default"`, `"nucleotide"`,
#'   `"base_pairing"` or `"purine_pyrimidine"`. For AA, choose
#'   `"default"`, `"chemistry"`, `"chemistry2"`, `"clustalx_static"`
#'   or `"taylor"`.
#' @param ... Additional options for a discrete fill scale.
#' @return An ordinary ggplot2 fill scale.
#' @details The DNA defaults are red A, blue C, yellow G and green T.
#'   A symbol receives the same colour in either case. Supply named `values`
#'   to replace individual symbol colours.
#'   Base pairing groups A with T or U, and C with G. Purine/pyrimidine
#'   groups A with G, and C with T or U. These are categorical colours.
#'   The ClustalX preset uses a static lookup independent of column composition.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-GT", B = "ACTGT"), alphabet = "DNA")
#' ggchord(
#'   alignment_cells(aln),
#'   aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
#'       letter = letter, alphabet = alphabet, alignment_id = alignment_id)
#' ) +
#'   geom_grid() +
#'   scale_fill_residue("DNA", values = c(G = "#D9A400")) +
#'   coord_grid()
scale_fill_residue <- function(alphabet = "DNA", name = ggplot2::waiver(), values = NULL, na.value = "#B8C1C5", guide = "legend", palette = "default", ...) {

  ggchord_check_argument_names(sys.call(), sys.function(), scale_fill_manual)
  ggchord_scale_residue(scale_fill_manual, "scale_fill_residue()", alphabet,
    name, values, na.value, guide, palette, list(...))
}

#' Colour residue lettering by alphabet
#'
#' @inheritParams scale_fill_residue
#' @return An ordinary ggplot2 colour scale.
#' @export
#' @examples
#' cells <- as_ggchord_grid(c(A = "ACGTN"))
#' ggchord(
#'   cells,
#'   aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
#'       letter = letter, alphabet = alphabet)
#' ) +
#'   geom_grid(aes(colour = letter), representation = "text") +
#'   scale_colour_residue(palette = "purine_pyrimidine") +
#'   coord_grid()
scale_colour_residue <- function(alphabet = "DNA", name = ggplot2::waiver(), values = NULL, na.value = "#B8C1C5", guide = "legend", palette = "default", ...) {

  ggchord_check_argument_names(sys.call(), sys.function(), ggplot2::scale_colour_manual)
  ggchord_scale_residue(ggplot2::scale_colour_manual, "scale_colour_residue()", alphabet,
    name, values, na.value, guide, palette, list(...))
}

ggchord_scale_residue <- function(scale, caller, alphabet, name, values, na.value, guide, palette, dots) {
  alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  ggchord_check_param_names(dots, c("breaks", "labels", "limits", "drop", "na.translate",
    "expand", "call", "super"), caller)
  palette <- pal_residue(alphabet, values, palette)
  letters <- palette[names(palette) != tolower(names(palette))]
  palette <- c(palette, setNames(letters, tolower(names(letters))))
  if (!is.character(na.value) || length(na.value) != 1L || is.na(na.value))
    ggchord_stop("na.value must be one colour")
  tryCatch(col2rgb(c(palette, na.value)), error = function(e)
    ggchord_stop(caller, ": ", conditionMessage(e)))
  if (is_waiver(name)) name <- alphabet
  # Already evaluated arguments may include language objects such as plotmath titles.
  do.call(scale, c(list(name = name, values = palette, na.value = na.value, guide = guide), dots),
    quote = TRUE)
}

#' Colours for residue symbols
#' @inheritParams scale_fill_residue
#' @return A named vector of colours for the selected alphabet, including gaps.
#' @export
pal_residue <- function(alphabet = "DNA", values = NULL, palette = "default") {

  ggchord_check_argument_names(sys.call(), sys.function())
  alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  schemes <- if (alphabet == "AA") c("chemistry", "chemistry2", "clustalx_static", "taylor") else
    c("nucleotide", "base_pairing", "purine_pyrimidine")
  scheme <- ggchord_match_choice(palette, c("default", schemes), "palette")
  allowed <- if (alphabet == "AA") c(LETTERS, "*", "-", ".") else
    strsplit(if (alphabet == "RNA") "ACGURYSWKMBDHVN-." else "ACGTRYSWKMBDHVN-.", "")[[1L]]
  palette <- setNames(rep("#B8C1C5", length(allowed)), allowed)
  if (alphabet == "AA") {
    groups <- list("#E41A1C" = c("D", "E"), "#377EB8" = c("K", "R", "H"),
      "#4DAF4A" = c("S", "T", "N", "Q"), "#FFB000" = c("A", "V", "I", "L", "M", "F", "W", "Y"),
      "#984EA3" = "C", "#999999" = "G", "#A65628" = "P", "#222222" = "*")
    for (colour in names(groups)) palette[groups[[colour]]] <- colour
    if (scheme %in% c("chemistry", "chemistry2")) {
      colours <- if (scheme == "chemistry") c("#109648", "#5E239D", "#255C99", "#D62839", "#221E22") else
        c("#058644", "#720091", "#0046C5", "#C5003E", "#2E2E2E")
      letters <- strsplit("GSTYCNQKRHDEPAWFLIMV", "", fixed = TRUE)[[1L]]
      palette[letters] <- rep(colours, c(5, 2, 3, 2, 8))
    } else if (scheme == "clustalx_static") {
      letters <- strsplit("WLVIMFARKTSNQDEHYCGP", "", fixed = TRUE)[[1L]]
      palette[letters] <- rep(c("#197FE5", "#E53319", "#19CC19", "#CC4CCC",
        "#19B2B2", "#E57F7F", "#E5994C", "#B0B000"), c(7, 2, 4, 2, 2, 1, 1, 1))
    } else if (scheme == "taylor") {
      letters <- strsplit("DSTGPCAVILMFYWHRKNQE", "", fixed = TRUE)[[1L]]
      palette[letters] <- c("#FF0000", "#FF3300", "#FF6600", "#FF9900", "#FFCC00",
        "#FFFF00", "#CCFF00", "#99FF00", "#66FF00", "#33FF00", "#00FF00", "#00FF66",
        "#00FFCC", "#00CCFF", "#0066FF", "#0000FF", "#6600FF", "#CC00FF", "#FF00CC", "#FF0066")
    }
  } else if (alphabet == "RNA") {
    palette[c("A", "C", "G", "U")] <- c("#4DAF4A", "#377EB8", "#FFB000", "#E41A1C")
  } else {
    palette[c("A", "C", "G", "T")] <- c("#FF6D6D", "#769DCC", "#F2BE3C", "#74CE98")
  }
  if (alphabet != "AA" && scheme != "default")
    palette[head(allowed, 4L)] <- switch(scheme,
      nucleotide = c("#109648", "#255C99", "#F7B32B", "#D62839"),
      base_pairing = c("#FF8C00", "#0000FF", "#0000FF", "#FF8C00"),
      purine_pyrimidine = c("#009E73", "#CC79A7", "#009E73", "#CC79A7"))
  palette[c("-", ".")] <- "transparent"
  if (!is.null(values)) {
    if (!is.character(values) || is.null(names(values)) || anyNA(values) ||
        anyNA(names(values)) || anyDuplicated(toupper(names(values))) ||
        any(!toupper(names(values)) %in% allowed))
      ggchord_stop("values must provide colours for distinct valid residue symbols")
    palette[toupper(names(values))] <- values
  }
  tryCatch(col2rgb(palette), error = function(e)
    ggchord_stop("pal_residue(): ", conditionMessage(e)))
  palette
}
