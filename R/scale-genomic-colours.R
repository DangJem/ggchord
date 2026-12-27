#' Colour sequence identifiers
#'
#' Use the ggchord sequence palette on a discrete colour aesthetic. In a
#' ggchord plot each registered reference keeps its colour across layers,
#' including layers displaying a subset of references. On a plain ggplot
#' colours follow the scale limits.
#'
#' Mapping both backbone colour and feature fill to `seq_id` composes their
#' glyphs when the discrete scales train the same ordered category keys and
#' their guides are compatible. Each channel keeps its own palette. Use
#' `aesthetics = c("colour", "fill")` to supply one explicit scale for both
#' channels, for example to set a common title or limits.
#' @param name Legend title.
#' @param ... Additional arguments for the underlying ggplot2 discrete scale,
#'   such as `limits`, `breaks`, `labels`, `na.value`, or `guide`.
#' @param aesthetics The colour or fill aesthetics to control.
#' @return A ggplot2 scale that can also be used inside [scale_for()].
#' @export
#' @examples
#' ggchord(seq_data_example, aes(seq_id = seq_id, length = length)) +
#'   geom_seq(aes(colour = seq_id)) +
#'   scale_colour_sequence(name = "Sequence")
#'
#' ggchord(seq_data_example, aes(seq_id = seq_id, length = length)) +
#'   geom_seq(aes(colour = seq_id)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = seq_id),
#'     data = gene_data_example
#'   )
scale_colour_sequence <- function(name = ggplot2::waiver(), ..., aesthetics = "colour") {

  scale <- discrete_scale(aesthetics, palette = pal_ggchord, name = name, ...)
  scale$ggchord_palette <- "sequence"
  scale
}

#' Colour features by biological strand
#'
#' Forward and reverse strands use red and blue. Bidirectional features use
#' purple and undirected features use grey.
#' @inheritParams scale_colour_sequence
#' @inherit scale_colour_sequence return
#' @export
#' @examples
#' ggchord(seq_data_example, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
#'     data = gene_data_example
#'   ) +
#'   scale_fill_strand(name = "Strand")
scale_fill_strand <- function(name = ggplot2::waiver(), ..., aesthetics = "fill") {

  scale_fill_manual(name = name, values = pal_strand(), aesthetics = aesthetics, ...)
}

#' Colour genomic feature types
#'
#' Known feature types use the plasmid palette. Other type names receive a
#' colour derived from their spelling, so their colours remain stable when
#' filtering data or adding types. Missing types use the scale's `na.value`.
#' Built-in types match regardless of case. The legend keeps the source
#' spelling. Distinct names can share a colour.
#' For files that already assign colours to individual features, map the
#' colour column to `fill` and use [ggplot2::scale_fill_identity()].
#' @inheritParams scale_colour_sequence
#' @inherit scale_colour_sequence return
#' @export
#' @examples
#' features <- transform(gene_data_example, type = "CDS")
#' ggchord(seq_data_example, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = type),
#'     data = features
#'   ) +
#'   scale_fill_feature_type()
scale_fill_feature_type <- function(name = ggplot2::waiver(), ..., aesthetics = "fill") {

  scale <- discrete_scale(aesthetics, palette = ggchord_feature_type_palette,
    name = name, ...)
  scale
}

ggchord_feature_type_palette <- function(self, n) {
  keys <- as.character(self$get_limits())
  keys <- keys[!is.na(keys)]
  pal_feature_type(keys)
}

#' Genomic feature type palette
#'
#' Preset lookup ignores letter case, so source labels such as `"CDS"`
#' and `"tRNA"` match the `"cds"` and `"trna"` keys in [pal_plasmid()].
#' Other names get a stable colour from their spelling. Use the `type`
#' column of [find_common_features()] directly.
#' @param types Feature type names in the spelling used by the input data.
#' @return One colour per distinct, nonmissing name, in first appearance
#'   order. Names retain their input spelling.
#' @export
pal_feature_type <- function(types) {
  keys <- unique(as.character(types[!is.na(types)]))
  palette <- pal_plasmid()
  values <- unname(palette[chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", keys)])
  extra <- keys[is.na(values)]
  if (length(extra)) {
    hashes <- vapply(enc2utf8(extra), function(key) {
      hash <- 0
      for (code in utf8ToInt(key)) hash <- (hash * 131 + code) %% 2147483647
      (hash * 48271) %% 2147483647
    }, numeric(1))
    # Vary lightness and chroma as well as hue for large custom vocabularies.
    values[is.na(values)] <- grDevices::hcl(
      h = hashes %% 360, c = 42 + floor(hashes / 360) %% 24,
      l = 50 + floor(hashes / 8640) %% 22
    )
  }
  setNames(values, keys)
}

#' Colour ribbons by percentage identity
#'
#' Map percentage identity to a stepped purple-to-yellow fill. The default
#' guide displays intervals in proportion to their widths.
#' @param name Legend title.
#' @param ... Additional arguments for [ggplot2::scale_fill_stepsn()].
#' @param limits Numeric limits of the percentage domain.
#' @param breaks Numeric boundaries of the identity intervals.
#' @param binned Whether to use discrete colour intervals.
#' @param guide A fill guide. The default uses a proportional stepped colour bar.
#' @inherit scale_colour_sequence return
#' @export
#' @examples
#' ggchord(seq_data_example, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, fill = identity_pct),
#'     data = ribbon_data_example
#'   ) +
#'   scale_fill_identity_pct()
scale_fill_identity_pct <- function(name = "Identity (%)", ..., limits = c(0, 100),
    breaks = c(0, 50, 80, 90, 95, 100), guide = ggplot2::waiver(), binned = TRUE) {
  ggchord_identity_scale("fill", name, limits, breaks, guide, binned, ...)
}

ggchord_identity_scale <- function(aesthetic, name, limits, breaks, guide, binned, ...) {
  if (!is.logical(binned) || length(binned) != 1L || is.na(binned))
    ggchord_stop("binned must be TRUE or FALSE")
  automatic <- is_waiver(guide)
  if (automatic) guide <- ggchord_identity_guide(aesthetic = aesthetic, binned = binned,
    breaks = breaks, limits = limits)
  fn <- if (binned) {
    if (aesthetic == "fill") ggplot2::scale_fill_stepsn else ggplot2::scale_colour_stepsn
  } else if (aesthetic == "fill") ggplot2::scale_fill_gradientn else ggplot2::scale_colour_gradientn
  scale <- fn(name = name, colours = if (binned) pal_identity_pct_binned() else
    pal_identity_pct_continuous(), limits = limits, breaks = breaks, guide = guide, ...)
  if (automatic) {
    scale$ggchord_palette <- "identity_pct"
    scale$ggchord_identity_binned <- binned
    scale$ggchord_identity_breaks <- breaks
    scale$ggchord_identity_limits <- limits
  }
  scale
}

#' @rdname scale_colour_sequence
#' @export
scale_fill_sequence <- function(name = ggplot2::waiver(), ..., aesthetics = "fill") {
  scale_colour_sequence(name, ..., aesthetics = aesthetics)
}

#' @rdname scale_fill_strand
#' @export
scale_colour_strand <- function(name = ggplot2::waiver(), ..., aesthetics = "colour") {
  scale_fill_strand(name, ..., aesthetics = aesthetics)
}

#' @rdname scale_fill_feature_type
#' @export
scale_colour_feature_type <- function(name = ggplot2::waiver(), ..., aesthetics = "colour") {
  scale_fill_feature_type(name, ..., aesthetics = aesthetics)
}

# Resolve reference order and legend dimensions once the plot exists.
ggchord_prepare_domain_scale <- function(scale, plot, guide_overrides = NULL) {
  if (is.null(scale$ggchord_palette)) return(scale)
  copy <- scale$clone()
  if (identical(copy$ggchord_palette, "sequence")) {
    layout <- plot$ggchord$ref$layout
    palette <- layout$legend_seq_colors %||% layout$seq_colors
    if (length(palette)) {
      copy$palette <- function(self, n) {
        extra <- setdiff(as.character(stats::na.omit(self$get_limits())), names(palette))
        if (!length(extra)) return(palette)
        colours <- pal_ggchord(length(palette) + length(extra))
        c(palette, setNames(tail(colours, length(extra)), extra))
      }
    }
  } else if (identical(copy$ggchord_palette, "identity_pct")) {
    # Guides$setup uses an explicit plot guide before the scale's guide.
    # Avoid measuring an automatic guide that will never be drawn.
    supplied <- vapply(copy$aesthetics, function(aes) !is.null(guide_overrides[[aes]]), logical(1))
    if (!all(supplied)) copy$guide <- ggchord_identity_guide(
      plot, copy$aesthetics[1L],
      binned = !identical(copy$ggchord_identity_binned, FALSE),
      breaks = copy$ggchord_identity_breaks %||% c(0, 50, 80, 90, 95, 100),
      limits = copy$ggchord_identity_limits %||% c(0, 100)
    )
  }
  copy
}
