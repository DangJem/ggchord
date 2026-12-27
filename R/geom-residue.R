#' Draw observed residues along sequence backbones
#'
#' @param data A layer table with one observed residue per source `seq_id` and
#'   one-based `pos`. Supply the `letter` column; pass `alphabet` as a layer
#'   parameter (or supply a prepared table from [as_ggchord_residues()]).
#'   Provide all positions or just the part to show. Optional `instance_id`
#'   selects a particular displayed copy. A data function receives the references.
#' @param mapping Aesthetic mapping created with [ggplot2::aes()].
#' @param pair_member Select first, second or both observed members.
#' @param alphabet Optional symbol alphabet (`"DNA"`, `"RNA"`, or `"AA"`) for
#'   validation and unit checking; `NULL` allows arbitrary single non-whitespace
#'   characters unless inherited from a prepared table.
#' @param representation Draw letters and tiles (`"tile_text"`), only letters
#'   (`"text"`) or only tiles (`"tile"`).
#' @param overflow When text is too small, draw its tile, hide the letter or
#'   report an error (`"tile"`, `"hide"` or `"error"`).
#' @param stat,position Use the identity statistic and position.
#' @param ... Additional named visual styles.
#' @param na.rm Whether to omit missing observations quietly.
#' @param show.legend Whether to include this layer in the legend.
#' @param inherit.aes Whether to inherit mappings from the plot.
#' @param id Optional layer identifier.
#' @return A ggplot2 layer.
#' @details Add the residues above [geom_seq()] in [coord_chord()], [coord_circular()],
#'   [coord_collinear()], [coord_spokes()] or [coord_sankey()].
#'   Each visible copy follows its own local tangent, with letters preserved
#'   when the display direction reverses. A dot plot has two sequence axes.
#'   Named ungapped strings can be expanded with [as_ggchord_residues()].
#'   By default tiles use ggplot2's discrete fill scale and letters use black ink.
#'   Map `aes(colour = letter)` to colour the text, or add [scale_fill_residue()]
#'   to select an alphabet palette for tiles. The default text size follows
#'   the physical space per letter; supply `size` to set it explicitly.
#'   To show aligned letters and gaps in rows, see [geom_grid()].
#' @export
#' @examples
#' ring <- c(R = "ACGTACTGATCGTACGGTACAACGATGACTGA")
#' ggchord(
#'   data.frame(seq_id = "R", length = nchar(ring)),
#'   aes(seq_id = seq_id, length = length)
#' ) +
#'   geom_seq() +
#'   geom_residue(
#'     aes(seq_id = seq_id, pos = pos, letter = letter),
#'     data = as_ggchord_residues(ring, "DNA")
#'   ) +
#'   scale_seq_continuous(guide = "none") +
#'   coord_circular()
#'
#' reads <- c(A = "ACGTACTGATCG", B = "GTACAACGATGA", C = "GCTATTCGACTG")
#' refs <- data.frame(seq_id = names(reads), length = nchar(reads))
#' bases <- as_ggchord_residues(reads, alphabet = "DNA")
#' paths <- ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_residue(
#'     aes(seq_id = seq_id, pos = pos, letter = letter),
#'     data = bases
#'   ) +
#'   scale_seq_continuous(guide = "none")
#' paths + layout_sequences(gap = 12) + coord_chord()
#'
#' paths + coord_collinear()
#'
#' paths + coord_spokes()
#'
#' pair <- c("A", "B")
#' shared <- data.frame(seq_id = "A", start = 3, end = 6,
#'                     seq_id2 = "B", start2 = 1, end2 = 4)
#' ggchord(
#'   refs[refs$seq_id %in% pair, ],
#'   aes(seq_id = seq_id, length = length)
#' ) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = shared, fill = "#709AA6", alpha = .55
#'   ) +
#'   geom_seq() +
#'   geom_residue(
#'     aes(seq_id = seq_id, pos = pos, letter = letter),
#'     data = bases[bases$seq_id %in% pair, ]
#'   ) +
#'   scale_seq_continuous(guide = "none") +
#'   coord_sankey(axis = "x")
geom_residue <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity",
    ..., pair_member = NULL, alphabet = NULL, representation = "tile_text", overflow = NULL,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "alpha")
  if (identical(representation, "tile") && !is.null(overflow))
    ggchord_stop("geom_residue(): overflow applies only when text is drawn")
  if (!is.null(alphabet))
    alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  overflow <- overflow %||% if (identical(representation, "text")) "hide" else "tile"
  if (inherits(data, "ggchord_alignment")) data <- alignment_cells(data)
  layer <- ggchord_letter_layer("backbone", mapping, data, representation, overflow, stat,
    position, list(...), na.rm, show.legend, inherit.aes, id, alphabet = alphabet)
  if (!is.null(pair_member)) layer$ggchord_pair_member <- ggchord_match_choice(
    pair_member, c("first", "second", "both"), "pair_member")
  layer
}

#' Draw a grid of aligned sequence letters
#'
#' Each row represents a sequence and each column one aligned position. A
#' gap keeps its column. In `AC-G`, G lies in column 4 at local residue
#' position 3. For an ordinary table, map `seq_id`, `pos` (display column),
#' and `letter`; optional `source_pos` declares the original ungapped
#' position. A position inferred from the displayed fragment has
#' `source_scope = "fragment"`. Editing a prepared row's gap pattern
#' without declaring new source positions also yields local fragment positions.
#' [as_ggchord_alignment()] stores named aligned strings in a compact alignment object.
#' [layout_grid()] wraps rows and [coord_grid()] sets cell proportions.
#'   Use [as_ggchord_grid()] to show unequal sequences without padding.
#' @inheritParams geom_residue
#' @param gap_chars Single-character symbols treated as alignment gaps when
#'   deriving ungapped source positions and computing consensus or logo statistics.
#' @param aligned Optional logical flag marking an ordinary cell table as an
#'   aligned matrix for summary layers.
#' @param reference Optional alignment row name. Matching nongap letters in other
#'   rows display as a middle dot. Colours, queries and connections still use
#'   each observed letter. Leave NULL to display every character.
#' @param data The alignment to draw, inherited from [ggchord()] by default.
#'   Supply a row or column selection from the alignment to draw a subset.
#'   For per-cell annotations, [alignment_cells()] returns the displayed
#'   letters with their original columns and source positions.
#' @details Add [geom_consensus()] for the most frequent letter at each
#'   alignment column, or [geom_logo()] to compare letter frequencies visually.
#'   Tiles use ggplot2's default discrete fill scale. Choose [scale_fill_residue()]
#'   for alphabet-specific colours.
#' @inherit geom_residue return
#' @export
#' @examples
#' aligned <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(aligned) +
#'   geom_grid(reference = "A") +
#'   geom_consensus() +
#'   layout_grid(columns_per_line = 2) +
#'   coord_grid()
geom_grid <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity", ...,
    alphabet = NULL, gap_chars = c("-", "."), aligned = NULL,
    representation = "tile_text", overflow = "tile", reference = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "alpha")
  if (identical(representation, "tile") && !missing(overflow))
    ggchord_stop("geom_grid(): overflow applies only when text is drawn")
  if (!is.null(alphabet))
    alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  gap_chars <- ggchord_validate_gap_chars(gap_chars, "geom_grid()")
  if (!is.null(aligned) && (!is.logical(aligned) || length(aligned) != 1L || is.na(aligned)))
    ggchord_stop("geom_grid(): aligned must be TRUE, FALSE, or NULL")
  if (!is.null(reference) && (!is.character(reference) || length(reference) != 1L || is.na(reference) || !nzchar(reference)))
    ggchord_stop("geom_grid(): reference must name one aligned sequence")
  if (inherits(data, "ggchord_alignment")) data <- alignment_cells(data)
  if (!is.null(data) && !is.data.frame(data) && !is.function(data) && !rlang::is_formula(data))
    ggchord_stop("Supply a prepared cell table, ggchord_alignment, or a data function")
  ggchord_letter_layer("alignment", mapping, data, representation, overflow, stat,
    position, list(...), na.rm, show.legend, inherit.aes, id, reference,
    alphabet = alphabet, gap_chars = gap_chars, aligned = aligned)
}

ggchord_validate_gap_chars <- function(gap_chars, caller) {
  if (is.null(gap_chars)) return(character())
  if (!is.character(gap_chars) || !is.null(dim(gap_chars)) || anyNA(gap_chars) ||
      any(nchar(gap_chars) != 1L | grepl("[[:space:]]", gap_chars)))
    ggchord_stop(caller, ": gap_chars must be single non-whitespace characters")
  unique(gap_chars)
}

ggchord_letter_layer <- function(space, mapping, data, representation, overflow, stat,
    position, dots, na.rm, show.legend, inherit.aes, id, reference = NULL,
    alphabet = NULL, gap_chars = c("-", "."), aligned = NULL) {
  caller <- if (space == "alignment") "geom_grid()" else "geom_residue()"
  slots <- if (space == "alignment") ggchord_slots$geom_grid else ggchord_slots$geom_residue
  mapping <- ggchord_local_mapping(mapping, slots, caller, axes = space == "alignment")
  if ("alphabet" %in% names(mapping))
    ggchord_stop(caller, ": pass alphabet as a layer parameter (alphabet = ...), not inside aes()")
  if ("alignment_id" %in% names(mapping))
    ggchord_stop(caller, ": alignment_id is not an aesthetic; use as_ggchord_alignment() or aligned = TRUE")
  if ("row_id" %in% names(mapping))
    ggchord_stop(caller, ": derive rows from seq_id (use instance_id when one seq_id appears on multiple rows)")
  if ("column" %in% names(mapping))
    ggchord_stop(caller, ": use pos for sequence/grid positions (use source_pos for separate ungapped source coordinates)")
  roles <- intersect(names(mapping), c("seq_id", "pos", "letter", "instance_id", "source_pos", "strand", "pair_member"))
  address <- mapping[roles]
  if (length(roles)) mapping[roles] <- NULL
  representation <- ggchord_match_arg(representation, c("text", "tile", "tile_text"))
  overflow <- ggchord_match_arg(overflow, c("tile", "hide", "error"))
  if (!ggchord_identity_stat(stat) || !ggchord_is_data_identity(position))
    ggchord_stop(caller, ": use identity Stat and Position")
  dots <- ggchord_colour_dots(dots, caller)
  ggchord_fixed_conflict(mapping, names(dots), caller)
  fixed <- intersect(names(dots), c("x", "y", "xend", "yend", "label"))
  if (length(fixed)) ggchord_stop(caller, ": ", paste(fixed, collapse = ", "),
    " must come from the cell data, not a fixed aesthetic")
  ggchord_residue_validate_styles(c(names(mapping), names(dots)), representation, overflow, caller)
  ggchord_check_geom_params(dots, GeomResidue, caller)
  if (!is.null(data) && !is.data.frame(data) && !is.function(data) && !rlang::is_formula(data))
    ggchord_stop(caller, ": provide a prepared table or table callback")
  layer <- ggplot2::layer(mapping = mapping, data = data, stat = "identity", geom = GeomResidue,
    position = "identity", show.legend = show.legend, inherit.aes = inherit.aes,
    params = c(list(representation = representation, overflow = overflow,
      na.rm = na.rm), dots))
  name <- ggchord_declared_id(id)
  if (!is.null(name)) layer <- layer_id(layer, name)
  ggproto("LayerResidue", layer, ggchord_character_space = space, ggchord_address = address,
    ggchord_alphabet = alphabet, ggchord_gap_chars = gap_chars, ggchord_aligned = aligned,
    compute_aesthetics = function(self, data, plot) {
      coord <- plot$coordinates
      backbone <- isTRUE(self$ggchord_backbone_residue)
      in_grid <- inherits(coord, "CoordGrid")
      if (space == "backbone" && !backbone && !in_grid)
        ggchord_stop("geom_residue(): add this layer to a ggchord sequence backbone")
      if (space == "backbone" && in_grid && !is.null(self$ggchord_pair_member))
        ggchord_stop("geom_residue(): pair_member applies to sequence backbones, not coord_grid()")
      if (space == "alignment" && (!inherits(coord, "CoordCartesian") ||
          isTRUE(coord$ggchord_coord) || isTRUE(coord$ggchord_dotplot)))
        ggchord_stop("geom_grid(): use a character panel with coord_grid()")
      for (axis in c("x", "y")) {
        scale <- plot$scales$get_scales(axis)
        if (!is.null(scale) && !scale$is_discrete() &&
            !scale$get_transformation()$name %in% c("identity", "reverse"))
          ggchord_stop(caller, ": position scales must use identity or reverse transformations")
      }
      mapping <- self$computed_mapping
      inherited_roles <- intersect(names(mapping), setdiff(c(ggchord_source_roles, ggchord_alignment_columns), "label"))
      if (length(inherited_roles)) mapping[inherited_roles] <- NULL
      wrapped <- in_grid && all(c("display_col", "display_row") %in% names(data))
      fallback <- if (wrapped) c(x = "display_col", y = "display_row", label = "letter") else
        c(x = "column", y = "row_id", label = "letter")
      if (wrapped) mapping <- ggchord_alignment_mappings(mapping)
      if (backbone) {
        if (any(c("x", "y", "xend", "yend") %in% names(mapping)))
          ggchord_stop("geom_residue(): backbone coordinates come from source positions")
        data <- ggchord_project_residues(data, plot$ggchord$ref$layout)
        fallback <- c(x = ".residue_x", y = ".residue_y", xend = ".residue_dx",
          yend = ".residue_dy", label = "letter")
      }
      for (field in setdiff(names(fallback), names(mapping)))
        mapping[[field]] <- new_quosure(sym(fallback[[field]]), emptyenv())
      if (isTRUE(self$ggchord_default_residue_fill) && self$inherit.aes &&
          !is.null(plot$mapping$fill) && !is.null(mapping$fill))
        mapping$fill <- plot$mapping$fill
      self$geom_params$auto_size <- !("size" %in% c(names(mapping), names(self$aes_params)))
      fixed <- intersect(names(self$aes_params), names(mapping))
      mapping[fixed] <- NULL
      ggchord_residue_validate_styles(c(names(mapping), names(self$aes_params)),
        representation, overflow, caller)
      self$computed_mapping <- mapping
      visual <- if (in_grid) self$ggchord_grid_visual_source
      evaluation <- self
      evaluation_data <- data
      if (!is.null(visual) && nrow(data)) {
        start <- mapping
        keys <- setdiff(names(mapping), c("x", "y", "xend", "yend", "label"))
        if (isTRUE(self$ggchord_default_residue_fill) &&
            (!self$inherit.aes || is.null(plot$mapping$fill)))
          keys <- setdiff(keys, "fill")
        for (key in keys) {
          value <- ggchord_visual_value(visual, key,
            ggchord_start_mapping(mapping[[key]]), data, seq_len(nrow(data)))
          if (is.null(value)) next
          if (is.null(value[[1L]])) {
            start[[key]] <- new_quosure(NULL, emptyenv())
            next
          }
          column <- tail(make.unique(c(names(evaluation_data),
            paste0(".ggchord_grid_visual_", key))), 1L)
          evaluation_data[[column]] <- value[[1L]]
          start[[key]] <- new_quosure(sym(column), emptyenv())
        }
        # Keep the original mapping for guide titles and staged aesthetics.
        evaluation <- ggproto(NULL, self, computed_mapping = start)
      }
      value <- ggproto_parent(layer, evaluation)$compute_aesthetics(evaluation_data, plot)
      gaps <- attr(plot$ggchord_alignment, "ggchord_gap_chars", exact = TRUE) %||%
        self$ggchord_gap_chars %||% c("-", ".")
      if (nrow(value)) {
        if (wrapped && !isTRUE(self$grid_consensus))
          value <- ggchord_grid_observation_aes(value, data, caller)
        if (!is.null(reference)) {
          ggchord_require_columns(data, c("row_id", "column", "letter"), caller)
          source <- plot$ggchord_alignment %||% data
          ref <- source[as.character(source$row_id) == reference, , drop = FALSE]
          if (!nrow(ref) || anyDuplicated(ref$column))
            ggchord_stop(caller, ": reference must identify a unique observed row")
          index <- match(data$column, ref$column)
          if (anyNA(index)) ggchord_stop(caller, ": reference is missing displayed columns")
          value$.alignment_match <- as.character(data$row_id) != reference &
            !data$letter %in% gaps & toupper(data$letter) == toupper(ref$letter[index])
        }
        if (!backbone && anyDuplicated(data.frame(PANEL = value$PANEL, x = value$x, y = value$y)))
          ggchord_stop(caller, ": one character is required per alignment cell")
        label <- as.character(value$label)
        bad <- !is.na(label) & (nchar(label) != 1L | grepl("[[:space:]]", label))
        if (any(bad))
          ggchord_stop(caller, ": each label must contain one residue or gap character")
        if (!is.null(data$is_gap) && !identical(as.logical(data$is_gap), label %in% gaps))
          ggchord_stop(caller, ": symbols conflict with gap metadata")
        if (!is.null(data$is_gap) && !is.null(data$pos) &&
            any(data$is_gap & !is.na(data$pos)))
          ggchord_stop(caller, ": gaps cannot have source positions")
      }
      value
    })
}

ggchord_residue_validate_styles <- function(styles, representation, overflow, caller) {
  if (representation == "tile" &&
      any(c("colour", "size", "family", "fontface", "lineheight") %in% styles))
    ggchord_stop(caller, ": tile geometry does not use text styles")
  if (representation == "text" && overflow != "tile" &&
      any(c("fill", "cell_colour", "cell_linewidth") %in% styles))
    ggchord_stop(caller, ": text uses cell styles only with overflow = 'tile'")
}

#' Draw letters on a sequence backbone
#' @inheritParams geom_residue
#' @inherit geom_residue return
#' @export
#' @examples
#' reads <- c(A = "ACGTACTGATCGTACG")
#' refs <- data.frame(seq_id = names(reads), length = nchar(reads))
#' bases <- as_ggchord_residues(reads, alphabet = "DNA")
#' ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_residue_text(
#'     aes(seq_id = seq_id, pos = pos, letter = letter, colour = letter),
#'     data = bases
#'   ) +
#'   scale_seq_continuous(guide = "none") +
#'   coord_circular()
geom_residue_text <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., pair_member = NULL, alphabet = NULL, overflow = "hide",
    na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "alpha")
  geom_residue(mapping, data, pair_member = pair_member, alphabet = alphabet,
    representation = "text", overflow = overflow,
    stat = stat, position = position, ..., na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
}

#' Draw one colour tile per observed residue along a sequence backbone
#'
#' Tiles follow the backbone, forming bands on curved paths. Each tile's fill
#' represents that position's observed letter by default. This is shorthand for
#' [geom_residue()] with `representation = "tile"`.
#' @inheritParams geom_residue
#' @inherit geom_residue return
#' @export
#' @examples
#' reads <- c(A = "ACGTACTGATCGTACG")
#' refs <- data.frame(seq_id = names(reads), length = nchar(reads))
#' bases <- as_ggchord_residues(reads, alphabet = "DNA")
#' ggchord(refs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_residue_tile(
#'     aes(seq_id = seq_id, pos = pos, letter = letter),
#'     data = bases
#'   ) +
#'   scale_seq_continuous(guide = "none") +
#'   coord_circular()
geom_residue_tile <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., pair_member = NULL, alphabet = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "alpha")
  if ("overflow" %in% names(list(...))) ggchord_stop("geom_residue_tile(): overflow applies to text")
  geom_residue(mapping, data, pair_member = pair_member, alphabet = alphabet,
    representation = "tile", stat = stat, position = position,
    ..., na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
}

#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.LayerResidue <- function(object, plot, ...) {
  # Clone before supplying defaults: reusing a layer must not change its mapping.
  original <- object
  object <- ggproto(NULL, original)
  if (object$ggchord_character_space == "backbone" &&
      !inherits(plot, c("ggchord", "ggchord_grid_plot")))
    ggchord_stop("geom_residue(): add this layer to a ggchord sequence backbone")
  if (object$ggchord_character_space == "alignment" && !inherits(plot, c("ggchord", "ggchord_alignment_plot")))
    class(plot) <- c("ggchord_alignment_plot", class(plot))
  # A discrete mapping lets ggplot2 choose its palette at build time. Keep
  # the mapping on the layer so scoped scales and legends can also discover it.
  styles <- c(names(object$mapping), names(object$aes_params),
    if (object$inherit.aes) names(plot$mapping))
  paints <- object$geom_params$representation != "text" || object$geom_params$overflow == "tile"
  if (paints && !"fill" %in% styles) {
    object$mapping <- object$mapping %||% aes()
    object$mapping$fill <- object$mapping$label %||%
      (if (object$inherit.aes) plot$mapping$label) %||% aes(fill = letter)$fill
    object$ggchord_default_residue_fill <- TRUE
  }
  cells <- plot$ggchord_alignment
  if (!is.null(cells) && !inherits(plot, "ggchord_grid_plot")) {
    if (is.null(plot$scales$get_scales("x")))
      plot <- plot + scale_x_continuous(expand = expansion(add = .15))
  }
  plot <- NextMethod()
  if (object$geom_params$representation != "tile" && !identical(object$show.legend, FALSE))
    plot$guides <- ggchord_residue_guides(plot$guides)
  plot
}

ggchord_residue_guides <- function(guides) {
  if (isTRUE(guides$ggchord_residue_keys)) return(guides)
  ggproto(NULL, guides, ggchord_residue_keys = TRUE,
    merge = function(self) {
      # GuideLegend retains only the first scale's raw breaks after merging.
      breaks <- setNames(lapply(self$params, function(params) params$key$.value),
        self$aesthetics)
      self$guides <- lapply(self$guides, function(guide) {
        if (!inherits(guide, "GuideLegend")) return(guide)
        ggchord_residue_key_guide(guide, breaks)
      })
      ggproto_parent(guides, self)$merge()
    },
    package_box = function(self, grobs, position, theme) {
      package <- ggproto_parent(guides, self)$package_box
      box <- package(grobs, position, theme)
      # Keep explicit packing, side and individual guide settings. Reflow
      # only an overflowing pair of text and fallback-palette guides.
      if (!is.null(theme$legend.box) || !position %in% c("left", "right", "top", "bottom") ||
          length(grobs) != 2L || length(self$params) != 2L) return(box)
      channels <- unlist(lapply(self$params, function(p) p$ggchord_residue_channels))
      if (!setequal(channels, c("colour", "fill"))) return(box)
      canvas <- ggchord_render_dimensions()
      if (!all(is.finite(canvas))) return(box)
      margins <- ggplot2::calc_element("plot.margin", theme)
      if (length(margins) == 4L) canvas <- canvas - c(
        convertWidth(sum(margins[c(2L, 4L)]), "mm", TRUE),
        convertHeight(sum(margins[c(1L, 3L)]), "mm", TRUE))
      axis <- if (position %in% c("left", "right")) 2L else 1L
      if (ggchord_guide_size(box)[axis] <= canvas[axis]) return(box)
      theme$legend.box <- if (axis == 2L) "horizontal" else "vertical"
      paired <- package(grobs, position, theme)
      if (all(ggchord_guide_size(paired) < canvas)) paired else box
    })
}

ggchord_residue_key_guide <- function(guide, breaks) {
  force(breaks)
  ggproto(NULL, guide, get_layer_key = function(params, layers, data, theme = NULL) {
    out <- guide$get_layer_key(params, layers, data, theme)
    if (length(out$decor) != length(layers)) return(out)
    for (i in seq_along(out$decor)) {
      layer <- layers[[i]]
      if (!inherits(layer, "LayerResidue")) next
      # Match the guide to this layer's own scale, including scoped aliases.
      channels <- c(colour = "colour", fill = "fill")
      aliases <- layer$ggchord_key_aliases
      scoped <- intersect(names(channels), names(aliases))
      channels[scoped] <- aliases[scoped]
      mapping <- layer$computed_mapping
      channels <- channels[channels %in% intersect(names(mapping), params$aesthetic)]
      out$ggchord_residue_channels <- union(out$ggchord_residue_channels, names(channels))
      key <- out$decor[[i]]
      if (!length(channels) || !is.null(key$data$label)) next
      # A fallback palette needs a fill key. When both channels are merged,
      # avoid painting text over its own identical colour.
      if ("fill" %in% names(channels) && identical(key$params$representation, "text") &&
          identical(key$params$overflow, "tile")) {
        if (!"colour" %in% names(channels))
          out$decor[[i]]$params$representation <- "tile"
        else if (!identical(key$data[[channels["fill"]]], key$data[[channels["colour"]]]))
          out$decor[[i]]$params$representation <- "tile_text"
      }
      label <- as_label(mapping$label)
      # Match the raw break to its source field, even when colours coincide.
      mapped <- Filter(function(expr) {
        identical(ggchord_legend_variable(expr, label), label)
      }, mapping[intersect(names(mapping), channels)])
      if (!length(mapped)) next
      raw <- breaks[[names(mapped)[1L]]]
      if (!(is.character(raw) || is.factor(raw)) || length(raw) != nrow(params$key)) next
      symbols <- as.character(raw)
      valid <- !is.na(symbols) & nchar(symbols) == 1L & !grepl("[[:space:]]", symbols)
      out$decor[[i]]$data$label <- ifelse(valid, symbols, "")
    }
    out
  })
}

GeomResidue <- ggproto("GeomResidue", ggplot2::Geom,
  required_aes = c("x", "y", "label"),
  default_aes = ggplot2::aes(colour = "black", fill = "grey95", alpha = 1,
    size = 3, family = "mono", fontface = 2, lineheight = 1.2,
    cell_colour = "#64566F", cell_linewidth = .24),
  extra_params = c("na.rm", "representation", "overflow"),
  setup_data = function(data, params) {
      data$xmin <- data$x - .5; data$xmax <- data$x + .5
    data$ymin <- as.numeric(data$y) - .5; data$ymax <- as.numeric(data$y) + .5
    data
  },
  draw_key = function(data, params, size) {
    kind <- params$representation %||% "tile_text"
    letters <- if (kind != "tile") ggplot2::draw_key_text(data, params, size)
    if (kind == "text") return(letters)
    data$colour <- data$cell_colour
    data$linewidth <- data$cell_linewidth
    tile <- ggplot2::draw_key_polygon(data, params, size)
    if (kind == "tile") tile else grobTree(tile, letters)
  },
  draw_panel = function(self, data, panel_params, coord, representation = "tile_text",
      overflow = "tile", line_width = NULL, auto_size = FALSE, na.rm = FALSE) {
      if (!inherits(coord, "CoordCartesian") || isTRUE(coord$ggchord_coord))
      ggchord_stop("geom_grid(): Cartesian coordinates are required")
    for (axis in c("x", "y")) {
      scale <- panel_params[[axis]]$scale
      if (!is.null(scale) && !scale$is_discrete() &&
          !scale$get_transformation()$name %in% c("identity", "reverse"))
        ggchord_stop("geom_grid(): position scales must be identity or reverse")
    }
    if (!nrow(data)) return(nullGrob())
    grid::gTree(data = data, panel_params = panel_params, coord = coord,
      overflow = overflow, representation = representation, auto_size = auto_size,
      consensus = inherits(self, "GeomGridConsensus"), cl = "ggchord_residue_grob")
  })

ggchord_residue_glyph_metrics <- function(data) {
  key <- with(data, paste(label, size, family, fontface, lineheight, sep = "\r"))
  metrics <- lapply(which(!duplicated(key)), function(i) {
    glyph <- textGrob(as.character(data$label[i]), gp = gpar(
      fontsize = data$size[i] * 72.27 / 25.4, fontfamily = data$family[i],
      fontface = data$fontface[i], lineheight = data$lineheight[i]))
    c(width = convertWidth(grobWidth(glyph), "mm", valueOnly = TRUE),
      height = convertHeight(grobHeight(glyph), "mm", valueOnly = TRUE))
  })
  do.call(rbind, metrics)[match(key, unique(key)), , drop = FALSE]
}

ggchord_residue_glyph_fit <- function(data, width, height) {
  metrics <- ggchord_residue_glyph_metrics(data)
  width >= metrics[, "width"] * 1.15 & height >= metrics[, "height"] * 1.15
}

#' @export
#' @importFrom grid makeContent
makeContent.ggchord_residue_grob <- function(x) {
  d <- x$data
  if (!is.null(d$.alignment_match)) d$label[d$.alignment_match] <- "\u00b7"
  center <- x$coord$transform(d, x$panel_params)
  corners <- function(sign) {
    value <- d; value$x <- as.numeric(d$x) + sign * .5
    value$y <- as.numeric(d$y) + sign * .5
    x$coord$transform(value, x$panel_params)
  }
  a <- corners(-1); b <- corners(1)
  widths <- abs(b$x - a$x); heights <- abs(b$y - a$y)
  panel_w <- convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE)
  panel_h <- convertHeight(unit(1, "npc"), "mm", valueOnly = TRUE)
  if (isTRUE(x$auto_size) && x$representation != "tile")
    d$size <- pmax(d$size, .86 * pmin(widths * panel_w, heights * panel_h))
  fit <- if (x$representation == "tile") rep(FALSE, nrow(d)) else
    ggchord_residue_glyph_fit(d, widths * panel_w, heights * panel_h)
  if (x$representation != "tile" && any(!fit) && x$overflow == "error")
    ggchord_stop("geom_grid(): characters do not fit on this device; increase the canvas or reduce text size")
  tile_rows <- if (x$representation %in% c("tile", "tile_text")) rep(TRUE, nrow(d)) else
    if (x$overflow == "tile") !fit else rep(FALSE, nrow(d))
  tiles <- if (!any(tile_rows)) nullGrob() else rectGrob(
    x = center$x[tile_rows], y = center$y[tile_rows],
    width = widths[tile_rows], height = heights[tile_rows], default.units = "native",
    gp = gpar(col = alpha(d$cell_colour[tile_rows], d$alpha[tile_rows]),
      lwd = d$cell_linewidth[tile_rows] * ggplot2::.pt,
      fill = alpha(d$fill[tile_rows], d$alpha[tile_rows])))
  letters <- if (!any(fit)) nullGrob() else textGrob(as.character(d$label[fit]),
    x = center$x[fit], y = center$y[fit], default.units = "native",
    gp = gpar(col = alpha(d$colour[fit], d$alpha[fit]),
      fontsize = d$size[fit] * 72.27 / 25.4, fontfamily = d$family[fit],
      fontface = d$fontface[fit], lineheight = d$lineheight[fit]))
  if (length(x$grid_bridges) && any(tile_rows)) {
    bridges <- ggchord_grid_tile_bridges(x$grid_bridges, tiles, c(panel_w, panel_h),
      d[tile_rows, , drop = FALSE], fit[tile_rows])
    return(grid::setChildren(x, gList(tiles, bridges, letters)))
  }
  grid::setChildren(x, gList(tiles, letters))
}

# A summary cell has no source position or registered observed letter.
GeomGridConsensus <- ggproto("GeomGridConsensus", GeomResidue)

GeomBackboneResidue <- ggproto("GeomBackboneResidue", GeomResidue,
  required_aes = c("x", "y", "xend", "yend", "label"),
  setup_data = function(data, params) data,
  draw_panel = function(data, panel_params, coord, representation = "tile_text",
      overflow = "tile", line_width = NULL, auto_size = FALSE, na.rm = FALSE) {
    if (!nrow(data)) return(nullGrob())
    grid::gTree(data = coord$transform(data, panel_params), overflow = overflow,
      representation = representation, auto_size = auto_size, cl = "ggchord_backbone_letters")
  })

#' @export
#' @importFrom grid makeContent
makeContent.ggchord_backbone_letters <- function(x) {
  d <- x$data
  panel <- c(convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE),
    convertHeight(unit(1, "npc"), "mm", valueOnly = TRUE))
  cx <- d$x * panel[1L]
  cy <- d$y * panel[2L]
  dx <- (d$xend - d$x) * panel[1L]
  dy <- (d$yend - d$y) * panel[2L]
  pitch <- sqrt(dx^2 + dy^2)
  angle <- atan2(dy, dx)
  if (isTRUE(x$auto_size)) {
    # Use the physical pitch at this position. Cap the size on a sparse path;
    # at dense positions the fit check can fall back to a tile.
    d$size <- pmax(2.5, pmin(6, .9 * pitch))
  }
  height <- d$size * 1.55
  width <- pmin(pitch, height)
  fit <- if (x$representation == "tile") rep(FALSE, nrow(d)) else
    ggchord_residue_glyph_fit(d, width, height)
  if (x$representation != "tile" && x$overflow == "error" && any(!fit))
    ggchord_stop("geom_residue(): characters do not fit on this device; enlarge the canvas, show a shorter window or reduce text size")
  show <- if (x$representation != "text") rep(TRUE, nrow(d)) else x$overflow == "tile" & !fit
  tiles <- if (!any(show)) nullGrob() else {
    at <- rep(which(show), each = 4L)
    along <- width[at] * c(-.5, .5, .5, -.5)
    across <- height[at] * c(-.5, -.5, .5, .5)
    polygonGrob(x = cx[at] + along * cos(angle[at]) - across * sin(angle[at]),
      y = cy[at] + along * sin(angle[at]) + across * cos(angle[at]),
      id = rep(seq_len(sum(show)), each = 4L), default.units = "mm",
      gp = gpar(fill = alpha(d$fill[show], d$alpha[show]),
        col = alpha(d$cell_colour[show], d$alpha[show]),
        lwd = d$cell_linewidth[show] * ggplot2::.pt))
  }
  text <- if (!any(fit)) nullGrob() else textGrob(as.character(d$label[fit]),
    x = cx[fit], y = cy[fit], default.units = "mm",
    rot = (angle[fit] * 180 / pi + 90) %% 180 - 90,
    gp = gpar(col = alpha(d$colour[fit], d$alpha[fit]), fontsize = d$size[fit] * ggplot2::.pt,
      fontfamily = d$family[fit], fontface = d$fontface[fit], lineheight = d$lineheight[fit]))
  grid::setChildren(x, gList(tiles, text))
}
