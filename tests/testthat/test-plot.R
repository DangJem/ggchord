seqs <- data.frame(seq_id = c("A", "B"), length = 1000)
links <- data.frame(seq_id = "A", seq_id2 = "B", start = 100,
  end = 200, start2 = 300, end2 = 400, strand = "+", strand2 = "+")
genes <- data.frame(seq_id = c("A", "B"), start = c(100, 400),
  end = c(200, 500), strand = c("+", "-"), label = c("alpha", "beta"))

test_that("core layers build and keep manual gene colours", {
  colours <- c("+" = "#56887C", "-" = "#B58169")
  p <- ggchord() + geom_seq(aes(seq_id, length), data = seqs) +
    geom_link_ribbon(aes(seq_id, start, end, seq_id2, start2, end2,
      strand = strand, strand2 = strand2), data = links) +
    geom_gene(aes(seq_id, start, end, strand, fill = strand), data = genes) +
    ggplot2::scale_fill_manual(values = colours)
  built <- ggplot2::ggplot_build(p)
  fills <- unlist(lapply(built$data, function(layer) layer$fill))
  expect_true(all(colours %in% fills))
  expect_true(ggplot2::is_waiver(p$data))
})

test_that("fixed and repelled labels retain representative annotations", {
  p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
    geom_gene(aes(seq_id, start, end, strand), data = genes, id = "genes") + coord_collinear()
  for (layer in list(geom_gene_label(aes(label), layer = "genes"),
                     geom_gene_label(aes(label), layer = "genes", label_layout = label_layout_repel()))) {
    built <- ggplot2::ggplot_build(p + layer)
    labels <- unlist(lapply(built$data, function(layer) as.character(layer$label)))
    expect_true(all(genes$label %in% labels))
  }
})

test_that("feature, region and point-link layers retain their source tables", {
  points <- data.frame(seq_id = "A", seq_id2 = "B", pos = 100, pos2 = 400)
  p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
    geom_feature(aes(seq_id, start, end, strand), data = genes, id = "genes") +
    geom_seq_region(aes(seq_id, start, end, strand), data = genes, id = "region") +
    geom_link_line(aes(seq_id, pos, seq_id2, pos2), data = points, id = "points")
  out <- export_ggchord_layout(p, stages = "source")
  expect_setequal(out$stage_status$layer_id, c("genes", "region", "points"))
  expect_true(all(out$stage_status$status == "available"))
})

test_that("explicit ribbon styles follow all sequence relationship projections", {
  for (coord in list(coord_chord(), coord_collinear(), coord_spokes(), coord_sankey())) {
    p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
      geom_link_ribbon(aes(seq_id, start, end, seq_id2, start2, end2,
        strand = strand, strand2 = strand2), data = links, colour = "black",
        linetype = "dotted") + coord
    built <- ggplot2::ggplot_build(p)
    expect_true("dotted" %in% built$data[[1]]$linetype)
  }
})

test_that("empty primer results compose with circular layers", {
  hits <- find_primer_bindings(c(A = "AAAAAAAAAAAAAAAAAAAA"),
    primers = c(test = "ACGTTGCA"), min_annealed_bases = 8)
  p <- ggchord(data.frame(seq_id = "A", length = 20), aes(seq_id = seq_id, length = length)) +
    geom_seq() +
    geom_primer(aes(seq_id, start, end, strand), data = hits) +
    geom_primer_label(aes(label), data = hits, label_layout = label_layout_repel()) +
    coord_circular()
  out <- export_ggchord_layout(p, stages = "source")
  expect_true(all(out$stage_status$status == "available"))
  expect_equal(sum(vapply(out$source, function(layer) nrow(layer$data) == 0L, logical(1))), 2L)
})

test_that("Unicode measurement preserves content and the active PDF device", {
  grDevices::pdf(NULL)
  caller <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(caller), add = TRUE)
  annotation <- data.frame(text = "lacZ\u03b1", text_x = 0, text_y = 0, size = 2.5)
  boxes <- ggchord:::ggchord_text_boxes(annotation)
  expect_true(all(is.finite(boxes$w) & boxes$w > 0))
  expect_identical(annotation$text, "lacZ\u03b1")
  expect_identical(grDevices::dev.cur(), caller)
})

test_that("independent callouts cannot share a positive-length leader segment", {
  leader <- data.frame(x0 = 0, y0 = 0, x1 = 1, y1 = 0)
  alternatives <- data.frame(
    x0 = c(1, .25, .75, .5, .5, .5),
    y0 = c(0, 0, 0, -.2, 0, 0),
    x1 = c(2, .75, .25, .5, .5, .5),
    y1 = c(0, 0, 0, .2, .2, 1e-14))
  expect_identical(ggchord:::ggchord_callout_path_contacts(leader, alternatives),
    c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE))

  box <- ggchord:::ggchord_text_boxes(data.frame())
  option <- function(line, cost = 0) {
    list(angle = 0, track = 0L, cost = cost, crossing = 0L,
      box = box, ink = box, line = line,
      box_bounds = c(Inf, -Inf, Inf, -Inf),
      line_bounds = c(range(c(line$x0, line$x1)), range(c(line$y0, line$y1))),
      candidate = list(row = list(x = line$x1, y = line$y1), region = "inside"))
  }
  first <- option(leader)
  overlapping <- option(alternatives[2L, ])
  clear <- option(data.frame(x0 = .25, y0 = .1, x1 = .75, y1 = .1), .5)
  options <- list(list(first), list(overlapping, clear))
  expect_identical(ggchord:::ggchord_choose_circular_callouts(
    options, c(0, 1), beam_width = 48L, ordered = TRUE), c(1L, 2L))
  repaired <- ggchord:::ggchord_clear_corridor_combination(options, c(0, 1))
  expect_identical(repaired[[2L]], clear$candidate)
})

test_that("native leader geometry rejects inconsistent cached arrays safely", {
  geometry <- list(ca = 1, sa = 0, hw = 1, hh = 1,
    bx0 = -1, bx1 = 1, by0 = -1, by1 = numeric(), valid = TRUE)
  bounds <- list(xmin = 0, xmax = 1, ymin = 0, ymax = 1)
  expect_error(.Call(ggchord:::c_inner_leader_hits,
    0, 0, 1, 1, 0, 0, geometry, bounds), "inconsistent glyph geometry lengths")
})

test_that("arc candidates remain evaluable when the device canvas is unknown", {
  cache <- new.env(parent = emptyenv())
  cache$lines <- list(ab = list(along = c(-.05, .05), width = c(.08, .08),
    height = c(.1, .1), visible = c(TRUE, TRUE), chars = c("a", "b")))
  request <- list(row = data.frame(angle = NA_real_), center = FALSE)
  resources <- list(center_circle = 0, xlim = c(-Inf, Inf),
    ylim = c(-Inf, Inf), canvas = c(NA_real_, NA_real_))
  candidates <- function(resources) ggchord:::ggchord_arc_slot_batch(
    rep(1, 12), rep(0, 12), request, list(label = "ab"), list(inner = 2),
    c(1, 1), 0, cache, resources, c(10, 11, 10, 11))
  expect_true(all(candidates(resources)$certified))
  resources$canvas <- c(.5, NA_real_)
  expect_false(any(candidates(resources)$certified))
})

test_that("collinear obstacle avoidance inverts piecewise and reversed coordinates", {
  s <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 1000)))
  feats <- data.frame(seq_id = c("A", "B"), start = c(800, 10), end = c(900, 50), strand = c("+", "+"))
  lks <- data.frame(
    seq_id = c("A", "A"), start = c(810, 360), end = c(890, 440),
    seq_id2 = c("B", "B"), start2 = c(15, 470), end2 = c(45, 490)
  )
  isc <- data.frame(start = 101, end = 600, scale = 0.1)
  build_ribbons <- function(avoid) {
    p <- ggchord(s) + coord_collinear() +
      layout_sequences(orientation = c(A = 1, B = -1), interval_scale = isc) +
      geom_seq() + scale_seq_continuous(guide = "none") +
      geom_feature(aes(seq_id = seq_id, start = start, end = end), data = feats) +
      geom_link_ribbon(aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2), data = lks, avoid = avoid)
    ggplot2::ggplot_build(p)$data[[3L]]
  }
  r_av <- build_ribbons("smooth")
  r_na <- build_ribbons("none")
  grps <- unique(r_av$group)
  expect_gt(max(abs(r_av$y[r_av$group == grps[1L]] - r_na$y[r_na$group == grps[1L]])), 1e-3)
  expect_lt(max(abs(r_av$y[r_av$group == grps[2L]] - r_na$y[r_na$group == grps[2L]])), 1e-10)
})

test_that("shared collinear axes verify mathematical equivalence and display tick density", {
  s_ab <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 1000)))
  shared <- scale_seq_continuous(guide = guide_seq_axis(placement = "shared"))

  expect_error(
    ggplot2::ggplot_build(ggchord(s_ab) + coord_collinear() +
      layout_sequences(interval_scale = data.frame(seq_id = "A", start = 101, end = 600, scale = 0.1)) +
      geom_seq() + shared),
    "shared axis requires"
  )

  # Multi-reference non-transitivity: shorter A=100 must not mask B=200 vs compressed C=200
  s_nt <- as_ggchord_seq(data.frame(seq_id = c("A", "B", "C"), length = c(100, 200, 200)))
  expect_error(
    ggplot2::ggplot_build(ggchord(s_nt) + coord_collinear(align = "start") +
      layout_sequences(interval_scale = data.frame(seq_id = "C", start = 101, end = 200, scale = 0.1)) +
      geom_seq() + shared),
    "shared axis requires"
  )

  # Equivalent piecewise mappings with redundant knot split or explicit scale=1 segment succeed
  isc_split <- data.frame(
    seq_id = c("A", "B", "B"), start = c(101, 101, 301),
    end = c(600, 300, 600), scale = c(0.1, 0.1, 0.1)
  )
  expect_no_error(ggplot2::ggplot_build(ggchord(s_ab) + coord_collinear() +
    layout_sequences(interval_scale = isc_split) + geom_seq() + shared))
  expect_no_error(ggplot2::ggplot_build(ggchord(s_ab) + coord_collinear() +
    layout_sequences(interval_scale = data.frame(seq_id = "A", start = 201, end = 400, scale = 1)) +
    geom_seq() + shared))

  # Short point-domain shared axis avoids out-of-bounds probing
  s_pt <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(0.08, 0.08)), domain_type = "point")
  expect_no_error(ggplot2::ggplot_build(ggchord(s_pt) + coord_collinear() + geom_seq() + shared))

  # Auto major tick count tracks compressed display length rather than raw source length
  s_60k <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(60000, 60000)))
  p_60k <- ggchord(s_60k) + coord_collinear() +
    layout_sequences(interval_scale = data.frame(seq_id = "A", start = 1, end = 59900, scale = 0.05)) +
    geom_seq()
  grDevices::pdf(NULL, width = 8, height = 4)
  on.exit(grDevices::dev.off(), add = TRUE)
  g <- ggplot2::ggplotGrob(p_60k)
  collect_segs <- function(x) {
    if (inherits(x, "segments")) return(list(x))
    out <- list()
    if (inherits(x, "gTree") && length(x$children))
      for (ch in x$children) out <- c(out, collect_segs(ch))
    out
  }
  panel <- g$grobs[[which(g$layout$name == "panel")]]
  maj <- collect_segs(panel)[[1L]]
  y0 <- as.numeric(maj$y0)
  top <- y0 > mean(range(y0))
  expect_lt(sum(top), sum(!top))
  expect_gte(sum(top), 2L)
})

test_that("windows compose with source-space interval_scale and reject zero-width point segments", {
  s_a <- as_ggchord_seq(data.frame(seq_id = "A", length = 1000))
  w_ov <- data.frame(instance_id = c("w1", "w2"), seq_id = c("A", "A"),
    start = c(1, 201), end = c(500, 700))
  isc <- data.frame(seq_id = "A", start = 151, end = 350, scale = 0.2)
  seg <- ggplot2::ggplot_build(
    ggchord(s_a) + coord_collinear() +
      layout_sequences(windows = w_ov, interval_scale = isc) + geom_seq()
  )$data[[1L]]
  top_ov <- seg$y == max(seg$y)
  w1_span <- diff(range(seg$x[top_ov]))
  w2_span <- diff(range(seg$x[!top_ov]))
  expect_equal(w1_span / w2_span, 340 / 380, tolerance = 1e-6)

  # Window spanning multiple piecewise intervals compared against an uncompressed 300-bp window
  w_multi <- data.frame(instance_id = c("w1", "w2"), seq_id = c("A", "A"),
    start = c(101, 601), end = c(400, 900))
  isc_m <- data.frame(seq_id = "A", start = c(51, 201, 351),
    end = c(150, 300, 450), scale = c(0.1, 2.5, 0.25))
  seg_m <- ggplot2::ggplot_build(
    ggchord(s_a) + coord_collinear() +
      layout_sequences(order = c("w1", "w2"), windows = w_multi, interval_scale = isc_m) + geom_seq()
  )$data[[1L]]
  top_m <- seg_m$y == max(seg_m$y)
  expect_equal(
    diff(range(seg_m$x[top_m])) / diff(range(seg_m$x[!top_m])),
    367.5 / 300, tolerance = 1e-6
  )

  # Zero-width point-domain interval_scale must error (with and without windows)
  s_pt <- as_ggchord_seq(data.frame(seq_id = "P", length = 1.0), domain_type = "point")
  isc_zero <- data.frame(seq_id = "P", start = 0.5, end = 0.5, scale = 0.2)
  expect_error(
    ggplot2::ggplot_build(ggchord(s_pt) + coord_collinear() +
      layout_sequences(interval_scale = isc_zero) + geom_seq()),
    "requires start < end"
  )
  expect_error(
    ggplot2::ggplot_build(ggchord(s_pt) + coord_collinear() +
      layout_sequences(windows = data.frame(instance_id = "w1", seq_id = "P", start = 0.1, end = 0.9),
        interval_scale = isc_zero) + geom_seq()),
    "requires start < end"
  )
})

test_that("point-domain scalebar preserves sub-unit source lengths", {
  s_pt <- as_ggchord_seq(data.frame(seq_id = "P", length = 0.08), domain_type = "point")
  built <- ggplot2::ggplot_build(
    ggchord(s_pt) + coord_collinear() + geom_seq() + annotation_seq_scalebar(length = 0.02)
  )
  seq_df <- built$data[[1L]]
  bar_df <- built$data[[2L]]
  bar_line <- bar_df[bar_df$group == unique(bar_df$group)[1L], , drop = FALSE]
  bar_label <- stats::na.omit(as.character(bar_df$label))
  expect_equal(diff(range(bar_line$x)) / diff(range(seq_df$x)), 0.25, tolerance = 1e-6)
  expect_identical(bar_label[1L], "0.02")
})

test_that("arbitrary-origin continuous domains support seams, piecewise queries, and non-nested shared axes", {
  # Circular seam displays true "a / b"
  s_neg <- as_ggchord_seq(data.frame(seq_id = "P", start = -50, end = 50), domain_type = "point", topology = "circular")
  b_circ <- ggplot2::ggplot_build(ggchord(s_neg) + coord_circular() + geom_seq())
  labels_circ <- stats::na.omit(as.character(unlist(lapply(b_circ$data, function(d) d$label))))
  expect_true(any(grepl("-50 / 50", labels_circ, fixed = TRUE)))

  # Collinear plain data.frame + windows + interval_scale + closed-form display->source inverse
  s_plain <- data.frame(seq_id = c("P", "Q"), start = c(-50, 0.025), end = c(50, 0.200), domain_type = "point")
  p_pw <- ggchord(s_plain, aes(seq_id = seq_id, start = start, end = end, domain_type = domain_type)) +
    coord_collinear() +
    layout_sequences(
      length_mode = "equal",
      windows = data.frame(instance_id = c("wP", "wQ"), seq_id = c("P", "Q"), start = c(-40, 0.04), end = c(40, 0.18)),
      interval_scale = data.frame(seq_id = "P", start = -20, end = 20, scale = 0.25)
    ) +
    geom_seq()
  q_in <- data.frame(source_seq_id = "P", source_position = c(-35, 0, 35))
  fwd <- map_ggchord_position(p_pw, q_in, from = "source", to = "display", width = 8, height = 5, device = "pdf")
  inv <- map_ggchord_position(p_pw, fwd[, c("x", "y")], from = "display", to = "source", width = 8, height = 5, device = "pdf")
  expect_true(all(inv$status == "available"))
  expect_equal(inv$source_position, q_in$source_position, tolerance = 1e-7)

  # Non-nested shared_axis rejects unaligned origins and spans union when anchored
  s_nn <- as_ggchord_seq(data.frame(seq_id = c("S1", "S2"), start = c(-100, 0), end = c(100, 300)), domain_type = "point")
  shared <- scale_seq_continuous(guide = guide_seq_axis(placement = "shared"))
  expect_error(
    ggplot2::ggplot_build(ggchord(s_nn) + coord_collinear(align = "start") + geom_seq() + shared),
    "shared axis requires"
  )
  b_union <- ggplot2::ggplot_build(
    ggchord(s_nn) + coord_collinear(anchor = data.frame(seq_id = c("S1", "S2"), pos = c(0, 0))) + geom_seq() + shared
  )
  axis_nums <- suppressWarnings(as.numeric(stats::na.omit(as.character(unlist(lapply(b_union$data, function(d) d$label))))))
  expect_true(min(axis_nums, na.rm = TRUE) <= -100 && max(axis_nums, na.rm = TRUE) >= 300)

  # Non-overlapping piecewise interval_scale splices exact union tick coordinates
  isc_nonov <- data.frame(seq_id = c("S1", "S2"), start = c(-80, 150), end = c(-20, 250), scale = c(0.2, 0.2))
  lay_sp <- ggchord:::compute_chord_geometry(
    ggchord(s_nn) + coord_collinear(anchor = data.frame(seq_id = c("S1", "S2"), pos = c(0, 0))) +
      layout_sequences(interval_scale = isc_nonov) + geom_seq() + shared
  )
  tk_sp <- lay_sp$axis_ticks[lay_sp$axis_ticks$is_major, , drop = FALSE]
  expect_equal(
    tk_sp$x0[tk_sp$label == "-100"],
    ggchord:::ggchord_collinear_x(0, "S1", lay_sp$sequence_reference),
    tolerance = 1e-10
  )
  expect_equal(
    tk_sp$x0[tk_sp$label == "100"],
    ggchord:::ggchord_collinear_x(100, "S2", lay_sp$sequence_reference),
    tolerance = 1e-10
  )
})

test_that("length_mode = 'group' requires explicit group_by across windows and rings", {
  s_g <- as_ggchord_seq(data.frame(seq_id = c("A", "B", "C"), length = c(1000, 500, 100), grp = c("G1", "G1", "G2")))
  w_g <- data.frame(instance_id = c("wA", "wB", "wC"), seq_id = c("A", "B", "C"),
    start = c(1, 1, 1), end = c(1000, 500, 100), row_id = c("r1", "r2", "r3"))
  expect_error(
    ggplot2::ggplot_build(ggchord(s_g) + coord_collinear() +
      layout_sequences(windows = w_g, length_mode = "group") + geom_seq()),
    "requires group_by"
  )
  expect_error(
    ggplot2::ggplot_build(ggchord(s_g) + coord_circular(rings = "sequences") +
      layout_ring(length_mode = "group") + geom_seq()),
    "requires group_by"
  )

  # Within G1: wA (1000) vs wB (500) preserves 2:1 ratio; G2 (wC = 100) fills full width independently
  w_gm <- w_g[, c("instance_id", "seq_id", "start", "end")]
  p_grp <- ggchord(s_g) + coord_collinear() +
    layout_sequences(windows = w_gm, length_mode = "group", group_by = "grp") + geom_seq()
  seq_df <- ggplot2::ggplot_build(p_grp)$data[[1L]]
  spans <- tapply(seq_df$x, seq_df$group, function(v) diff(range(v)))
  expect_equal(unname(spans[1L] / spans[2L]), 2, tolerance = 1e-6)
  expect_gt(unname(spans[3L]), unname(spans[1L]))

  # layout_ring(length_mode = "group") succeeds with group_by
  expect_no_error(ggplot2::ggplot_build(
    ggchord(s_g) + coord_circular(rings = "groups") +
      layout_sequences(group_by = "grp") + layout_ring(length_mode = "group") + geom_seq()
  ))
})

test_that("mixed-domain disparity stays silent, units_per_bp is retired, and extreme scale collapse errors", {
  s_mix <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(10000, 10), domain_type = c("cell", "point")))
  expect_no_message(ggplot2::ggplot_build(ggchord(s_mix) + coord_collinear() + geom_seq()))

  s1 <- as_ggchord_seq(data.frame(seq_id = "A", length = 1000))
  lay <- ggchord:::compute_chord_geometry(ggchord(s1) + coord_collinear() + geom_seq())
  expect_true("units_per_position" %in% names(lay$sequence_layout))
  expect_false("units_per_bp" %in% names(lay$sequence_layout))

  s_ext <- as_ggchord_seq(data.frame(seq_id = "C", length = 1e6))
  expect_error(
    ggplot2::ggplot_build(
      ggchord(s_ext) + coord_collinear() +
        layout_sequences(interval_scale = data.frame(seq_id = "C", start = c(1001, 2001), end = c(1100, 2100), scale = c(1e-20, 1e-20))) +
        geom_seq()
    ),
    "collapses adjacent piecewise knots"
  )
})

test_that("coord_matrix and layout_matrix support equal/group modes, index regions, physical gaps, and per-domain expand", {
  s5 <- as_ggchord_seq(data.frame(
    seq_id = c("A", "B", "C", "D", "E"),
    length = c(1000, 500, 250, 2000, 100),
    grp = c("G1", "G1", "G2", "G2", "G3")
  ))
  pt <- data.frame(seq_id = "A", pos = 500, seq_id2 = "D", pos2 = 1000)

  # Non-square 3x5 equal x equal with ratio = 1 yields 3 x 5 layout (1x1 square cells)
  b_eq <- ggplot2::ggplot_build(
    ggchord(s5) +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pt) +
      layout_matrix(x_order = c("A", "B", "C"), y_order = c("A", "B", "C", "D", "E"),
        x_length_mode = "equal", y_length_mode = "equal") +
      coord_matrix(ratio = 1)
  )
  cells_eq <- b_eq$data[[1L]]
  expect_equal(nrow(cells_eq), 15L)
  expect_equal(unname(cells_eq$xmax - cells_eq$xmin), rep(1, 15L), tolerance = 1e-12)
  expect_equal(unname(cells_eq$ymax - cells_eq$ymin), rep(1, 15L), tolerance = 1e-12)

  # Serial group mode requires group_by and allocates equal group spans
  expect_error(
    ggplot2::ggplot_build(
      ggchord(s5) +
        geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pt) +
        layout_matrix(x_length_mode = "group") + coord_matrix()
    ),
    "requires x_group_by"
  )
  b_grp <- ggplot2::ggplot_build(
    ggchord(s5) +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pt) +
      layout_matrix(x_order = c("A", "B", "C", "D"), y_order = "A",
        x_length_mode = "group", x_group_by = "grp", y_length_mode = "equal") +
      coord_matrix(ratio = 1)
  )
  w_x <- b_grp$data[[1L]]$xmax - b_grp$data[[1L]]$xmin
  expect_equal(w_x[1L] / w_x[2L], 2, tolerance = 1e-10)
  expect_equal(w_x[1L] + w_x[2L], 1, tolerance = 1e-10)
  expect_equal(w_x[3L] + w_x[4L], 1, tolerance = 1e-10)

  # Non-square reordered logical index region, entity-identity cells, and conflict checks
  b_reg <- ggplot2::ggplot_build(
    ggchord(s5[1:3, ]) +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
        data = data.frame(seq_id = c("A", "C"), pos = c(100, 100), seq_id2 = c("C", "A"), pos2 = c(100, 100))) +
      layout_matrix(x_order = c("A", "B", "C"), y_order = c("C", "A"),
        region = "lower", diag = "include") +
      coord_matrix()
  )
  expect_equal(nrow(b_reg$data[[1L]]), 3L)
  expect_error(layout_matrix(region = "lower", cells = matrix(TRUE, 2, 2)), "not both")
  expect_error(layout_matrix(region = "lower", diag = "only"), "cannot be combined")

  # Per-domain expand (layout_matrix overrides scale_seq_continuous) + physical gap
  b_exp <- ggplot2::ggplot_build(
    ggchord(s5[1:2, ]) +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
        data = data.frame(seq_id = "A", pos = 500, seq_id2 = "B", pos2 = 250)) +
      layout_matrix(x_order = c("A", "B"), y_order = c("A", "B"),
        x_length_mode = "equal", y_length_mode = "equal",
        x_expand = 0.1, x_gap = grid::unit(2, "mm"), y_gap = grid::unit(2, "mm"),
        y_direction = "top_to_bottom") +
      scale_seq_continuous(expand = 0.05) +
      coord_matrix(ratio = 1)
  )
  ce <- b_exp$data[[1L]]
  expect_equal(unique(round(ce$xmax - ce$xmin, 8)), 1.2)
  expect_equal(unique(round(ce$ymax - ce$ymin, 8)), 1.1)
})

test_that("geom_link_segment supports skeleton crossings and Matrix synchronized crop plus piecewise P(t)", {
  s2 <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 800)))
  seg2 <- data.frame(
    seq_id = "A", start = c(100, 500), end = c(300, 700),
    seq_id2 = "B", start2 = c(100, 400), end2 = c(300, 600),
    strand = c("+", "+"), strand2 = c("+", "-")
  )

  # Collinear dual-boundary segments: parallel forward vs X-crossing inversion
  b_col <- ggplot2::ggplot_build(
    ggchord(s2) + geom_seq() +
      geom_link_segment(aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2), data = seg2, route = "straight") +
      coord_collinear()
  )
  sd <- b_col$data[[2L]]
  expect_equal(length(unique(sd$group)), 4L)
  g1 <- sd[sd$group == 1, ]; g2 <- sd[sd$group == 2, ]
  g3 <- sd[sd$group == 3, ]; g4 <- sd[sd$group == 4, ]
  expect_true(g1$x[1] < g2$x[1] && g1$x[nrow(g1)] < g2$x[nrow(g2)])
  expect_true(g3$x[1] < g4$x[1] && g3$x[nrow(g3)] > g4$x[nrow(g4)])

  # Matrix synchronized window crop preserves exact alignment slope
  lk_sync <- data.frame(seq_id = "A", start = 101, end = 500, seq_id2 = "B", start2 = 101, end2 = 500,
    strand = "+", strand2 = "+")
  b_sync <- ggplot2::ggplot_build(
    ggchord(s2) +
      geom_link_segment(aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, strand = strand, strand2 = strand2), data = lk_sync) +
      layout_matrix(x_windows = data.frame(instance_id = "wA", seq_id = "A", start = 201, end = 400), y_order = "B") +
      coord_matrix(ratio = 1)
  )
  ds <- b_sync$data[[1L]]
  expect_equal(c(ds$y, ds$yend), c(200, 400), tolerance = 1e-10)
  expect_equal((ds$yend - ds$y) / (ds$xend - ds$x), 1, tolerance = 1e-10)

  # Matrix dual-axis piecewise knot union P(t)
  lk_pw <- data.frame(seq_id = "A", start = 1, end = 1000, seq_id2 = "B", start2 = 1, end2 = 800,
    strand = "+", strand2 = "+")
  b_pw <- ggplot2::ggplot_build(
    ggchord(s2) +
      geom_link_segment(aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, strand = strand, strand2 = strand2), data = lk_pw) +
      layout_matrix(
        x_order = "A", y_order = "B",
        x_interval_scale = data.frame(seq_id = "A", start = 201, end = 400, scale = 0.2),
        y_interval_scale = data.frame(seq_id = "B", start = 401, end = 600, scale = 0.2)
      ) + coord_matrix(ratio = 1)
  )
  dp <- b_pw$data[[1L]]
  expect_equal(nrow(dp), 6L)
  expect_equal(diff(dp$y) / diff(dp$x), c(0.8, 4.0, 0.8, 0.16, 0.8), tolerance = 1e-10)
})

test_that("Link four-piece Matrix contracts: Ribbon rects, Point aesthetics, Line degradation, and closed-form query", {
  s2 <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 800)))
  pts <- data.frame(seq_id = "A", pos = c(200, 600), seq_id2 = "B", pos2 = c(150, 550), grp = c("g1", "g2"))

  # geom_link_ribbon() draws 2D Cartesian GeomRect with independent window clip & preserves fill
  lk_r <- data.frame(seq_id = "A", start = 101, end = 500, seq_id2 = "B", start2 = 101, end2 = 500, val = 42)
  b_r <- ggplot2::ggplot_build(
    ggchord(s2) +
      geom_link_ribbon(aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = val), data = lk_r, colour = NA) +
      layout_matrix(x_windows = data.frame(instance_id = "wA", seq_id = "A", start = 201, end = 400), y_order = "B") +
      coord_matrix(ratio = 1)
  )
  dr <- b_r$data[[1L]]
  expect_equal(c(dr$xmax - dr$xmin, dr$ymin, dr$ymax), c(200, 100, 500), tolerance = 1e-10)
  expect_false(is.na(dr$fill[1L]))

  # geom_link_point() rejects skeleton coords; geom_link_line() degrades silently on defaults and warns on explicit linewidth
  expect_error(
    ggplot2::ggplot_build(ggchord(s2) + geom_seq() +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts) +
      coord_collinear()),
    "requires a 2D paired coordinate"
  )
  expect_no_warning(ggplot2::ggplot_build(
    ggchord(s2) +
      geom_link_line(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = grp), data = pts) +
      layout_matrix(x_order = "A", y_order = "B") + coord_matrix()
  ))
  expect_warning(
    b_deg <- ggplot2::ggplot_build(
      ggchord(s2) +
        geom_link_line(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, linewidth = pos),
          data = pts, linetype = "dashed") +
        layout_matrix(x_order = "A", y_order = "B") + coord_matrix()
    ),
    "linewidth"
  )
  expect_true(all(b_deg$data[[1L]]$size == 1.5))

  # map_ggchord_position() closed-form round-trip on Matrix with piecewise + equal + expand + top_to_bottom
  s_neg <- as_ggchord_seq(data.frame(seq_id = c("P", "Q"), start = c(-50, 0), end = c(50, 200)), domain_type = "point")
  p_m <- ggchord(s_neg) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
      data = data.frame(seq_id = "P", pos = 0, seq_id2 = "Q", pos2 = 100)) +
    layout_matrix(x_order = c("P", "Q"), y_order = c("P", "Q"),
      x_length_mode = "equal", y_length_mode = "equal",
      x_interval_scale = data.frame(seq_id = "P", start = -20, end = 20, scale = 0.25),
      x_expand = 0.05, y_expand = 0.05, y_direction = "top_to_bottom") +
    coord_matrix(ratio = 1)
  qx <- data.frame(source_seq_id = c("P", "Q"), source_position = c(-35, 150))
  fx <- map_ggchord_position(p_m, qx, from = "source", to = "display", axis = "x", width = 7, height = 7, device = "pdf")
  ix <- map_ggchord_position(p_m, fx[, "x", drop = FALSE], from = "display", to = "source", axis = "x", width = 7, height = 7, device = "pdf")
  expect_equal(ix$source_position, qx$source_position, tolerance = 1e-7)
})

test_that("Pack 2B: Matrix Track hosts, stat='bin' bins, grouped scale_for(by), region style & outer axes", {
  # 1. Precision header formatting on close numeric point domains
  s_prec <- as_ggchord_seq(data.frame(
    seq_id = c("N1", "N2"), start = c(1000.001, 2000.001), end = c(1000.002, 2000.002)
  ), domain_type = "point")
  b_prec <- ggplot2::ggplot_build(
    ggchord(s_prec) +
      geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
        data = data.frame(seq_id = "N1", pos = 1000.0015, seq_id2 = "N2", pos2 = 2000.0015)) +
      coord_matrix()
  )
  expect_match(b_prec$layout$panel_scales_x[[1L]]$secondary.axis$labels[1L], "1000\\.001-1000\\.002")

  # 2. Matrix 4-side Tracks + compatible multi-layer overlay + annotation Track
  s2 <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 800)), domain_type = "cell")
  sig <- data.frame(seq_id = rep(c("A", "B"), each = 6),
    pos = c(100, 250, 400, 600, 750, 900, 100, 220, 350, 500, 620, 740),
    val = c(1, 3, 2, 5, 4, 2, 10, 20, 15, 30, 25, 12))
  ann <- data.frame(seq_id = c("A", "B"), start = c(200, 150), end = c(500, 450), cls = c("Exon", "Repeat"))
  p_4s <- ggchord(s2) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
      data = data.frame(seq_id = "A", pos = 500, seq_id2 = "B", pos2 = 400)) +
    geom_track_col(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "top_ov", width = 40) +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "top_ov") +
    layout_track(id = "top_ov", side = "top", thickness = 10, gap = 2) +
    geom_track_interval(aes(seq_id = seq_id, start = start, end = end, fill = cls), data = ann, track = "bot_iv") +
    layout_track(id = "bot_iv", side = "bottom", thickness = 5, gap = 2) +
    geom_track_area(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "r_ar") +
    layout_track(id = "r_ar", side = "right", thickness = 8, gap = 2) +
    geom_track_point(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "l_pt") +
    layout_track(id = "l_pt", side = "negative", axis = "y", thickness = 8, gap = 2) +
    coord_matrix(ratio = 1)
  b_4s <- ggplot2::ggplot_build(p_4s)
  lay_4s <- b_4s$plot$ggchord$ref$layout
  expect_lt(lay_4s$xlim[1L], lay_4s$matrix_xlim[1L])
  expect_gt(lay_4s$xlim[2L], lay_4s$matrix_xlim[2L])
  expect_lt(lay_4s$ylim[1L], lay_4s$matrix_ylim[1L])
  expect_gt(lay_4s$ylim[2L], lay_4s$matrix_ylim[2L])

  # 3. Diagonal reuse Track + cross-magnitude stat='bin' (scalar & named bins) + scale_for(by = ~ seq_id) + outer axes
  s3 <- as_ggchord_seq(data.frame(seq_id = c("x1", "x2", "x3"),
    start = c(400, 0.025, -50), end = c(2700, 0.200, 50)), domain_type = "point")
  set.seed(7)
  uni3 <- data.frame(
    seq_id = rep(c("x1", "x2", "x3"), each = 40),
    pos = c(runif(40, 420, 2680), runif(40, 0.03, 0.195), runif(40, -45, 45))
  )
  pts3 <- data.frame(
    seq_id = c(rep("x1", 10), rep("x1", 10), rep("x2", 10)),
    pos    = c(runif(10, 500, 2500), runif(10, 500, 2500), runif(10, 0.04, 0.18)),
    seq_id2 = c(rep("x2", 10), rep("x3", 10), rep("x3", 10)),
    pos2   = c(runif(10, 0.04, 0.18), runif(10, -40, 40), runif(10, -40, 40))
  )
  p_diag <- ggchord(s3) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts3) +
    geom_track_bar(aes(seq_id = seq_id, pos = pos), data = uni3, stat = "bin",
      bins = c(x1 = 6, x2 = 8, x3 = 5), track = "dh") +
    layout_track(id = "dh", region = "diag") +
    scale_for(ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))),
      tracks = "dh", by = ~ seq_id) +
    layout_matrix(x_order = c("x1", "x2", "x3"), y_order = c("x1", "x2", "x3"),
      x_length_mode = "equal", y_length_mode = "equal", x_expand = 0.05, y_expand = 0.05,
      y_direction = "top_to_bottom", region = "lower", diag = "exclude", axis_display = "outer",
      cell_style = list(
        lower = list(fill = "#FFFFFF", colour = "#B0B8C1", grid = "both"),
        diag = list(fill = "#FFFFFF", colour = NA, grid = "x")
      )) +
    coord_matrix(ratio = 1)
  b_diag <- ggplot2::ggplot_build(p_diag)
  lay_diag <- b_diag$plot$ggchord$ref$layout
  # Row 1 ('x1') has only a diagonal reuse Track -> skips reference Y ticks!
  expect_true(all(b_diag$layout$panel_scales_y[[1L]]$breaks < lay_diag$y_frames[[1L]]$min[1L]))
  # Named bins respected & independent of Scale grouping / x_expand / region hiding
  stat_d1 <- lay_diag$prepared_track_layers[[1L]]$ggchord_input_data
  expect_equal(as.integer(table(stat_d1$seq_id)[c("x1", "x2", "x3")]), c(6L, 8L, 5L))
  b_diag_sh <- ggplot2::ggplot_build(
    ggchord(s3) +
      geom_track_bar(aes(seq_id = seq_id, pos = pos), data = uni3, stat = "bin",
        bins = c(x1 = 6, x2 = 8, x3 = 5), track = "dh") +
      layout_track(id = "dh", region = "diag") +
      scale_for(ggplot2::scale_y_continuous(), tracks = "dh", by = "shared") +
      layout_matrix(x_order = c("x1", "x2", "x3"), y_order = c("x1", "x2", "x3"),
        x_expand = 0, y_expand = 0, region = "all") +
      coord_matrix(ratio = 1)
  )
  stat_d2 <- b_diag_sh$plot$ggchord$ref$layout$prepared_track_layers[[1L]]$ggchord_input_data
  expect_identical(stat_d1$count, stat_d2$count)
  expect_identical(stat_d1$xmin, stat_d2$xmin)

  # 4. Duplicate display instances train independent scales under by = ~ instance_id
  w_dup <- data.frame(instance_id = c("A1", "A2"), seq_id = c("A", "A"), start = c(1, 501), end = c(400, 900))
  sig_dup <- data.frame(seq_id = "A", pos = c(100, 250, 600, 800), val = c(1, 2, 100, 200))
  b_dup <- ggplot2::ggplot_build(
    ggchord(s2) +
      geom_track_col(aes(seq_id = seq_id, pos = pos, y = val), data = sig_dup, track = "dt", width = 40) +
      layout_track(id = "dt", side = "top", thickness = 10) +
      scale_for(ggplot2::scale_y_continuous(), tracks = "dt", by = ~ instance_id) +
      layout_matrix(x_windows = w_dup, y_windows = w_dup) + coord_matrix()
  )
  gd <- b_dup$plot$ggchord$ref$layout$track_result$layer_geoms[[1L]]
  expect_equal(max(gd$y[gd$seq_id == "A1"]), max(gd$y[gd$seq_id == "A2"]), tolerance = 1e-6)

  # 5. Host & Scale error contracts (ambiguous side, invalid region, measure conflict)
  expect_error(layout_track(region = "margin_top"), "region supports 'diag'")
  expect_error(layout_track(region = "diag", side = "top"), "cannot be combined")
  expect_error(ggplot2::ggplot_build(
    ggchord(s2) + geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig) +
      layout_track(side = "positive") + coord_matrix()
  ), "ambiguous")
  expect_error(ggplot2::ggplot_build(
    ggchord(s2) + geom_seq() +
      geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "m1", measure = "GC") +
      layout_track(id = "m1") +
      geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "m2", measure = "Depth") +
      layout_track(id = "m2") +
      scale_for(ggplot2::scale_y_continuous(), tracks = c("m1", "m2"), by = "shared") +
      coord_collinear()
  ), "incompatible measure")
  expect_no_error(ggplot2::ggplot_build(
    ggchord(s2) + geom_seq() +
      geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "m1", measure = "GC") +
      layout_track(id = "m1") +
      geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "m2", measure = "Depth") +
      layout_track(id = "m2") +
      scale_for(ggplot2::scale_y_continuous(), tracks = c("m1", "m2"), by = ~ .track_id) +
      coord_collinear()
  ))
})

test_that("Pack 3-0 & Pack 3A: Stat binning edge cases, scale_for conflict guard, and real-device physical measurement", {
  # 1. Pack 3-0.3: Stat binning observed range vs explicit breaks, empty bins, constant data
  s_rng <- as_ggchord_seq(data.frame(seq_id = "A", start = 0, end = 1000), domain_type = "point")
  set.seed(11)
  obs_sub <- data.frame(seq_id = "A", pos = runif(40, 200, 600))
  d_obs <- ggplot2::ggplot_build(ggchord(s_rng) + geom_seq() +
    geom_track_bar(aes(seq_id = seq_id, pos = pos), data = obs_sub, stat = "bin", bins = 8) +
    coord_collinear())$plot$ggchord$ref$layout$track_statistics[[1L]]
  expect_equal(nrow(d_obs), 8L)
  expect_gte(min(d_obs$xmin), 199.9)
  expect_lte(max(d_obs$xmax), 600.1)

  d_full <- ggplot2::ggplot_build(ggchord(s_rng) + geom_seq() +
    geom_track_bar(aes(seq_id = seq_id, pos = pos), data = obs_sub, stat = "bin",
      breaks = seq(0, 1000, length.out = 9)) +
    coord_collinear())$plot$ggchord$ref$layout$track_statistics[[1L]]
  expect_equal(c(min(d_full$xmin), max(d_full$xmax)), c(0, 1000), tolerance = 1e-8)
  expect_true(any(d_full$count == 0))

  d_const <- ggplot2::ggplot_build(ggchord(s_rng) + geom_seq() +
    geom_track_bar(aes(seq_id = seq_id, pos = pos), data = data.frame(seq_id = "A", pos = rep(500, 10)),
      stat = "bin", bins = 8) +
    coord_collinear())$plot$ggchord$ref$layout$track_statistics[[1L]]
  expect_equal(sum(d_const$count), 10)

  # 2. Pack 3-0.4: scale_for(by = ~ ...) user-column conflict guard & per-segment grouped axes
  s2 <- as_ggchord_seq(data.frame(seq_id = c("A", "B"), length = c(1000, 800)), domain_type = "cell")
  sig_clash <- data.frame(seq_id = rep(c("A", "B"), each = 4),
    pos = c(100, 300, 600, 900, 100, 300, 500, 700),
    val = c(1, 2, 10, 20, 5, 6, 50, 60),
    instance_id = rep(c("g1", "g1", "g2", "g2"), 2))
  expect_error(ggplot2::ggplot_build(
    ggchord(s2) +
      geom_track_col(aes(seq_id = seq_id, pos = pos, y = val), data = sig_clash, track = "tc", width = 40) +
      layout_track(id = "tc", side = "top", thickness = 10) +
      scale_for(ggplot2::scale_y_continuous(), tracks = "tc", by = ~ instance_id) +
      coord_matrix()
  ), "ambiguous grouping variable")
  b_eng <- ggplot2::ggplot_build(
    ggchord(s2) +
      geom_track_col(aes(seq_id = seq_id, pos = pos, y = val), data = sig_clash, track = "tc", width = 40) +
      layout_track(id = "tc", side = "top", thickness = 10) +
      scale_for(ggplot2::scale_y_continuous(), tracks = "tc", by = ~ .instance_id) +
      coord_matrix()
  )
  expect_equal(length(unique(b_eng$plot$ggchord$ref$layout$track_result$axes$tc$data$seq_id)), 2L)

  # 3. Pack 3A: Same plot p across 6x4.5in and 10x8in PDF devices keeps exact physical mm without mutating p
  s3 <- as_ggchord_seq(data.frame(seq_id = c("A", "B", "C"), length = c(1000, 1000, 1000)), domain_type = "cell")
  pts3 <- data.frame(seq_id = c("A", "B", "C"), seq_id2 = c("A", "B", "C"), pos = c(500, 500, 500), pos2 = c(500, 500, 500))
  sig3 <- data.frame(seq_id = rep(c("A", "B", "C"), each = 4), pos = rep(c(150, 400, 650, 850), 3), val = rep(c(1, 3, 2, 4), 3))
  p_phys <- ggchord(s3) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts3) +
    geom_track_col(aes(seq_id = seq_id, pos = pos, y = val), data = sig3, track = "top_s", width = 100) +
    layout_track(id = "top_s", side = "top", thickness = 10, gap = 2, axis_show = FALSE) +
    layout_matrix(x_length_mode = "equal", y_length_mode = "equal",
      x_gap = grid::unit(3, "mm"), y_gap = grid::unit(3, "mm")) +
    coord_matrix(ratio = 1) +
    ggplot2::labs(title = "Device invariance test")

  measure_mm <- function(p, w, h) {
    tf <- tempfile(fileext = ".pdf")
    grDevices::pdf(tf, width = w, height = h)
    on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)
    gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(p))
    ctx <- attr(gt, "ggchord_render_context")
    lay <- attr(gt, "ggchord_render_layout")
    xf <- lay$x_frames[[1L]]; yf <- lay$y_frames[[1L]]
    c(gap_x = (xf$min[2L] - xf$max[1L]) / ctx$units_per_mm[["x"]],
      gap_y = (yf$min[2L] - yf$max[1L]) / ctx$units_per_mm[["y"]],
      track_w = lay$track_result$track_bands_info[[1L]]$placements$top_s$width_u / ctx$units_per_mm[["y"]],
      passes = ctx$refinement_passes)
  }
  m1 <- measure_mm(p_phys, 6, 4.5)
  m2 <- measure_mm(p_phys, 10, 8)
  expect_equal(unname(m1[c("gap_x", "gap_y", "track_w")]), c(3, 3, 10), tolerance = 0.05)
  expect_equal(unname(m2[c("gap_x", "gap_y", "track_w")]), c(3, 3, 10), tolerance = 0.05)
  expect_null(p_phys$coordinates$limits$x)

  # 4. Pack 3A: Non-physical Matrix keeps 0-pass fast path; impossible physical budget errors explicitly
  p_fast <- ggchord(s3) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts3) +
    coord_matrix(ratio = 1)
  expect_equal(unname(measure_mm(p_fast, 7, 7)["passes"]), 0)

  p_tight <- ggchord(s3) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts3) +
    layout_matrix(x_length_mode = "equal", y_length_mode = "equal",
      x_gap = grid::unit(40, "mm"), y_gap = grid::unit(40, "mm")) +
    coord_matrix(ratio = 1)
  tf_t <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf_t, width = 3.5, height = 3.5)
  on.exit({ if (grDevices::dev.cur() > 1L) grDevices::dev.off(); unlink(tf_t) }, add = TRUE)
  expect_error(ggplot2::ggplot_gtable(ggplot2::ggplot_build(p_tight)), "insufficient|exceed")
})

test_that("Pack 3B: Fusion five-level alignment (L2/L3/L4/L5), fast path, and explicit diagnostics", {
  eval_fusion_pdf <- function(p, w = 8, h = 6) {
    tf <- tempfile(fileext = ".pdf")
    grDevices::pdf(tf, width = w, height = h)
    on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)
    ggchord:::ggchord_build_fusion(p)
  }

  # 1. L2 align_panels ('h', 'hv'), spanning cells, nested Fusion, slender <10mm panel, and 0-rebuild fast path
  df1 <- data.frame(x = 1:6, y = (1:6) * 1000)
  df2 <- data.frame(x = 1:6, y = c(0.2, 0.5, 0.3, 0.8, 0.4, 0.9))
  p_a <- ggplot2::ggplot(df1, ggplot2::aes(x, y)) + ggplot2::geom_line() + ggplot2::labs(y = "Wide Y Axis")
  p_b <- ggplot2::ggplot(df2, ggplot2::aes(x, y)) + ggplot2::geom_col() + ggplot2::labs(y = "Y")
  p_c <- ggplot2::ggplot(df2, ggplot2::aes(x, y)) + ggplot2::geom_point() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  r_fast <- eval_fusion_pdf(ggchord_fusion(list(a = p_a, b = p_b), layout = layout_fusion_grid(ncol = 2)), 7, 4)
  expect_true(all(r_fast$export$metadata$panel_rebuilds == 0L))

  des_span <- matrix(c("hdr", "hdr", "l", "r"), nrow = 2, byrow = TRUE)
  r_span <- eval_fusion_pdf(ggchord_fusion(list(hdr = p_a, l = p_b, r = p_c),
    layout = layout_fusion_grid(des_span, widths = c(1, 2), heights = c(1, 1.8), align_panels = "hv")), 8, 5.5)
  expect_lt(r_span$export$metadata$panel_alignment$max_residual_mm, 0.08)

  p_slender <- ggplot2::ggplot(df2, ggplot2::aes(x, y)) +
    ggplot2::geom_tile(ggplot2::aes(y = 1, fill = y), height = 1) +
    ggplot2::theme_void() + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(1, 2, 1, 2, "mm"))
  r_sl <- eval_fusion_pdf(ggchord_fusion(list(s = p_slender, m = p_a),
    layout = layout_fusion_grid(ncol = 1, heights = c(0.08, 1), align_panels = "h")), 7, 4)
  expect_lt(diff(unlist(r_sl$export$panels[1, c("panel_ymin", "panel_ymax")])), 10)
  expect_lt(r_sl$export$metadata$panel_alignment$max_residual_mm, 0.08)

  f_in <- ggchord_fusion(list(u = p_b, v = p_c), layout = layout_fusion_grid(ncol = 1, align_panels = "h"))
  r_nest <- eval_fusion_pdf(ggchord_fusion(list(l = p_a, r = f_in),
    layout = layout_fusion_grid(matrix(c("l", "r"), nrow = 1), align_panels = "v")), 8, 5)
  expect_lt(r_nest$export$metadata$panel_alignment$max_residual_mm, 0.08)

  # 2. Fixed aspect ratio feasible & infeasible (1D and 2D)
  p_sq <- ggplot2::ggplot(data.frame(x = c(0, 10), y = c(0, 10)), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + ggplot2::coord_fixed(ratio = 1)
  p_r2 <- ggplot2::ggplot(data.frame(x = c(0, 10), y = c(0, 10)), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + ggplot2::coord_fixed(ratio = 2)
  r_fx_ok <- eval_fusion_pdf(ggchord_fusion(list(a = p_sq, b = p_b),
    layout = layout_fusion_grid(ncol = 1, align_panels = "h")), 6, 6)
  pba <- r_fx_ok$export$panels[1, ]
  expect_equal((pba$panel_ymax - pba$panel_ymin) / (pba$panel_xmax - pba$panel_xmin), 1, tolerance = 0.01)
  expect_error(eval_fusion_pdf(ggchord_fusion(list(a = p_sq, b = p_sq, c = p_sq, d = p_r2),
    layout = layout_fusion_grid(matrix(c("a", "b", "c", "d"), nrow = 2, byrow = TRUE), align_panels = "hv")), 7, 7),
    "infeasible|not converge|fixed-aspect")

  # 3. L3/L5 dual-ggchord non-uniform rows & cols, Matrix-Collinear interval match, Pack 3A synergy, and L3/syntax errors
  s3 <- as_ggchord_seq(data.frame(seq_id = c("S1", "S2", "S3"), length = c(1000, 850, 920)), domain_type = "cell")
  g3 <- data.frame(seq_id = c("S1", "S2", "S3"), start = c(100, 200, 150), end = c(450, 600, 500),
    strand = c("+", "-", "+"), val = c(10, 50, 90))
  p_ref_nu <- ggchord(s3) + geom_seq() +
    geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = val), data = g3, id = "g") +
    layout_sequences(order = c("S1", "S2", "S3"), gap = c(S1 = 10, S2 = 24, S3 = 10)) + coord_collinear(expand = TRUE)
  p_tgt_c <- ggchord(s3) + geom_seq() +
    geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = g3) +
    layout_sequences(order = c("S1", "S2", "S3"), gap = 12) + coord_collinear(expand = TRUE)
  r_nu <- eval_fusion_pdf(ggchord_fusion(list(ref = p_ref_nu, tgt = p_tgt_c),
    layout = layout_fusion_grid(matrix(c("ref", "tgt"), nrow = 1), align_panels = "v",
      align_rows = list(ref = "tgt"))), 9, 4.8)
  expect_lt(r_nu$export$metadata$entity_alignment[[1L]]$residual_mm, 0.05)

  p_bar <- ggplot2::ggplot(data.frame(seq_id = c("S3", "S1", "S2"), score = c(12, 48, 31)),
    ggplot2::aes(score, seq_id)) + ggplot2::geom_col()
  expect_error(eval_fusion_pdf(ggchord_fusion(list(ref = p_ref_nu, bar = p_bar),
    layout = layout_fusion_grid(matrix(c("ref", "bar"), nrow = 1), align_rows = list(ref = "bar"))), 8, 4),
    "non-uniformly spaced")

  # Legacy unnamed list, duplicate char keys, cycles, inverted syntax all error explicitly
  expect_error(layout_fusion_grid(align_rows = list(c("ref", "bar"))), "named|unnamed")
  expect_error(layout_fusion_grid(align_rows = c(ref = "a", ref = "b")), "duplicate reference key")
  expect_error(layout_fusion_grid(align_rows = list(a = "b", b = "a")), "cyclic")
  expect_error(eval_fusion_pdf(ggchord_fusion(list(ref = p_tgt_c, bar = p_bar),
    layout = layout_fusion_grid(matrix(c("ref", "bar"), nrow = 1), align_rows = c(bar = "ref"))), 8, 4),
    "ref -> target|not a supported")

  # L3 piecewise incompatibility vs match on Matrix <-> Collinear
  s1 <- as_ggchord_seq(data.frame(seq_id = "chr1", length = 1000), domain_type = "cell")
  isc <- data.frame(seq_id = "chr1", start = 200, end = 600, scale = 0.2)
  p_mpw <- ggchord(s1) + geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
    data = data.frame(seq_id = "chr1", pos = 500, seq_id2 = "chr1", pos2 = 500)) +
    layout_matrix(x_interval_scale = isc) + coord_matrix(ratio = 1)
  p_cu <- ggchord(s1) + geom_seq() + coord_collinear()
  p_cpw <- ggchord(s1) + geom_seq() + layout_sequences(interval_scale = isc) + coord_collinear()
  expect_error(eval_fusion_pdf(ggchord_fusion(list(ref = p_mpw, tgt = p_cu),
    layout = layout_fusion_grid(ncol = 1, align_cols = list(ref = "tgt"))), 6, 6), "piecewise|interval_scale")
  r_pw <- eval_fusion_pdf(ggchord_fusion(list(ref = p_mpw, tgt = p_cpw),
    layout = layout_fusion_grid(ncol = 1, align_cols = list(ref = "tgt"))), 6, 6)
  expect_lt(r_pw$export$metadata$entity_alignment[[1L]]$residual_mm, 0.05)

  # 4. L4 ordinary ggplot2 layer_index vs string "1", post-Stat training, guides='collect' vs 'keep'
  df_gg <- data.frame(x = 1:3, y = 1:3, m = c(20, 80, 150), grp = c("A", "B", "A"))
  p_gg <- ggplot2::ggplot(df_gg, ggplot2::aes(x, y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = m)) + ggplot2::geom_point(ggplot2::aes(colour = grp))
  r_l4 <- eval_fusion_pdf(ggchord_fusion(list(gc = p_ref_nu, gg = p_gg),
    layout = layout_fusion_grid(ncol = 2), guides = "collect") +
    scale_for(ggplot2::scale_fill_viridis_c(name = "M"),
      layers = data.frame(panel_path = I(list("gc", "gg")), layer_id = c("g", NA_character_),
        layer_index = c(NA_integer_, 1L))), 9, 4.5)
  expect_equal(r_l4$export$metadata$shared_scales[[1L]]$limits, c(10, 150))
  expect_equal(r_l4$export$metadata$guide_layout$collected$shared, 2L)
  expect_error(eval_fusion_pdf(ggchord_fusion(list(gc = p_ref_nu, gg = p_gg)) +
    scale_for(ggplot2::scale_fill_viridis_c(),
      layers = data.frame(panel_path = I(list("gc", "gg")), layer_id = c("g", "1"))), 8, 4),
    "ordinary ggplot2|layer_index")

  # 5. Matrix cell_style lightweight theme(panel.border / panel.grid.major.x/.y) inheritance
  pts3 <- data.frame(seq_id = c("S1", "S2", "S3"), seq_id2 = c("S1", "S2", "S3"), pos = c(500, 500, 500), pos2 = c(500, 500, 500))
  b_th <- ggplot2::ggplot_build(ggchord(s3) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts3) +
    layout_matrix(cell_style = list(default = list(fill = "#FFFFFF", grid = "both"))) +
    coord_matrix() +
    ggplot2::theme(panel.border = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#FF0000", linewidth = 0.5)))
  expect_identical(unique(unlist(lapply(b_th$data, function(d) if ("xend" %in% names(d)) d$colour))), "#FF0000")
})

test_that("AUD-01: Matrix and Grid track numerical axes preserve trained scales without losing ticks", {
  extract_axes <- function(p) {
    b <- ggplot2::ggplot_build(p)
    out <- list()
    for (i in seq_along(b$plot$layers)) {
      ld <- b$plot$layers[[i]]$data
      if (!is.data.frame(ld) || !".component" %in% names(ld) ||
          !any(grepl("^track_axis_", ld$.component))) next
      expect_equal(nrow(ld), nrow(b$data[[i]]))
      cols <- c(".component", "track_id", "seq_id", "label", "x", "y")
      for (cl in cols) if (!cl %in% names(ld)) ld[[cl]] <- NA
      out[[length(out) + 1L]] <- ld[, cols, drop = FALSE]
    }
    if (!length(out)) return(data.frame(.component = character(), track_id = character(),
      seq_id = character(), label = character(), x = numeric(), y = numeric(),
      stringsAsFactors = FALSE))
    do.call(rbind, out)
  }

  s2 <- as_ggchord_seq(data.frame(seq_id = c("S1", "S2"), length = c(1000, 800)), domain_type = "cell")
  pts <- data.frame(seq_id = c("S1", "S2"), pos = c(200, 300), seq_id2 = c("S1", "S2"), pos2 = c(250, 350))
  td <- data.frame(
    seq_id = rep(c("S1", "S2"), each = 5),
    pos = c(seq(100, 900, length.out = 5), seq(100, 700, length.out = 5)),
    val = c(10, 30, 50, 70, 90, 20, 40, 60, 80, 50),
    logv = c(1, 10, 100, 1000, 100, 1, 10, 100, 500, 50)
  )

  # 1. All 5 Matrix hosts (top, bottom, left, right, diag) emit ticks & labels on auto scales
  p_hosts <- ggchord(s2) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts) +
    geom_track_area(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_top") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_bot") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_left") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_right") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_diag") +
    layout_track(id = "t_top", side = "top", thickness = grid::unit(12, "mm")) +
    layout_track(id = "t_bot", side = "bottom", thickness = grid::unit(12, "mm")) +
    layout_track(id = "t_left", side = "left", thickness = grid::unit(12, "mm")) +
    layout_track(id = "t_right", side = "right", thickness = grid::unit(12, "mm")) +
    layout_track(id = "t_diag", region = "diag", axis_show = TRUE) +
    coord_matrix()
  ax_h <- extract_axes(p_hosts)
  for (tid in c("t_top", "t_bot", "t_left", "t_right")) {
    expect_gte(sum(ax_h$.component == "track_axis_text" & ax_h$track_id == tid), 2L)
    expect_gte(sum(ax_h$.component == "track_axis_tick" & ax_h$track_id == tid), 2L)
  }
  expect_gte(sum(ax_h$.component == "track_axis_text" & ax_h$track_id == "t_diag"), 4L)

  # 2. Explicit breaks/labels/limits, partial limits, reversed & log10 transforms
  p_sc <- ggchord(s2) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts) +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_exp") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_rev") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = logv), data = td, track = "t_log") +
    layout_track(id = "t_exp", side = "left", thickness = grid::unit(14, "mm")) +
    layout_track(id = "t_rev", side = "top", thickness = grid::unit(14, "mm")) +
    layout_track(id = "t_log", side = "right", thickness = grid::unit(14, "mm")) +
    scale_for(ggplot2::scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100),
      labels = c("Lo", "Mid", "Hi")), tracks = "t_exp") +
    scale_for(ggplot2::scale_y_reverse(), tracks = "t_rev") +
    scale_for(ggplot2::scale_y_log10(breaks = c(1, 10, 100, 1000)), tracks = "t_log") +
    coord_matrix()
  ax_sc <- extract_axes(p_sc)
  tx_exp <- ax_sc[ax_sc$.component == "track_axis_text" & ax_sc$track_id == "t_exp", ]
  expect_identical(tx_exp$label, c("Lo", "Mid", "Hi"))
  tx_rev <- ax_sc[ax_sc$.component == "track_axis_text" & ax_sc$track_id == "t_rev", ]
  expect_gte(nrow(tx_rev), 2L)
  expect_true(all(diff(tx_rev$y[order(as.numeric(tx_rev$label))]) < 0))
  tx_log <- ax_sc[ax_sc$.component == "track_axis_text" & ax_sc$track_id == "t_log", ]
  x_log <- tx_log$x[match(c("1", "10", "100", "1000"), trimws(tx_log$label))]
  expect_equal(diff(x_log)[1L], diff(x_log)[2L], tolerance = 1e-6)

  # 3. Shared vs grouped independent scales and legitimate axis suppression
  td_g <- td
  td_g$val[td_g$seq_id == "S2"] <- td_g$val[td_g$seq_id == "S2"] * 10
  p_grp <- ggchord(s2) +
    geom_link_point(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = pts) +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td_g, track = "t_grp") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_off") +
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = td, track = "t_bnull") +
    layout_track(id = "t_grp", side = "top", thickness = grid::unit(14, "mm")) +
    layout_track(id = "t_off", side = "bottom", thickness = grid::unit(12, "mm"), axis_show = FALSE) +
    layout_track(id = "t_bnull", side = "right", thickness = grid::unit(12, "mm")) +
    scale_for(ggplot2::scale_y_continuous(), tracks = "t_grp", by = ~ seq_id) +
    scale_for(ggplot2::scale_y_continuous(breaks = NULL), tracks = "t_bnull") +
    coord_matrix()
  ax_g <- extract_axes(p_grp)
  expect_lt(max(as.numeric(ax_g$label[ax_g$.component == "track_axis_text" & ax_g$seq_id == "S1"])), 100)
  expect_gt(max(as.numeric(ax_g$label[ax_g$.component == "track_axis_text" & ax_g$seq_id == "S2"])), 400)
  expect_equal(sum(ax_g$track_id == "t_off"), 0L)
  expect_equal(sum(ax_g$.component %in% c("track_axis_tick", "track_axis_text") & ax_g$track_id == "t_bnull"), 0L)
  expect_gt(sum(ax_g$.component == "track_axis_line" & ax_g$track_id == "t_bnull"), 0L)

  # 4. coord_grid() track host (same $clone() root cause)
  aln <- data.frame(seq_id = rep(c("S1", "S2"), each = 6), pos = rep(1:6, 2),
    letter = c("A", "C", "G", "T", "A", "C", "T", "G", "C", "A", "T", "G"))
  p_grid <- ggchord(aln, aes(seq_id = seq_id, pos = pos, letter = letter)) +
    geom_residue_tile() +
    geom_track_line(aes(pos = pos, y = val), data = data.frame(pos = 1:6, val = c(10, 30, 50, 70, 90, 60)), track = "gs") +
    layout_track(id = "gs", side = "top", thickness = 10) +
    coord_grid()
  ax_grid <- extract_axes(p_grid)
  expect_gte(sum(ax_grid$.component == "track_axis_text"), 2L)
  expect_equal(sum(ax_grid$.component == "track_axis_tick"), sum(ax_grid$.component == "track_axis_text"))
})
