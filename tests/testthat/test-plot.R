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
