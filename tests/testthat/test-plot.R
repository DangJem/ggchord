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
