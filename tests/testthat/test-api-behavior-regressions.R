test_that("normalizing a reversed second endpoint retains its source address", {
  sequences <- data.frame(seq_id = c("A", "B"), length = 20)
  link <- data.frame(seq_id = "A", seq_id2 = "B",
    start = 2, end = 5, start2 = 7, end2 = 4)
  result <- clean_ggchord_data(ggchord_data(sequences, links = link),
    reversed_interval = "normalize")$links$main

  expect_identical(result$seq_id2, "B")
  expect_equal(c(result$start2, result$end2), c(4, 7))
  expect_equal(c(result$source_start2, result$source_end2), c(7, 4))
  expect_identical(result$strand2, "-")
})

test_that("declared Stat n is forwarded without accepting misspelled na.rm", {
  track <- data.frame(seq_id = "A", pos = 1:20, value = 2 * (1:20) + 1)
  stat <- ggplot2::ggproto(NULL, ggplot2::Stat,
    required_aes = c("x", "y"),
    compute_group = function(data, scales, n = 7L) {
      data[seq_len(n), , drop = FALSE]
    })
  p <- ggchord(data.frame(seq_id = "A", length = 25), aes(seq_id = seq_id, length = length)) +
    geom_seq() + coord_collinear() +
    geom_track_line(aes(pos, value, seq_id = seq_id), data = track, stat = stat, n = 9L)
  statistic <- export_ggchord_layout(p, stages = "statistic")$statistic[[2]]$data

  expect_equal(nrow(statistic), 9L)
  expect_equal(statistic$track_value, track$value[1:9])
  expect_error(geom_track_line(stat = "smooth", n = 9L, na.r = TRUE),
    "Spell out argument 'na.r'")
})

test_that("cropping a Grid changes visibility without renumbering source cells", {
  cells <- as_ggchord_grid(c(A = "ACGT", B = "TGCA"))
  p <- ggchord(data = cells) +
    geom_grid(aes(column, row_id, letter, seq_id = seq_id, pos = pos,
      alphabet = alphabet, alignment_id = alignment_id), id = "cells") +
    coord_grid(xlim = c(.5, 3.5), expand = FALSE)
  measured <- measure_ggchord_layout(p, 6, 4, device = "pdf")
  visible <- map_ggchord_position(measured,
    data.frame(source_seq_id = "A", source_position = 1:4))
  source <- map_alignment_position(p, data.frame(seq_id = "A", pos = 1:4))

  expect_length(measured$failures, 0L)
  expect_identical(visible$status, c(rep("available", 3), "unavailable"))
  expect_equal(visible$x[1:3], c(1, 3, 5) / 6)
  expect_identical(visible$reason[4], "not_present")
  expect_equal(source$column, 1:4)
})

test_that("explicit collinear expansion converges without repeating the data callback", {
  references <- data.frame(seq_id = c("A", "B"), length = c(1000, 900))
  links <- data.frame(seq_id = "A", seq_id2 = "B",
    start = c(100, 400), end = c(240, 620),
    start2 = c(150, 450), end2 = c(290, 650), strand = "+", strand2 = c("+", "-"))
  calls <- 0L
  link_data <- function(references) {
    calls <<- calls + 1L
    links
  }
  p <- ggchord(references, aes(seq_id = seq_id, length = length)) + geom_seq() +
    geom_link_ribbon(aes(seq_id, start, end, seq_id2, start2, end2,
      strand = strand, strand2 = strand2), data = link_data) +
    coord_collinear(expand = TRUE, fit = "geometry")
  measured <- measure_ggchord_layout(p, 10, 5, device = "pdf")

  expect_length(measured$failures, 0L)
  expect_true(measured$result$leaf$context$converged)
  expect_identical(calls, 1L)
})

test_that("empty source-address fields do not merge independent local members", {
  references <- data.frame(seq_id = c("A", "B"), length = 20)
  links <- data.frame(seq_id = "A", seq_id2 = "B",
    start = c(1L, 3L, 5L), end = c(2L, 4L, 6L),
    start2 = c(7L, 9L, 11L), end2 = c(8L, 10L, 12L),
    strand = "+", strand2 = "+", link_id = c("one", "two", "three"),
    weight = c(2L, 5L, 11L))
  local_rows <- do.call(rbind, lapply(seq_len(nrow(links)),
    function(i) as_ggchord_link(links[i, , drop = FALSE])))
  expect_identical(local_rows$.source_row, rep(1L, 3L))

  for (tokens in list(rep(NA_character_, 3L), c(NA_character_, NA_character_, "source-3"))) {
    input <- transform(local_rows, .source_token = tokens)
    merged <- merge_ggchord_links(input, max_gap = 0)
    bundled <- bundle_ggchord_links(input, sequences = references, bins = 1L,
      weight = "weight")
    expect_equal(merged$n_members, 3L)
    expect_equal(bundled$n_members, 3L)
    expect_equal(bundled$sum_weight, 18)
    expect_equal(merge_ggchord_links(merged)$n_members, 3L)
    expect_identical(data_report(merged)$metadata$source_records$link_id, links$link_id)
  }
})

test_that("overlapping source and instance IDs are restored once in geometry", {
  references <- data.frame(seq_id = c("A", "B"), length = 180)
  ids <- c("B", "W", "A")
  windows <- data.frame(seq_id = c("A", "A", "B"), instance_id = ids,
    start = c(21, 41, 21), end = c(100, 160, 100))
  features <- data.frame(seq_id = c("A", "B"), feature_id = c("X", "Y"),
    start = 60, end = 72, strand = "+")
  links <- data.frame(seq_id = c("A", "B"), seq_id2 = c("B", "A"),
    start = 47, end = 54, start2 = 82, end2 = 89,
    instance_id = ids[c(1, 3)], instance_id2 = ids[c(3, 2)])
  p <- ggchord(references, aes(seq_id = seq_id, length = length)) + geom_seq(id = "back") +
    geom_feature(aes(seq_id, start, end, strand, feature_id = feature_id),
      data = features, id = "features", shape = "block") +
    geom_link_ribbon(aes(seq_id, start, end, seq_id2, start2, end2,
      instance_id = instance_id, instance_id2 = instance_id2), data = links, id = "links") +
    layout_sequences(windows = windows, order = ids) +
    coord_collinear(row_gap = 18)
  result <- export_ggchord_layout(p, stages = c("source", "position", "geometry"),
    width = 8, height = 5, device = "pdf")
  layer_geometry <- function(id)
    Filter(function(x) x$layer_id == id, result$geometry$layers)[[1L]]$data[[1L]]
  observed <- layer_geometry("features")
  feature_source <- features$seq_id[match(observed$feature_id, features$feature_id)]
  shown <- layer_geometry("links")
  origins <- shown$source_row

  expect_true(setequal(observed$display_instance_id, ids))
  expect_equal(observed$seq_id, feature_source)
  expect_equal(shown$seq_id, links$seq_id[origins])
  expect_equal(shown$seq_id2, links$seq_id2[origins])
  expect_equal(shown$q_instance, links$instance_id[origins])
  expect_equal(shown$s_instance, links$instance_id2[origins])
})

test_that("non-first facets retain the parent display instance address", {
  references <- data.frame(seq_id = c("A", "B"), length = 180)
  ids <- c("B", "W", "A")
  windows <- data.frame(seq_id = c("A", "A", "B"), instance_id = ids,
    start = c(21, 41, 21), end = c(100, 160, 100))
  features <- data.frame(seq_id = c("A", "B"), feature_id = c("X", "Y"),
    start = 60, end = 72, strand = "+")
  p <- ggchord(references, aes(seq_id = seq_id, length = length)) +
    geom_seq(id = "back", shape = "band",
      thickness = 2, position = position_offset(0)) +
    geom_feature(aes(seq_id, start, end, strand, feature_id = feature_id),
      data = features, id = "features", shape = "block",
      thickness = 2, position = position_offset(4)) +
    layout_sequences(windows = windows, order = ids, length_mode = "equal") +
    coord_collinear(align = "start", row_gap = 18, xlim = c(-.25, 2.25), ylim = c(-1.875, .525),
      fit = "manual", expand = FALSE) + scale_seq_continuous(guide = "none") +
    ggplot2::facet_wrap(ggplot2::vars(seq_id), nrow = 1)
  measured <- measure_ggchord_layout(p, 10, 5, device = "pdf")
  facet <- list(seq_id = "B")
  forward <- map_ggchord_position(measured, data.frame(source_seq_id = "B",
    source_position = 66), facet = facet, instance = "A")
  reverse <- map_ggchord_position(measured, data.frame(x = .555, y = .78125),
    from = "display", to = "source", facet = facet, instance = "A")
  result <- export_ggchord_layout(measured, stages = "geometry")
  shape <- Filter(function(x) x$layer_id == "features",
    result$geometry$layers)[[1L]]$data[[1L]]
  shown <- shape[shape$feature_id == "Y", , drop = FALSE]

  expect_length(measured$failures, 0L)
  expect_identical(forward$status, "available")
  expect_identical(forward$instance_id, "A")
  expect_true(abs(forward$x - .555) < 1e-7 && abs(forward$y - .78125) < 1e-7)
  expect_identical(reverse$status, "available")
  expect_identical(reverse$source_seq_id, "B")
  expect_true(abs(reverse$source_position - 66) < 1e-7)
  expect_true(nrow(shown) > 0 && all(shown$seq_id == "B" & shown$display_instance_id == "A"))
})

test_that("Sankey default labels use source names rather than mirrored keys", {
  references <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 70, 50))
  p <- ggchord(references, aes(seq_id = seq_id, length = length)) + geom_seq() +
    geom_seq_label(aes(seq_id)) +
    coord_sankey(axis = "y", fit = "geometry")
  grDevices::pdf(NULL, width = 8, height = 5)
  on.exit(grDevices::dev.off(), add = TRUE)
  rendered <- ggplot2::ggplotGrob(p)
  positions <- attr(rendered, "ggchord_render_layout")$annotation_positions

  expect_equal(nrow(positions), 6L)
  expect_true(all(positions$status == "placed"))
  grid::grid.newpage()
  grid::grid.draw(rendered)
  grid::grid.force()
  names <- unique(grid::grid.ls(recursive = TRUE, print = FALSE)$name)
  drawn <- unlist(lapply(names, function(name) {
    g <- grid::grid.get(name)
    if (inherits(g, "text")) as.character(g$label)
  }), use.names = FALSE)
  expect_equal(sort(drawn[drawn %in% c("A", "B", "C")]), rep(c("A", "B", "C"), each = 2L))
  expect_true(!any(grepl("^(left|right):", drawn)))
})

test_that("integer gap thresholds cannot drop links near the endpoint limit", {
  limit <- .Machine$integer.max
  x <- data.frame(seq_id = "A", seq_id2 = "B",
    start = c(limit - 4L, limit - 1L), end = c(limit - 3L, limit),
    start2 = c(1L, 3L), end2 = c(2L, 4L),
    strand = "+", strand2 = "+", identity_pct = c(87, 87),
    link_id = c("first", "second"))
  for (flip in c(FALSE, TRUE)) {
    input <- if (flip) transform(x, start = x$start2, end = x$end2,
      start2 = x$start, end2 = x$end) else x
    integer_gap <- c(q = 4L, s = 4L)
    expected <- c(min(input$start), max(input$end),
      min(input$start2), max(input$end2))
    messages <- character()
    result <- withCallingHandlers(
      merge_ggchord_links(input, max_gap = integer_gap),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    expect_length(messages, 0L)
    expect_equal(nrow(result), 1L)
    expect_equal(result$n_members, 2L)
    expect_equal(c(result$start, result$end, result$start2, result$end2), expected)
    expect_identical(data_report(result)$metadata$source_records$link_id, input$link_id)
    expect_equal(merge_ggchord_links(input, max_gap = integer_gap,
      max_identity_diff_pct = 0)$n_members, 2L)
    expect_equal(nrow(merge_ggchord_links(input, max_gap = 0L)), 2L)
  }
})
