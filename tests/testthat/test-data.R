test_that("validation and cleaning preserve usable input", {
  seqs <- data.frame(seq_id = c("A", "B"), length = 1000)
  links <- data.frame(seq_id = "A", seq_id2 = "B",
    start = 100, end = 200, start2 = 400, end2 = 300)
  data <- ggchord_data(seqs, links = list(hsps = links))
  cleaned <- clean_ggchord_data(data, reversed_interval = "normalize")
  expect_true(validate_ggchord_data(cleaned)$valid)
  expect_equal(cleaned$links$hsps$strand2, as_ggchord_link(links)$strand2)
  expect_error(ggplot2::ggplot_build(ggchord(transform(seqs, length = "bad"),
    aes(seq_id = seq_id, length = length))), "length")
})

test_that("basic readers retain identifiers and coordinate conventions", {
  files <- setNames(vapply(c("fa", "tsv", "gff", "bed", "paf", "bedpe", "bedGraph"),
    function(ext) tempfile(fileext = paste0(".", ext)), character(1)),
    c("fa", "tsv", "gff", "bed", "paf", "bedpe", "bedGraph"))
  on.exit(unlink(files), add = TRUE)
  writeLines(c(">A", "ACgtACGT"), files["fa"])
  writeLines(paste("001", "NA", 98, 100, 0, 0, 1, 100, 1, 100,
    "1e-20", 200, sep = "\t"), files["tsv"])
  writeLines(c("##gff-version 3",
    "A\tsource\tCDS\t1\t8\t.\t+\t0\tID=cds1;product=test%20protein"), files["gff"])
  writeLines("A\t0\t1\tpoint\t0\t.", files["bed"])
  writeLines("A\t1000\t99\t200\t-\tB\t1000\t299\t400\t90\t101\t255", files["paf"])
  writeLines("browser\t0\t1\tB\t2\t4\tpair\t.\t+\t-", files["bedpe"])
  writeLines("track\t0\t1\t-0.5", files["bedGraph"])
  expect_equal(read_fasta_lengths(files["fa"])$length, 8L)
  hit <- read_blast(files["tsv"], format = "outfmt6")
  expect_equal(c(hit$seq_id, hit$seq_id2), c("001", "NA"))
  expect_equal(read_gff3(files["gff"])$label, "test protein")
  expect_equal(read_bed(files["bed"])$start, 1)
  expect_equal(read_paf(files["paf"])$start2, 300)
  expect_equal(read_bedpe(files["bedpe"])$start2, 3)
  expect_equal(read_bedgraph(files["bedGraph"])$value, -.5)
})

test_that("link utilities each retain a basic success path", {
  link <- data.frame(seq_id = "A", seq_id2 = "B", start = 100, end = 200,
    start2 = 300, end2 = 400, strand = "+", strand2 = "-", identity_pct = 95, alignment_length = 101)
  observations <- rbind(transform(link, identity_pct = 75), link, transform(link, identity_pct = 99))
  retained <- filter_ggchord_links(observations, min_identity_pct = 90)
  expect_equal(unlist(data_report(retained[2:1, ])$lineage$source_members), c(3L, 2L))
  expect_equal(nrow(deduplicate_ggchord_links(rbind(link, link))), 1L)
  blocks <- rbind(link, transform(link, start = 201, end = 301,
    start2 = 199, end2 = 299))
  merged <- merge_ggchord_links(merge_ggchord_links(blocks))
  expect_equal(c(merged$start, merged$end, merged$start2, merged$end2, merged$n_members),
    c(100, 301, 199, 400, 2))
  expect_true(merged$is_summary)
})

test_that("independent approximate protein copies survive shifted repeat matches", {
  reference <- strrep("YSREVCRQVW", 6L)
  first <- "YSREVCRQVWYSREVCRQVWYRREPCHQVWVAYSREVCRQVWYSREVCRQVWYSREVCRQVW"
  second <- "YSREVCRQVWYSYEVCRQVWYSREVCRQWWYSREVCRQVWYSRCRQVWYSREVCVQVW"
  codons <- c(Y = "TAT", S = "TCT", R = "CGT", E = "GAA", V = "GTT",
    C = "TGT", Q = "CAA", W = "TGG", P = "CCT", H = "CAT", A = "GCT")
  encode <- function(protein) paste0(codons[strsplit(protein, "", fixed = TRUE)[[1L]]],
    collapse = "")
  database <- data.frame(name = "repeat-protein", type = "CDS",
    reference_dna = encode(reference), reference_protein = reference,
    geneticCode = 1L, translated_any = TRUE)
  prefix <- paste0(encode(reference), strrep("TAA", 20L))
  target <- paste0(prefix, encode(first), encode(second))
  boundary <- nchar(prefix) + nchar(encode(first))
  expected <- paste(c(nchar(prefix) + 1L, boundary + 1L),
    c(boundary, nchar(target)), sep = ":")
  for (resolve in c("all", "best")) {
    hits <- find_common_features(c(A = target), database = database, mode = "protein",
      genetic_code = 1L, min_protein_identity = .88, min_protein_coverage = .94,
      resolve = resolve)
    approx <- hits[hits$match_method == "protein_approx", , drop = FALSE]
    expect_true(all(expected %in% paste(approx$start, approx$end, sep = ":")))
    if (resolve == "best") expect_equal(nrow(approx), 2L)
  }
})

test_that("arbitrary-origin continuous domains and undeclared domain_type conversions work", {
  seqs <- as_ggchord_seq(
    data.frame(seq_id = c("Neg", "Small"), start = c(-50, 0.025), end = c(50, 0.200)),
    domain_type = "point"
  )
  expect_equal(seqs$length, c(100, 0.175), tolerance = 1e-12)
  expect_error(
    as_ggchord_seq(data.frame(seq_id = "Neg", start = -50, end = 50, length = 90), domain_type = "point"),
    "disagrees with start/end"
  )
  expect_error(
    as_ggchord_seq(data.frame(seq_id = "C", start = 10, end = 100), domain_type = "cell"),
    "domain_type = 'point'"
  )

  # S01: undeclared domain_type defers domain-specific bounds to plotting while cut remains cell
  f_un <- as_ggchord_feature(data.frame(seq_id = "Neg", start = -10.5, end = 20.25))
  l_un <- as_ggchord_link(data.frame(seq_id = "Neg", seq_id2 = "Small", pos = -1.5, pos2 = 0.05), kind = "point")
  expect_null(f_un$domain_type)
  expect_equal(c(f_un$start, l_un$pos), c(-10.5, -1.5))
  expect_error(as_ggchord_feature(data.frame(seq_id = "C", pos = 10.5, cut_top = 10, cut_bottom = 11)))

  # Focus and C11 link operations preserve negative continuous coordinates
  ft <- data.frame(seq_id = "Neg", start = -30, end = 10, strand = "+")
  foc <- focus_ggchord_data(
    ggchord_data(seqs[1L, ], features = list(genes = ft)),
    data.frame(seq_id = "Neg", start = -20, end = 30, locus_id = "L1")
  )
  expect_equal(c(foc$sequences$length, foc$sequences$source_origin), c(50, -20))
  expect_equal(c(foc$features$genes$start, foc$features$genes$end, foc$features$genes$source_start), c(0, 30, -30))

  s2 <- as_ggchord_seq(data.frame(seq_id = c("P", "Q"), start = c(-50, -50), end = c(50, 50)), domain_type = "point")
  st <- seq(-45, 40, length.out = 150)
  lk <- data.frame(
    seq_id = "P", start = c(st, st[1:5]), end = c(st + 2, st[1:5] + 2),
    seq_id2 = "Q", start2 = c(st, st[1:5]), end2 = c(st + 2, st[1:5] + 2),
    strand = "+", strand2 = "+", domain_type = "point", domain_type2 = "point",
    identity_pct = 95
  )
  ded <- deduplicate_ggchord_links(lk, by = "overlap", min_reciprocal_overlap = 0.8)
  mrg <- merge_ggchord_links(lk[1:10, ], max_gap = 2)
  bun <- bundle_ggchord_links(lk[1:20, ], sequences = s2, bins = 10)
  expect_lt(nrow(ded), nrow(lk))
  expect_lt(min(mrg$start), 0)
  expect_lt(min(bun$start), 0)
})

test_that("label_unit preserves sub-micro values and unifies zero formatting", {
  v1 <- label_unit("bp")(c(0, 1e-7, 1e-9, 0.025, 1000))
  v2 <- label_unit("bp", prefix = "auto")(c(0, 1e-7, 500, 1500))
  v3 <- label_unit(c(kb = 1e3), accuracy = 0.1)(c(-10, -0.0, 0, 1250))
  expect_identical(c(v1[1L], v2[1L], v3[1L], v3[2L], v3[3L]), c("0", "0", "0.0", "0.0", "0.0"))
  expect_match(v1[2L], "1e-07")
  expect_match(v1[3L], "1e-09")
  expect_identical(v1[4L], "0.025 bp")
  # Homogeneous tiny range stays in consistent scientific notation; close ticks avoid duplicates
  v_tiny <- label_unit("bp")(c(0, 5e-7, 1e-6, 1.5e-6))
  expect_true(all(grepl("e-", v_tiny[-1L])))
  v_close <- label_unit("bp")(c(1, 1 + 1e-11, 1 + 2e-11))
  expect_identical(length(unique(v_close)), 3L)
})
