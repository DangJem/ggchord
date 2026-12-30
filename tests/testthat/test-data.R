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
  expect_equal(read_fasta_lengths(files["fa"], seq_unit = "bp")$length, 8L)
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
