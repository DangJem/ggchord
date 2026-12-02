# From the repository root: Rscript --vanilla tools/long-term-audit/performance-20261202/data-and-source.R /tmp/ggchord-audit [baseline-ref]
# Timings are paired within this process. Baseline functions are read from Git.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
out <- args[1L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ref <- if (length(args) > 1L) args[2L] else "c3ccaf2b"
stopifnot(grepl("^[[:alnum:]_.-]+$", ref))
suppressPackageStartupMessages(pkgload::load_all(quiet = TRUE, helpers = FALSE, export_all = FALSE))
ns <- asNamespace("ggchord")
prior <- new.env(parent = ns)
for (file in c("R/data-import.R", "R/data-convert.R")) {
  source <- system2("git", c("show", paste0(ref, ":", file)), stdout = TRUE)
  stopifnot(is.null(attr(source, "status")))
  eval(parse(text = source, keep.source = FALSE), prior)
}

# Inspect every runtime R source, including files present only in this checkout.
group <- function(name) {
  rules <- c(data = "^(data-|data_doc|common-features|primers|restriction-sites|source-parser|loci|clean|validate|alignment-direction)",
    labels = "annotation|label|^position-|layout-perimeter", fusion = "^fusion|^magnify|^view-projection",
    geometry = "^(geom-|shape-|feature-|helpers-feature|link-|ribbon-|stat-)",
    layout = "^coord-|^layout|^panel-|facet-|collinear-|display-instances",
    style = "scales?|theme|guide|legend|^track-", rendering = "build|render|viewer|device")
  found <- names(rules)[vapply(rules, grepl, logical(1), x = name)]
  if (length(found)) found[1L] else "core"
}
inventory <- lapply(sort(list.files("R", "[.]R$", full.names = TRUE)), function(path) {
  expr <- parse(path, keep.source = TRUE)
  tokens <- utils::getParseData(expr)
  functions <- vapply(expr, function(x) {
    is.call(x) && length(x) == 3L && identical(x[[1L]], as.name("<-")) &&
      is.call(x[[3L]]) && identical(x[[3L]][[1L]], as.name("function"))
  }, logical(1))
  loop <- tokens$token %in% c("FOR", "WHILE", "REPEAT")
  calls <- tokens$text[tokens$token == "SYMBOL_FUNCTION_CALL"]
  data.frame(file = path, group = group(basename(path)), lines = length(readLines(path, warn = FALSE)),
    functions = sum(functions), loops = sum(loop),
    rbind_calls = sum(calls == "rbind"), string_parse_calls = sum(calls %in% c("parse", "deparse", "strsplit", "gregexpr")))
})
write.csv(do.call(rbind, inventory), file.path(out, "runtime-inventory.csv"), row.names = FALSE)

# Use a wide ordinary user table with non-syntactic metadata names.
wide <- data.frame(accver = "example", start = seq_len(2500L), end = seq_len(2500L))
for (i in seq_len(48L)) wide[[sprintf("value %02d", i)]] <- wide$start %% (i + 1L)
wide$annotation <- "demo"
row <- data.frame(accver = "A", start = 3L, end = 5L, strand = ".", label = "Marker",
  colour = "#952107", score = 0.1)
common <- rep(list(row), 600L)
varied <- rep(list(row[-1L], row[-2L], row[-3L], row[-4L]), 150L)
adapt <- function(env) env$as_ggchord_feature(wide, columns = c(label = "annotation"))
bind <- function(env, tables) env$ggchord_rbind_fill(tables)
work <- list(wide_adapter = adapt, same_schema = function(env) bind(env, common),
  mixed_schema = function(env) bind(env, varied))

# Check full objects, including names, types, list columns and source metadata.
for (task in work) stopifnot(identical(task(prior), task(ns)))
parts <- list(data.frame(i = 1L, category = factor("b"), when = as.Date("2026-01-01")),
  data.frame(extra = I(list(c("a", "b"))), category = 3L), data.frame(note = character()))
names(parts) <- c("x", "y", "z")
attr(parts[[1L]], "description") <- "source"
for (rows in list(parts, rev(parts), parts[1L], list(NULL, parts[[2L]]), list())) {
  stopifnot(identical(prior$ggchord_rbind_fill(rows, "category"), ns$ggchord_rbind_fill(rows, "category")))
}
extra <- structure(list(10L, 20L, I(list(letters[1:2])), 30L), class = "data.frame",
  names = c("seq_id", "start", "metadata_start", "start"), row.names = 1L)
stopifnot(identical(prior$ggchord_conversion_append(row, extra), ns$ggchord_conversion_append(row, extra)))

measure <- function(fun, n) {
  gc(FALSE)
  t <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) fun()
  (proc.time()[["elapsed"]] - t) * 1000 / n
}
timings <- list()
for (i in seq_len(7L)) for (version in if (i %% 2L) c("before", "after") else c("after", "before")) {
  env <- if (version == "before") prior else ns
  for (name in names(work)) {
    n <- if (name == "wide_adapter") 10L else 2L
    timings[[length(timings) + 1L]] <- data.frame(task = name, version = version, iteration = i,
      ms = measure(function() work[[name]](env), n))
  }
}
timings <- do.call(rbind, timings)
write.csv(timings, file.path(out, "data-paired.csv"), row.names = FALSE)
print(aggregate(ms ~ task + version, timings, median))

# Typical source files, using public entry points. Report current cost separately.
ref_table <- read_fasta_lengths(Sys.glob("examples/fasta/*.fna"), sequence_unit = "bp")
feat_table <- read_gff3(Sys.glob("examples/gff3/*.gff3"))
links <- read_blast(Sys.glob("examples/blastn/*.o7"))
marker <- data.frame(feature_id = "marker", name = "Marker", sequence = "AACCGG", type = "misc_feature")
workflows <- list(
  fasta_dictionary = function() read_fasta_lengths(Sys.glob("examples/fasta/*.fna"), sequence_unit = "bp"),
  gff3_import = function() read_gff3(Sys.glob("examples/gff3/*.gff3")),
  blast_import = function() read_blast(Sys.glob("examples/blastn/*.o7")),
  paf_import = function() read_paf("examples/format-inputs/emales-pair.paf"),
  aligned_fasta = function() read_aligned_fasta("examples/alignment/opuntia-aligned.fasta", alphabet = "DNA"),
  reference_adapter = function() as_ggchord_seq(ref_table),
  feature_adapter = function() as_ggchord_feature(feat_table),
  link_adapter = function() as_ggchord_link(links),
  collection = function() ggchord_data(ref_table, features = feat_table, links = links),
  validation = function() validate_ggchord_data(feat_table, role = "feature", sequences = ref_table),
  link_filter = function() filter_ggchord_links(links, min_pident = 90),
  feature_help_example = function() find_common_features(c(A = "TTAACCGGTT"), database = marker),
  cut_help_example = function() find_restriction_sites(c(A = "ACGGAATTCGTT"), enzymes = "EcoRI", circular = FALSE),
  primer_help_example = function() find_primer_bindings(c(A = "TTGCAAAAACG"), primers = c(test = "ACGTTGCA"),
    circular = TRUE, min_annealed_bases = 8))
observations <- lapply(names(workflows), function(name) {
  fun <- workflows[[name]]
  x <- fun()
  data.frame(task = name, rows = if (is.data.frame(x)) nrow(x) else NA_integer_,
    objects_bytes = as.numeric(object.size(x)), median_ms = median(replicate(5L, measure(fun, 3L))))
})
write.csv(do.call(rbind, observations), file.path(out, "data-workflows.csv"), row.names = FALSE)
