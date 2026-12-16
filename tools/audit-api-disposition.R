#!/usr/bin/env Rscript
# From the checkout root: python3 tools/local_paths.py -- Rscript --vanilla tools/audit-api-disposition.R
# Developer evidence only; leaves tests, reference docs and the package untouched.
# Source locations, references, syntax and Rd are evidence, not observed execution.
suppressPackageStartupMessages(library(ggplot2))
stopifnot(file.exists("R/ggchord.R"))
source("tools/local-cache.R", local = TRUE)
out <- ggchord_audit_dir("v3-review", "api-disposition")
src <- list.files("R", "\\.R$", full.names = TRUE)
rd <- list.files("man", "\\.Rd$", full.names = TRUE)
examples <- list.files(c("website/examples", "tests", "inst/examples", "tools"),
                       "\\.R$", full.names = TRUE, recursive = TRUE)
inputs <- c(src, rd, "NAMESPACE", "R/sysdata.rda", "DESCRIPTION", examples)
before <- tools::md5sum(inputs)
options(device = function(...) grDevices::pdf(file = NULL))
pkgload::load_all(".", helpers = FALSE, export_all = FALSE, quiet = TRUE)
ns <- asNamespace("ggchord")
public <- getNamespaceExports(ns)
obj <- mget(ls(ns, all.names = TRUE), ns, inherits = FALSE)
fn <- Filter(is.function, obj)
s3 <- getNamespaceInfo(ns, "S3methods")[, 3]
collapse <- function(x) paste(sort(unique(x[nzchar(x)])), collapse = " | ")
code <- function(x) paste(deparse(x, width.cutoff = 100L), collapse = " ")
index <- function(x) split(rep(names(x), lengths(x)), unlist(x, use.names = FALSE))
save_rows <- function(x, name) {
  if (is.list(x) && !is.data.frame(x)) x <- as.data.frame(do.call(rbind, x))
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t", row.names = FALSE,
              na = "", qmethod = "double", fileEncoding = "UTF-8")
  message(name, ": ", nrow(x))
}
# Reverse index of lexical references; do not count a string match as a call.
refs <- lapply(fn, codetools::findGlobals)
slots <- list()
for (k in names(Filter(function(z) inherits(z, "ggproto"), obj))) {
  fields <- Filter(is.function, as.list.environment(obj[[k]], all.names = TRUE))
  for (field in names(fields)) {
    key <- paste(k, field, sep = "$")
    refs[[key]] <- codetools::findGlobals(fields[[field]])
    slots[[key]] <- fields[[field]]
  }
}
back <- index(refs)
tokens <- lapply(setNames(examples, examples), function(path) {
  x <- readLines(path, warn = FALSE)
  unique(unlist(regmatches(x, gregexpr("[a-zA-Z.][a-zA-Z0-9._]*", x))))
})
used <- index(tokens)
doc <- list()
flat <- function(x) trimws(gsub("[[:space:]]+", " ", paste(unlist(x), collapse = "")))
for (file in rd) {
  z <- tools::parse_Rd(file)
  gettag <- function(tag) Filter(function(x) identical(attr(x, "Rd_tag"), tag), z)
  args <- list()
  for (block in gettag("\\arguments")) for (item in block)
    if (identical(attr(item, "Rd_tag"), "\\item"))
      for (p in trimws(strsplit(flat(item[[1]]), ",")[[1]])) args[[p]] <- flat(item[[2]])
  for (alias in gettag("\\alias"))
    doc[[flat(alias)]] <- list(path = file, title = flat(gettag("\\title")),
      value = flat(gettag("\\value")), params = args, example = length(gettag("\\examples")) > 0L)
}
# One identity per FUNCTION token, including both branches of layout_strategy,
# callbacks sharing their owner's name, defaults and anonymous match.call signatures.
ast <- new.env(parent = emptyenv())
walk <- function(x, owner = "", label = "", parent = "", top = TRUE) {
  if (!is.call(x)) return(NULL)
  h <- code(x[[1]])
  if (h == "function") {
    sr <- as.integer(x[[4]])
    id <- paste(path, sr[1], sr[5], sep = ":")
    stopifnot(!exists(id, ast, inherits = FALSE))
    name <- if (nzchar(label)) label else "<anonymous>"
    ast[[id]] <- list(name = name, owner = owner, parent = parent, top = top,
                      args = as.list(x[[2]]), body = x[[3]], path = path)
    for (i in seq_along(x[[2]])) walk(x[[2]][[i]], owner, "", id, FALSE)
    walk(x[[3]], owner, "", id, FALSE)
  } else if (h %in% c("<-", "=", "<<-")) {
    lhs <- code(x[[2]])
    walk(x[[2]], owner, "", parent, FALSE)
    walk(x[[3]], if (top) lhs else owner, lhs, parent, top)
  } else for (i in seq_along(x)) {
    tag <- if (is.null(names(x))) "" else names(x)[i]
    walk(x[[i]], owner, tag, parent, FALSE)
  }
}
for (path in src) {
  parsed <- parse(path, keep.source = TRUE)
  for (x in parsed) walk(x)
  pd <- getParseData(parsed)
  loc <- pd[pd$token == "FUNCTION", ]
  if (nrow(loc)) stopifnot(all(paste(path, loc$line1, loc$col1, sep = ":") %in% ls(ast)))
}
ids <- ls(ast)
direct <- Filter(function(x) x$top, as.list(ast))
bindings <- setNames(names(direct), vapply(direct, function(x) x$name, ""))
# Role overrides inspected against registrations and tool call sites, not inferred
# from naming conventions. An unresolved row is a hold, not a deletion proposal.
special <- c(.onLoad = "namespace loader", ggchord_add = "S7: GGChordPlot +",
  ggchord_fusion_link_spec = "S7: GGChordFusion +",
  ggchord_magnify_register = "S7: GGChordFusion +",
  ggchord_ribbon_key = "GeomRibbonFlow$draw_key",
  ggchord_feature_preset_rd = "roxygen @eval", ggchord_parse_rebase = "data generation",
  ggchord_label_box_conflicts = "release audit", ggchord_label_quality = "long-term audit",
  scale_seq_ring_manual = "historical tool reference only")
wrapper <- c("geom_gene", "geom_primer", "geom_site", "geom_restriction_site",
  "geom_seq_arrow", "geom_residue_text", "geom_residue_tile", "geom_gene_label",
  "geom_primer_label", "geom_site_label", "geom_track_point", "geom_track_path",
  "geom_track_line", "geom_track_step", "geom_track_tile", "geom_track_interval",
  "geom_track_bar", "geom_track_col", "geom_track_area", "stat_link_density",
  "stat_link_bundle", "stat_coverage", "scale_fill_plasmid", "scale_fill_ggchord")

# Reviewed terminal consumers after list(...), aliasing and do.call. Direct
# forwards are derived from each body below. Never force an input or evaluate
# an arbitrary default. The receiver of a user-supplied Stat is late-bound.
routes <- c(
  ggchord = "reject nonempty dots",
  ggchord_annotation_key = "list of key components -> local serialization",
  read_blast_single = "row/column options + utils::read.table (nonempty data)",
  ggchord_data_validation_result = "validation result fields",
  geom_feature = "ggchord_annotation_layer -> feature/site layer -> geom/stat",
  geom_site = "ggchord_annotation_layer -> ggchord_site_layer -> geom/stat",
  geom_gene = "ggchord_annotation_layer -> ggchord_feature_layer -> geom/stat",
  geom_primer = "ggchord_annotation_layer -> ggchord_feature_layer -> geom/stat",
  geom_seq_region = "ggchord_annotation_layer -> ggchord_feature_layer -> geom/stat",
  geom_restriction_site = "ggchord_annotation_layer -> ggchord_site_layer -> geom/stat",
  geom_feature_label = "leader settings + GeomDomainLabel / source Stat",
  geom_seq_label = "leader settings + GeomDomainLabel / source Stat",
  geom_site_label = "leader settings + GeomDomainLabel / source Stat",
  geom_link_line = "route controls + GeomChordLinkLine / source Stat",
  geom_link_ribbon = "tip controls + ggchord_ribbon_stat -> geom / source Stat",
  geom_grid = "ggchord_letter_layer (alignment) -> GeomResidue",
  geom_residue_tile = "reject overflow; geom_residue -> ggchord_letter_layer -> GeomResidue",
  geom_residue = "ggchord_letter_layer (backbone) -> GeomResidue",
  geom_dotplot_segment = "ggchord_dotplot_layer (segment) -> GeomAlignmentSegment",
  geom_dotplot_point = "ggchord_dotplot_layer (point) -> ggplot2::GeomPoint",
  geom_seq = "ggchord_check_geom_params -> GeomChordSeq",
  geom_seq_break = "ggchord_check_geom_params -> ggplot2::GeomPath",
  ggchord_seq_scale_layer = "colour alias -> GeomChordAxis",
  add_track = "nonempty list of track layers -> track group",
  geom_logo = "fill override + layer params",
  ggchord_measurement_device = "device selection -> pdf/cairo_pdf/png/svglite",
  compute_collinear_layout = "local layout input p",
  scale_link_colour_gradientn = "do.call -> scale_colour_gradientn",
  scale_colour_link_pident = "modifyList -> ggplot2::scale_colour_gradientn",
  fusion_magnify_auto = "named magnify decoration settings",
  fusion_magnify_manual = "named magnify decoration settings",
  ggchord_position = "Position settings",
  scale_fill_residue = "ggchord_scale_residue -> ggplot2::scale_fill_manual",
  scale_colour_residue = "ggchord_scale_residue -> ggplot2::scale_colour_manual",
  geom_track = "bounds/baseline/measure/closed/outline -> selected geom/stat",
  ggchord_stop = "as.character -> message -> error",
  aes = "ggplot2::aes mapping capture")
# Record the nearest syntactic use(s) of each formal. A closure's free variables
# can be captured by nested functions, so absent direct use never implies dead.
analyse <- function(f) {
  args <- names(f$args)
  uses <- calls <- errors <- dots <- character()
  visit <- function(x, h = "<value>", depth = 0L) {
    if (is.symbol(x)) {
      k <- as.character(x)
      if (k %in% args) {
        uses <<- c(uses, setNames(if (depth) paste0("nested:", h) else h, k))
        if (k == "..." && !depth) dots <<- c(dots, h)
      }
    } else if (is.call(x)) {
      op <- code(x[[1]])
      if (op == "function") {
        visit(x[[3]], depth = depth + 1L)
        return(NULL)
      }
      if (!depth) {
        calls <<- c(calls, op)
        if (grepl("stop|abort|warn|check_|require_", op))
          errors <<- c(errors, substr(code(x), 1, 240))
      }
      for (j in seq_along(x)) {
        if (op %in% c("$", "@", "::", ":::") && j == 3L) next
        if (j == 1L && is.symbol(x[[1]]) && !op %in% args) next
        visit(x[[j]], if (j == 1L) "<callable>" else op, depth)
      }
    }
  }
  for (i in seq_along(f$args)) visit(f$args[[i]], paste0("default:", args[i]))
  visit(f$body)
  list(uses = split(unname(uses), names(uses)), calls = unique(calls),
       errors = collapse(errors), dots = unique(dots))
}
info <- lapply(as.list(ast), analyse)
chain <- function(id, seen = character()) {
  if (id %in% seen) return("recursive: unresolved")
  f <- ast[[id]]
  n <- f$name
  if (f$top && n %in% names(routes)) return(routes[[n]])
  if (!f$top && f$owner %in% c("ggchord_check_argument_names", "geom_link_ribbon"))
    return("match.call signature only; collects names")
  if (!f$top && f$owner == "ggchord_logo_paths") return("c -> matrix of outline vertices")
  if (!length(info[[id]]$dots)) {
    if (n %in% s3) return("generic signature: no explicit forwarding")
    if (n == "draw_panel") return("nullGrob placeholder: ignored")
    return("unresolved: no direct receiver")
  }
  collapse(vapply(info[[id]]$dots, function(to) {
    if (to %in% names(bindings)) {
      dest <- bindings[[to]]
      if ("..." %in% names(ast[[dest]]$args))
        return(paste(to, "->", chain(dest, c(seen, id))))
      return(paste(to, "-> named formals"))
    }
    if (to == "list") return("unresolved: captured list")
    if (grepl("$", to, fixed = TRUE)) return(paste("late-bound", to))
    target <- get0(to, envir = ns, inherits = TRUE, mode = "function")
    if (is.function(target)) return(paste(environmentName(environment(target)), to, sep = "::"))
    if (grepl("::", to, fixed = TRUE)) return(to)
    paste("unresolved:", to)
  }, ""))
}

# Non-literal bindings (aliases, re-export, generated constructors, ggproto
# slots) have independent runtime signatures; keep them out of source counts.
extra <- c(fn[setdiff(names(fn), names(bindings))], list(aes = getExportedValue("ggchord", "aes")), slots)
stopifnot(setequal(intersect(names(bindings), public), setdiff(public, "aes")),
          identical(extra$aes, ggplot2::aes))
aliases <- lapply(extra, function(fun) names(Filter(function(f) identical(f, fun),
                                                      fn[intersect(names(bindings), names(fn))])))
previous <- file.path(dirname(out), "code-baseline", "functions.tsv")
if (!file.exists(previous)) previous <- ".cache/v3-review/code-baseline/functions.tsv"
old <- if (file.exists(previous)) read.delim(previous, na.strings = character()) else NULL
entries <- params <- list()
for (id in c(ids, paste0("runtime:", names(extra)))) {
  live <- startsWith(id, "runtime:")
  if (live) {
    n <- substring(id, 9)
    fun <- extra[[n]]
    f <- list(name = n, owner = n, args = as.list(formals(fun)), body = body(fun),
              path = "loaded namespace", parent = "", top = TRUE)
    a <- analyse(f)
    alias <- aliases[[n]]
  } else {
    f <- ast[[id]]
    n <- f$name
    a <- info[[id]]
    alias <- NULL
  }
  callers <- if (f$top) setdiff(back[[n]], n) else c(f$parent, f$owner)
  kind <- if (!f$top) "local/method" else if (n %in% public) "public" else if (n %in% s3)
    "registered S3" else if (startsWith(n, "S7::method(")) "registered S7" else if (n %in% names(slots)) "ggproto slot" else if (length(alias))
      "alias" else if (live) "generated/operator" else if (n %in% names(special))
        special[[n]] else if (length(callers)) "namespace reference" else "hold: unproven consumer"
  action <- if (kind == "public" && n %in% wrapper) "thin wrapper" else
    if (kind == "alias") "alias" else if (startsWith(kind, "hold")) "hold" else "retain"
  d <- if (f$top) doc[[n]] else NULL
  if (kind == "public") stopifnot(!is.null(d), identical(names(formals(getExportedValue("ggchord", n))), names(f$args)))
  b <- f$body
  tail <- if (is.call(b) && identical(b[[1]], quote(`{`))) b[[length(b)]] else b
  hash <- digest::digest(c(code(as.pairlist(f$args)), code(b)), algo = "sha256")
  prior <- if (f$top && !live) old$implementation_sha256[old$symbol == n] else NULL
  change <- if (is.null(old) || live || !f$top) "not compared" else if (hash %in% prior)
    "same signature/body" else if (!length(prior) || length(prior) > 1L)
      "no unique prior binding" else "signature/body differs"
  dots <- if (!"..." %in% names(f$args)) "" else if (!live) chain(id) else
    if (n == "aes") routes[[n]] else if (length(alias)) chain(bindings[[alias[1]]]) else
      paste("runtime:", collapse(a$dots))
  entries[[id]] <- c(id = id, name = n, owner = f$owner, kind = kind, decision = action,
    rationale = if (action == "hold") "no positive consumer; deletion unsafe" else
      if (action == "thin wrapper") "preset forwards to shared implementation" else
        if (length(alias)) collapse(alias) else if (kind == "public") flat(d$title) else
          paste(kind, f$path, f$owner), sha256 = hash, prior = change,
    formal_count = length(f$args), callers = collapse(callers), dependencies = collapse(a$calls),
    validation_syntax = a$errors, terminal_expression = substr(code(tail), 1L, 400L),
    rd = flat(d$path), value = flat(d$value), rd_examples = flat(d$example),
    consumer_text_only = collapse(used[[f$owner]]), dots = dots,
    route_basis = if (!nzchar(dots)) "" else if (n %in% names(routes) ||
      f$owner %in% c("ggchord_check_argument_names", "geom_link_ribbon", "ggchord_logo_paths"))
        "reviewed consumer rule" else "static chain/signature; may end at reviewed rule")
  for (j in seq_along(f$args)) {
    p <- names(f$args)[j]
    text <- flat(d$params[[p]])
    use <- collapse(a$uses[[p]])
    if (id == "runtime:aes" && !nzchar(use)) use <- "ggplot2::aes NSE capture"
    default <- code(f$args[[j]])
    params[[paste(id, j)]] <- c(id = id, name = n, ordinal = j, parameter = p,
      default = if (nzchar(default)) default else if (p == "...") "<variadic>" else "<no default>",
      description = text, uses_syntax = use, receiver = if (p == "...") dots else "",
      decision = if (action == "hold" || (!nzchar(use) && p != "...")) "hold" else action,
      reason = if (p == "...") dots else if (nzchar(use)) paste("source reference:", use) else
        "no direct syntax: check generic, closure or metaprogramming before removal")
  }
}
stopifnot(identical(before, tools::md5sum(inputs)))
save_rows(entries, "bindings")
save_rows(Filter(function(z) z["kind"] == "public", entries), "public")
save_rows(Filter(function(z) entries[[z[["id"]]]]["kind"] == "public", params), "public-parameters")
save_rows(params, "parameters")
save_rows(Filter(function(z) z["parameter"] == "...", params), "ellipsis")
save_rows(Filter(function(z) z["kind"] == "hold: unproven consumer", entries), "hold")
save_rows(data.frame(path = names(before), md5 = unname(before)), "inputs")
writeLines(c(date(), system("git rev-parse HEAD", intern = TRUE), R.version.string,
  paste("ggplot2", packageVersion("ggplot2")), paste("literal functions", length(ids)),
  paste("literal formals", sum(lengths(lapply(as.list(ast), "[[", "args")))),
  paste("literal ellipses", sum(vapply(as.list(ast), function(x) "..." %in% names(x$args), logical(1)))),
  paste("runtime supplements", length(extra)), paste("exports", length(public)),
  "All dispositions are conservative review suggestions, not runtime coverage.",
  "Text hits include comments/legacy scripts. Uses include nested and quoted expressions.",
  "Public units and bounds: consult description and validation_syntax; not inferred for undocumented internals.",
  "prior compares unique top-level bindings with the optional v3-review/code-baseline/functions.tsv."),
  file.path(out, "scope.txt"))
