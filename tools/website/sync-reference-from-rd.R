#!/usr/bin/env Rscript
# Derive non-native usage signatures and parameter defaults in
# website/reference-manual/structure.json directly from native man/*.Rd files.
# Run from the repository root.

structure_file <- "website/reference-manual/structure.json"
structure <- jsonlite::fromJSON(structure_file, simplifyVector = FALSE)

rd_usage <- list()
for (file in list.files("man", "\\.Rd$", full.names = TRUE)) {
  rd <- tools::parse_Rd(file)
  tags <- vapply(rd, attr, "", which = "Rd_tag")
  aliases <- vapply(rd[tags == "\\alias"], function(x) trimws(paste(unlist(x), collapse = "")), "")
  for (section in rd[tags == "\\usage"]) {
    code <- Filter(function(x) identical(attr(x, "Rd_tag"), "RCODE"), section)
    entries <- parse(text = paste(unlist(code), collapse = ""), keep.source = FALSE)
    for (entry in entries) {
      if (!is.call(entry) || !is.symbol(entry[[1L]])) next
      name <- as.character(entry[[1L]])
      if (name %in% aliases) rd_usage[[name]] <- entry
    }
  }
}

expr_txt <- function(expr) paste(deparse(expr, width.cutoff = 500L), collapse = "\n")

usage_defaults <- function(call) {
  args <- as.list(call)[-1L]
  keys <- names(args)
  if (is.null(keys)) keys <- rep("", length(args))
  out <- stats::setNames(list(), character())
  for (i in seq_along(args)) {
    if (keys[i] == "") out[[as.character(args[[i]])]] <- ""
    else out[[keys[i]]] <- expr_txt(args[[i]])
  }
  out
}

format_usage <- function(call) {
  nm <- as.character(call[[1L]])
  defs <- usage_defaults(call)
  if (!length(defs)) return(paste0(nm, "()"))
  parts <- vapply(names(defs), function(k) {
    if (!nzchar(defs[[k]])) k else paste0(k, " = ", defs[[k]])
  }, character(1))
  one_line <- paste0(nm, "(", paste(parts, collapse = ", "), ")")
  if (nchar(one_line) <= 78L) return(one_line)
  paste0(nm, "(\n  ", paste(parts, collapse = ",\n  "), "\n)")
}

updated <- 0L
for (name in names(structure$topics)) {
  topic <- structure$topics[[name]]
  if (isTRUE(topic$native)) next
  call <- rd_usage[[name]]
  if (is.null(call)) stop("No Rd usage signature found for ", name, call. = FALSE)
  new_usage <- format_usage(call)
  new_defaults <- usage_defaults(call)
  if (!identical(topic$usage, new_usage) || !identical(topic$defaults, new_defaults)) {
    structure$topics[[name]]$usage <- new_usage
    structure$topics[[name]]$defaults <- new_defaults
    updated <- updated + 1L
  }
}

jsonlite::write_json(structure, structure_file, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("Synced %d topic signatures/defaults from man/*.Rd into %s\n", updated, structure_file))
