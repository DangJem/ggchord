# Compare the shared website signatures and parameter defaults with native Rd.
# Parse expressions without evaluating defaults or loading the package.
structure_file <- "website/reference-manual/structure.json"
topics <- jsonlite::fromJSON(structure_file, simplifyVector = FALSE)$topics
topics <- Filter(function(topic) !isTRUE(topic$native), topics)

rd_usage <- list()
for (file in list.files("man", "\\.Rd$", full.names = TRUE)) {
  rd <- tools::parse_Rd(file)
  tags <- vapply(rd, attr, "", which = "Rd_tag")
  aliases <- vapply(rd[tags == "\\alias"], function(x) trimws(paste(unlist(x), collapse = "")), "")
  aliases <- intersect(aliases, names(topics))
  if (!length(aliases)) next
  for (section in rd[tags == "\\usage"]) {
    # Comments and R code can appear side by side in a usage section.
    code <- Filter(function(x) identical(attr(x, "Rd_tag"), "RCODE"), section)
    entries <- parse(text = paste(unlist(code), collapse = ""), keep.source = FALSE)
    for (entry in entries) {
      if (!is.call(entry) || !is.symbol(entry[[1L]])) next
      name <- as.character(entry[[1L]])
      if (name %in% aliases) rd_usage[[name]] <- c(rd_usage[[name]], list(entry))
    }
  }
}

expression_text <- function(expr) paste(deparse(expr, width.cutoff = 500L), collapse = "\n")

usage_defaults <- function(call) {
  args <- as.list(call)[-1L]
  keys <- names(args)
  if (is.null(keys)) keys <- rep("", length(args))
  defaults <- character(length(args))
  for (i in seq_along(args)) {
    if (keys[i] == "") keys[i] <- as.character(args[[i]])
    else defaults[i] <- expression_text(args[[i]])
  }
  setNames(defaults, keys)
}

problems <- character()
for (name in names(topics)) {
  topic <- topics[[name]]
  native <- rd_usage[[name]]
  if (length(native) != 1L) {
    problems <- c(problems, paste0(name, ": expected exactly one Rd usage signature"))
    next
  }
  website <- parse(text = topic$usage, keep.source = FALSE)
  if (length(website) != 1L || !is.call(website[[1L]]) ||
      !identical(website[[1L]][[1L]], as.name(name))) {
    problems <- c(problems, paste0(name, ": expected one website usage signature"))
    next
  }
  expected <- usage_defaults(native[[1L]])
  shown <- usage_defaults(website[[1L]])
  if (!identical(names(shown), names(expected))) {
    problems <- c(problems, paste0(name, ": usage parameters differ from Rd (expected ",
      paste(names(expected), collapse = ", "), ")"))
  }
  arguments <- as.character(unlist(topic$arguments, use.names = FALSE))
  if (!identical(sort(arguments), sort(as.character(names(expected))))) {
    problems <- c(problems, paste0(name, ": argument table parameters differ from Rd"))
  }
  for (parameter in intersect(names(shown), names(expected))) {
    if (!identical(shown[[parameter]], expected[[parameter]])) {
      problems <- c(problems, paste0(name, ": usage default for ", parameter, " differs from Rd"))
    }
  }
  for (parameter in names(expected)) {
    recorded <- topic$defaults[[parameter]]
    if (!is.null(recorded) && nzchar(recorded)) {
      parsed <- parse(text = recorded, keep.source = FALSE)
      if (length(parsed) == 1L) recorded <- expression_text(parsed[[1L]])
    }
    if (!identical(recorded, expected[[parameter]])) {
      problems <- c(problems, paste0(name, ": argument table default for ", parameter, " differs from Rd"))
    }
  }
}
if (length(problems)) stop(paste(problems, collapse = "\n"), call. = FALSE)
