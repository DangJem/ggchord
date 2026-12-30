# Use the same expanded standalone code that the website displays.
# Keep its intermediate plots available to the homepage preview at a smaller size.
flagship_cases <- lapply(c("chord", "collinear", "radial", "sankey", "circular",
  "circular-rings", "dotplot", "grid", "fusion", "fusion-tracks"), function(view) {
  env <- new.env(parent = globalenv())
  example <- if (view == "circular") "map-duet" else paste0("case-", view)
  code <- system2("python3", c("-m", "tools.website.handbook", example), stdout = TRUE)
  if (!is.null(attr(code, "status"))) stop("Could not read flagship example: ", view)
  env$complete <- eval(parse(text = code), envir = env)
  env
})
names(flagship_cases) <- c("chord", "collinear", "radial", "sankey", "circular",
  "circular-rings", "dotplot", "grid", "fusion", "fusion-tracks")
