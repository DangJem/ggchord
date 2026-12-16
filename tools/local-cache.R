# Developer tools only. Keep the defaults aligned with tools/local_paths.py.
ggchord_audit_dir <- function(..., repo = getwd()) {
  home <- path.expand("~")
  base <- switch(
    Sys.info()[["sysname"]],
    Darwin = file.path(home, "Library", "Caches"),
    Windows = Sys.getenv("LOCALAPPDATA", unset = file.path(home, "AppData", "Local")),
    Sys.getenv("XDG_CACHE_HOME", unset = file.path(home, ".cache"))
  )
  cache <- path.expand(Sys.getenv("GGCHORD_CACHE_DIR", unset = ""))
  if (!nzchar(cache)) {
    if (!nzchar(base)) base <- if (.Platform$OS.type == "windows")
      file.path(home, "AppData", "Local") else file.path(home, ".cache")
    cache <- file.path(base, "ggchord")
  }
  if (!grepl("^(/|[[:alpha:]]:[/\\\\]|\\\\\\\\)", cache))
    stop("GGCHORD_CACHE_DIR must be an absolute path")
  # Resolve any existing symlink ancestors before creating the destination.
  ancestor <- cache
  remainder <- character()
  while (!dir.exists(ancestor)) {
    remainder <- c(basename(ancestor), remainder)
    parent <- dirname(ancestor)
    if (identical(parent, ancestor)) stop("Cannot resolve ggchord cache parent: ", cache)
    ancestor <- parent
  }
  cache <- do.call(file.path, as.list(c(normalizePath(ancestor, winslash = "/"), remainder)))
  excluded <- normalizePath(c(repo, file.path(home, "Library", c("CloudStorage", "Mobile Documents"))),
                            winslash = "/", mustWork = FALSE)
  if (any(startsWith(paste0(cache, "/"), paste0(excluded, "/"))))
    stop("ggchord cache must be outside the checkout and cloud folders: ", cache)
  directory <- file.path(cache, "audits", ...)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  if (!dir.exists(directory)) stop("Cannot create ggchord audit directory: ", directory)
  normalizePath(directory, winslash = "/", mustWork = TRUE)
}
