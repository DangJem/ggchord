# The first endpoint is unsuffixed; the second uses the same role plus 2.
# q/s remain local algorithm selectors (never accepted as schema prefixes).
ggchord_endpoint_field <- function(side, field) {
  paste0(field, ifelse(side %in% c("s", "second"), "2", ""))
}

ggchord_require_columns <- function(data, columns, caller) {
  if (!is.data.frame(data)) ggchord_stop(caller, ": data must be a data.frame")
  if (anyNA(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data)))
    ggchord_stop(caller, ": column names must be nonempty and unique")
  missing <- setdiff(columns, names(data))
  if (length(missing)) ggchord_stop(caller, ": missing required column(s): ", paste(missing, collapse = ", "))
  invisible(data)
}
# Core science addresses travel in columns. Explicit identity mappings are
# harmless, but expressions cannot turn arbitrary input into observations.
ggchord_structural_fields <- unique(c("length", "row_id", "row_id2", "column", "column2",
  "cut_top", "cut_bottom", "seq_unit", "seq_unit2", "topology",
  "direction", "relative_strand",
  unlist(lapply(c("q", "s"), ggchord_endpoint_field,
    field = c("seq_id", "start", "end", "pos", "strand")), use.names = FALSE)))

ggchord_check_structural_mapping <- function(mapping, roles, data, caller) {
  fields <- intersect(intersect(names(mapping), roles), ggchord_structural_fields)
  for (field in fields) {
    expr <- rlang::get_expr(mapping[[field]])
    direct <- identical(expr, as.name(field)) ||
      identical(expr, call("$", as.name(".data"), as.name(field))) ||
      identical(expr, call("[[", as.name(".data"), field))
    if (!direct) ggchord_stop(caller, ": prepare ", field, " as a standard data column before plotting")
  }
  ggchord_require_columns(data, fields, caller)
  invisible(NULL)
}

# Combine tables with different columns, supplying typed missing values.
ggchord_rbind_fill <- function(xs, mixed_factor_fields = character()) {
  xs <- Filter(function(x) !is.null(x), xs)
  if (length(xs) == 0) return(NULL)
  if (length(xs) == 1) return(xs[[1]])
  fields <- lapply(xs, names)
  seen <- unlist(fields, use.names = FALSE)
  cols <- unique(seen)
  first_table <- rep(seq_along(xs), lengths(fields))[match(cols, seen)]
  sources <- xs
  xs <- Map(function(d, present) {
    plain <- identical(class(d), "data.frame") && length(attributes(d)) == 3L &&
      !anyNA(present) && all(nzchar(present)) && !anyDuplicated(present)
    if (plain && identical(present, cols)) return(d)
    miss <- setdiff(cols, present)
    fill <- lapply(miss, function(m) {
      column <- sources[[first_table[match(m, cols)]]][[m]]
      rep(column[NA_integer_], length.out = nrow(d))
    })
    names(fill) <- miss
    if (plain) {
      # Assemble the underlying columns once. Preserve explicit row names and
      # typed columns, including list, matrix, and date columns.
      columns <- as.list(d)
      columns[miss] <- fill
      return(structure(columns[cols], row.names = .row_names_info(d, 0L), class = "data.frame"))
    }
    # Allow subclasses to run their own assignment and selection methods.
    for (m in miss) d[[m]] <- fill[[m]]
    d[, cols, drop = FALSE]
  }, xs, fields)
  for (field in intersect(mixed_factor_fields, cols)) {
    values <- lapply(xs, `[[`, field)
    if (any(vapply(values, is.factor, logical(1))) && any(vapply(values, is.numeric, logical(1)))) {
      for (i in seq_along(xs)) xs[[i]][[field]] <- as.character(values[[i]])
    }
  }
  # Panel and layer IDs can also be formal arguments of rbind.data.frame.
  # Keep ordinary row-name prefixes, but never pass an ID as a control.
  if (!is.null(names(xs))) {
    controls <- names(formals(base::rbind.data.frame))
    names(xs)[names(xs) %in% controls] <- ""
  }
  do.call(rbind, xs)
}
