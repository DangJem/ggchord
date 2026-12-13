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
