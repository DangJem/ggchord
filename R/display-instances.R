# A source entity can own several display rows. The legacy engines consume
# unique private keys, while public data and scales retain biological IDs.
ggchord_instance_param <- function(value, instances) {
  if (is.null(value) || is.unit(value)) return(value)
  scoped <- is.list(value) && length(names(value)) &&
    all(names(value) %in% c("source", "instance"))
  if (scoped) {
    for (scope in names(value)) {
      if (length(value[[scope]])) ggchord_position_keys(value[[scope]], paste(scope, "parameter"))
    }
  }
  parent <- attr(instances, "magnify_reference")
  if (!is.null(parent)) {
    if (scoped) {
      at <- match(instances$source_instance_id, names(value$instance))
      selected <- !is.na(at)
      local <- if (any(selected)) setNames(value$instance[at[selected]],
        instances$instance_id[selected])
      value <- list(source = value$source[intersect(names(value$source), instances$seq_id)],
        instance = local)
    } else if (length(names(value)) && any(names(value) %in%
        c(parent$instance_id, parent$seq_id))) {
      at <- match(instances$source_instance_id, names(value))
      remaining <- is.na(at)
      at[remaining] <- match(instances$seq_id[remaining], names(value))
      value <- value[at[!is.na(at)]]
      names(value) <- instances$instance_id[!is.na(at)]
    } else if (is.null(names(value)) && length(value) > 1L && length(value) == nrow(parent)) {
      value <- value[match(instances$source_instance_id, parent$instance_id)]
      names(value) <- instances$instance_id
    }
  }
  if (scoped) {
    source <- value$source
    local <- value$instance
    if (anyDuplicated(names(source)) || anyDuplicated(names(local)) ||
        any(!names(source) %in% instances$seq_id) ||
        any(!names(local) %in% instances$instance_id))
      ggchord_stop("Unknown or repeated source/instance parameter keys")
    out <- lapply(seq_len(nrow(instances)), function(i) {
      id <- instances$instance_id[i]
      seq_id <- instances$seq_id[i]
      if (id %in% names(local)) local[[id]] else if (seq_id %in% names(source)) source[[seq_id]]
    })
    names(out) <- instances$key
    out <- Filter(Negate(is.null), out)
    if (all(lengths(out) == 1L) && all(vapply(out, function(x) is.null(names(x)), logical(1))))
      return(unlist(out, use.names = TRUE))
    return(out)
  }
  if (is.null(names(value))) return(value)
  keys <- unique(c(instances$seq_id, instances$instance_id))
  if (!all(names(value) %in% keys)) return(value)
  out <- list()
  for (i in seq_len(nrow(instances))) {
    available <- c(instances$instance_id[i], instances$seq_id[i])
    key <- available[available %in% names(value)][1L]
    if (!is.na(key)) out[[instances$key[i]]] <- value[[key]]
  }
  if (is.list(value)) out else unlist(out, use.names = TRUE)
}

# A display window is applied after the feature input transform. Source
# cropping deliberately discards derived render runs, but this final routing
# step will not repeat the transform. Clip the prepared runs independently
# from the source segments; never replace disjoint pieces by their envelope.
ggchord_window_feature_parts <- function(source, lo, hi, circular_length, continuous = FALSE) {
  caller <- "layout_sequences(windows)"
  shift <- if (continuous) 0 else 1
  row <- ggchord_focus_feature_parts(source, lo, hi, origin = shift, caller = caller,
    continuous = continuous)
  if (is.null(row) || !NROW(source$segments[[1L]])) return(row)
  runs <- source$.feature_runs[[1L]]
  if (!NROW(runs)) return(row)
  strand <- (source$.feature_biological_strand %||% source$strand)[1L]
  if (length(circular_length) == 1L && is.finite(circular_length)) {
    row$.window_complete_circle <- lo == shift && hi == circular_length
    pieces <- source$segments[[1L]]
    if (nrow(runs) > 1L && (isTRUE(source$cross_origin[1L]) ||
        isTRUE(source$crosses_origin[1L]) || ggchord_segments_cross_seam(pieces, circular_length, continuous)))
      runs <- ggchord_join_circular_feature_runs(runs, circular_length, strand, pieces, join = FALSE,
        continuous = continuous)
  }
  # A previous focus may already have removed a biological end. Carry
  # that state to the outer piece before applying the next display window.
  if (isTRUE(source$.truncated_left))
    runs$.truncated_left <- (runs$.truncated_left %||% FALSE) | runs$start == min(runs$start)
  if (isTRUE(source$.truncated_right))
    runs$.truncated_right <- (runs$.truncated_right %||% FALSE) | runs$end == max(runs$end)
  runs <- ggchord_focus_nested_intervals(runs, lo, hi, shift, caller, point_column = "boundaries",
    continuous = continuous)
  if (!NROW(runs)) return(NULL)
  clipped <- if (identical(strand, "-")) runs$.truncated_left else runs$.truncated_right
  runs$draw_head[clipped] <- FALSE
  runs$draw_start_head[runs$.truncated_left] <- FALSE
  row$.truncated_left <- isTRUE(source$.truncated_left) || any(runs$.truncated_left)
  row$.truncated_right <- isTRUE(source$.truncated_right) || any(runs$.truncated_right)
  row$.feature_runs <- I(list(runs))
  row
}

ggchord_instance_expand <- function(input, instances, reference = FALSE, location = NULL,
                                      check_window = TRUE, label_boundary = NULL,
                                      circular_lengths = NULL, feature = FALSE,
                                      continuous = FALSE) {
  if (is.null(input)) return(list(data = NULL, rows = integer()))
  inst_cont <- if ("domain_type" %in% names(instances)) {
    ggchord_is_point_domain(instances$domain_type)
  } else rep(isTRUE(continuous), nrow(instances))
  ggchord_require_columns(input, "seq_id", "display instances")
  point <- isTRUE(location %in% c("site", "cut"))
  if (point && !is.null(input$.site_edge)) label_boundary <- input$.site_edge
  interval <- !point && all(c("start", "end") %in% names(input))
  rows <- integer(); targets <- integer()
  for (i in seq_len(nrow(input))) {
    at <- which(instances$seq_id == as.character(input$seq_id[i]))
    selected <- input$instance_id[i] %||% input$display_instance_id[i]
    if (!is.null(selected) && !is.na(selected)) {
      parent <- instances$source_instance_id %||% instances$instance_id
      at <- at[instances$instance_id[at] == selected | parent[at] == selected]
      if (!length(at) && is.null(instances$source_instance_id))
        ggchord_stop("No display instance matches input row ", i)
    }
    if (check_window && "window_start" %in% names(instances)) {
      low <- if (!is.null(label_boundary)) label_boundary[i] else if (interval) input$start[i]
        else input$pos[i] %||% input$x[i]
      high <- if (interval) input$end[i] else low
      if (!is.null(input$.member_first)) {
        visible <- function(edge) !is.na(edge) & edge >= instances$window_start[at] - ifelse(inst_cont[at], 0, 1) &
          edge <= instances$window_end[at]
        has_member <- !is.na(input$.member_first[i]) || !is.na(input$.member_second[i])
        if (has_member) {
          at <- at[visible(input$.member_first[i]) | visible(input$.member_second[i])]
        } else if (!is.null(input$.cut_fallback_pos)) {
          at <- at[visible(input$.cut_fallback_pos[i])]
        } else {
          at <- integer()
        }
      } else if (!is.null(low)) at <- at[is.finite(low) & is.finite(high) &
        high >= instances$window_start[at] - ifelse(inst_cont[at], 0, as.integer(!is.null(label_boundary))) &
        low <= instances$window_end[at]]
    }
    rows <- c(rows, rep(i, length(at))); targets <- c(targets, at)
  }
  out <- input[rows, , drop = FALSE]
  out$seq_id <- instances$key[targets]
  out$display_instance_id <- instances$instance_id[targets]
  if ("window_start" %in% names(instances)) {
    from <- instances$window_start[targets]
    to <- instances$window_end[targets]
    row_cont <- inst_cont[targets]
    origin_shift <- ifelse(row_cont, 0, 1)
    for (key in intersect(c(".site_edge", ".edge_start", ".edge_end"), names(out))) {
      out[[paste0(".window_source_", key)]] <- out[[key]]
      out[[key]] <- pmax(from - origin_shift, pmin(to, out[[key]])) - from + origin_shift
    }
    if (!is.null(out$.member_first)) {
      for (key in c(".member_first", ".member_second")) {
        edge <- out[[key]]
        out[[paste0(".window_source_", key)]] <- edge
        visible <- edge >= from - origin_shift & edge <= to
        out[[key]] <- ifelse(visible, edge - from + origin_shift, NA_real_)
        out[[paste0(key, "_status")]][!is.na(edge) & !visible] <- "clipped"
      }
      if (!is.null(out$.cut_fallback_pos)) {
        fb <- out$.cut_fallback_pos
        out$.window_source_.cut_fallback_pos <- fb
        visible_fb <- !is.na(fb) & fb >= from - origin_shift & fb <= to
        out$.cut_fallback_pos <- ifelse(visible_fb, fb - from + origin_shift, NA_real_)
      }
      for (key in intersect(c(".event_start", ".event_end"), names(out)))
        out[[key]] <- out[[key]] - from + origin_shift
      out$.site_edge <- ifelse(is.na(out$.member_first), out$.member_second, out$.member_first)
    }
    fields <- c("pos", "x", "xmin", "xmax", "cut_top", "cut_bottom",
      "recognition_start", "recognition_end")
    if (!point) fields <- c("start", "end", fields)
    for (field in intersect(fields, names(out))) {
      boundary <- field %in% c("xmin", "xmax", "cut_top", "cut_bottom")
      out[[paste0(".window_source_", field)]] <- out[[field]]
      if (field %in% c("cut_top", "cut_bottom")) {
        observed <- out[[field]] >= from - origin_shift & out[[field]] <= to
        out[[field]] <- ifelse(observed, out[[field]] - from + origin_shift, NA_real_)
      } else {
        out[[field]] <- pmax(from - ifelse(row_cont, 0, as.numeric(boundary)), pmin(to, out[[field]])) - from + origin_shift
      }
    }
    if (feature && interval) {
      # Use the original inclusive bounds, not the translated local values.
      # Prepared multi-run bodies retain their own end flags. A truncated
      # bounding box at a seam does not mean a visible run was cut.
      plain <- if (is.null(out$.feature_runs)) rep(TRUE, nrow(out)) else
        !vapply(out$.feature_runs, function(x) NROW(x) > 0L, logical(1))
      out$.truncated_left <- (out$.truncated_left %||% rep(FALSE, nrow(out))) |
        (plain & out$.window_source_start < from)
      out$.truncated_right <- (out$.truncated_right %||% rep(FALSE, nrow(out))) |
        (plain & out$.window_source_end > to)
    }
    if (identical(location, "cut") && "cut_status" %in% names(out)) {
      out$.window_source_cut_status <- out$cut_status
      out$cut_status <- ggchord_annotation_cut_status(out)
    }
    if (reference && "length" %in% names(out)) out$length <- as.numeric(to - from + origin_shift)
    nested <- c("segments", ".feature_runs", ".feature_boundaries", "cleavage_arrows")
    if (check_window && !point && nrow(out) && any(nested %in% names(out))) {
      parts <- lapply(seq_len(nrow(out)), function(i) {
        ggchord_window_feature_parts(out[i, , drop = FALSE], from[i], to[i],
          circular_lengths[instances$seq_id[targets[i]]], continuous = row_cont[i])
      })
      keep <- !vapply(parts, is.null, logical(1))
      out <- if (any(keep)) ggchord_rbind_fill(parts[keep]) else out[FALSE, , drop = FALSE]
      rows <- rows[keep]
    }
  }
  list(data = out, rows = rows)
}

ggchord_route_instances <- function(input, instances, between, layer_id, mirrored = FALSE,
    source_rows = seq_len(nrow(input)), exact_windows = FALSE, continuous = FALSE) {
  if (is.null(input)) return(list(data = NULL, report = data.frame()))
  inst_cont <- if ("domain_type" %in% names(instances)) {
    ggchord_is_point_domain(instances$domain_type)
  } else rep(isTRUE(continuous), nrow(instances))
  ggchord_require_columns(input, c("seq_id", "seq_id2"), "instance routing")
  parent <- instances$source_instance_id %||% instances$instance_id
  if (!is.null(between)) {
    if (length(between) != 2L || anyNA(between)) ggchord_stop("between needs exactly two display instances")
    if (is.numeric(between)) {
      ordered <- attr(instances, "magnify_reference")$instance_id %||% instances$instance_id
      if (any(between != floor(between)) || any(!between %in% seq_along(ordered)))
        ggchord_stop("Unknown between index")
      between <- ordered[between]
    }
    if ((!exact_windows && any(!between %in% instances$instance_id)) || anyDuplicated(between)) ggchord_stop("between names unknown or repeated display instances")
  }
  report <- list(); out <- input
  omitted <- rep(NA_character_, nrow(input))
  out$seq_id <- as.character(out$seq_id); out$seq_id2 <- as.character(out$seq_id2)
  for (i in seq_len(nrow(input))) {
    q <- which(instances$seq_id == as.character(input$seq_id[i]))
    s <- which(instances$seq_id == as.character(input$seq_id2[i]))
    if (mirrored) { q <- q[instances$side[q] == "left"]; s <- s[instances$side[s] == "right"] }
    if ("window_start" %in% names(instances)) {
      endpoint <- function(at, side) {
        low <- (input[[ggchord_endpoint_field(side, "start")]] %||% input[[ggchord_endpoint_field(side, "pos")]])[i]
        high <- (input[[ggchord_endpoint_field(side, "end")]] %||% input[[ggchord_endpoint_field(side, "pos")]])[i]
        at[pmax(low, high) >= instances$window_start[at] &
          pmin(low, high) <= instances$window_end[at]]
      }
      q <- endpoint(q, "q")
      s <- endpoint(s, "s")
    }
    if (!is.null(input$instance_id) && !is.na(input$instance_id[i]))
      q <- q[instances$instance_id[q] == input$instance_id[i] | parent[q] == input$instance_id[i]]
    if (!is.null(input$instance_id2) && !is.na(input$instance_id2[i]))
      s <- s[instances$instance_id[s] == input$instance_id2[i] | parent[s] == input$instance_id2[i]]
    if (!is.null(input$ring_id) && !is.na(input$ring_id[i]))
      q <- q[instances$ring_id[q] == input$ring_id[i]]
    if (!is.null(input$ring_id2) && !is.na(input$ring_id2[i]))
      s <- s[instances$ring_id[s] == input$ring_id2[i]]
    candidates <- expand.grid(q = q, s = s)
    if (!is.null(between)) candidates <- candidates[
      (instances$instance_id[candidates$q] %in% between | parent[candidates$q] %in% between) &
      (instances$instance_id[candidates$s] %in% between | parent[candidates$s] %in% between), , drop = FALSE]
    if (!is.null(between) && input$seq_id[i] == input$seq_id2[i])
      candidates <- candidates[instances$instance_id[candidates$q] == between[1] |
        parent[candidates$q] == between[1], , drop = FALSE]
    if (exact_windows && nrow(candidates) && all(c("start", "end", "start2", "end2") %in% names(input))) {
      full <- function(at, side) {
        ends <- c(input[[ggchord_endpoint_field(side, "start")]][i], input[[ggchord_endpoint_field(side, "end")]][i])
        min(ends) >= instances$window_start[at] & max(ends) <= instances$window_end[at]
      }
      candidates <- candidates[which(full(candidates$q, "q") & full(candidates$s, "s")), , drop = FALSE]
      if (!nrow(candidates)) {
        omitted[i] <- "partial_hsp_no_exact_mapping"
        next
      }
    }
    if (exact_windows && !nrow(candidates)) {
      omitted[i] <- "endpoint_not_displayed"
      next
    }
    if (!nrow(candidates) && "window_start" %in% names(instances) &&
        is.null(between) &&
        (is.null(input$instance_id) || is.na(input$instance_id[i])) &&
        (is.null(input$instance_id2) || is.na(input$instance_id2[i]))) {
      omitted[i] <- "endpoint_not_displayed"
      next
    }
    if (nrow(candidates) != 1L) ggchord_stop("Link row ", i,
      " has an absent or ambiguous display-instance route; use `instance_id` and `instance_id2` ",
      "in the link data to select the first and second display instances.")
    qi <- candidates$q; si <- candidates$s
    out$seq_id[i] <- instances$key[qi]; out$seq_id2[i] <- instances$key[si]
    if ("window_start" %in% names(instances)) {
      for (name in c("q", "s")) {
        window <- if (name == "q") qi else si
        from <- instances$window_start[window]
        to <- instances$window_end[window]
        win_shift <- if (inst_cont[window]) 0 else 1L
        for (field in intersect(ggchord_endpoint_field(name, c("start", "end", "pos")), names(input))) {
          source_field <- paste0(".window_source_", field)
          if (!source_field %in% names(out)) {
            out[[source_field]] <- rep(ggchord_typed_na(input[[field]]), nrow(out))
          }
          out[[source_field]][i] <- input[[field]][i]
          out[[field]][i] <- pmax(from, pmin(to, input[[field]][i])) - from + win_shift
        }
      }
    }
    stable <- "source_hsp_id" %in% names(input)
    source_id <- if (stable) as.character(input$source_hsp_id[i]) else paste0(layer_id, ":source:", source_rows[i])
    if (is.na(source_id) || !nzchar(source_id)) ggchord_stop("source_hsp_id must be nonempty when supplied")
    report[[i]] <- data.frame(layer_id = layer_id, input_row = source_rows[i],
      source_hsp_id = source_id, source_scope = if (stable) "declared" else "layer",
      displayed_relation_id = paste0(layer_id, ":display:", i),
      seq_id = as.character(input$seq_id[i]), seq_id2 = as.character(input$seq_id2[i]),
      q_instance = instances$instance_id[qi], s_instance = instances$instance_id[si],
      repeated_display = FALSE, stringsAsFactors = FALSE)
  }
  keep <- is.na(omitted)
  dropped <- which(!keep)
  list(data = out[keep, , drop = FALSE], rows = which(keep),
    omissions = data.frame(layer_id = rep(layer_id, length(dropped)),
      input_row = source_rows[dropped], reason = omitted[dropped],
      seq_id = as.character(input$seq_id[dropped]), seq_id2 = as.character(input$seq_id2[dropped])),
    report = ggchord_rbind_fill(report) %||% data.frame())
}

ggchord_reference_table <- function(data, caller) {
  ggchord_require_columns(data, "seq_id", caller)
  if (!"length" %in% names(data) && !all(c("start", "end") %in% names(data))) {
    ggchord_require_columns(data, ggchord_schema$reference$required, caller)
  }
  if (!nrow(data)) ggchord_stop(caller, ": the reference table is empty")
  out <- as.data.frame(data)
  ids <- out[["seq_id"]]
  if (!(is.character(ids) || is.factor(ids)) || !is.null(dim(ids)) ||
      anyDuplicated(ids) || anyNA(ids) || any(!nzchar(trimws(ids))))
    ggchord_stop(caller, ": seq_id must contain unique nonempty reference identifiers")
  out$seq_id <- as.character(ids)
  if (is.null(out[["domain_type"]])) out$domain_type <- rep("cell", nrow(out))
  if (!is.character(out$domain_type) || anyNA(out$domain_type) ||
      any(!out$domain_type %in% ggchord_valid_domain_types))
    ggchord_stop(caller, ": domain_type must be 'cell' or 'point'")
  is_pt <- ggchord_is_point_domain(out$domain_type)
  out <- ggchord_resolve_reference_bounds(out, is_pt, caller)
  n <- out[["length"]]
  if (!is.numeric(n) || !is.null(dim(n)))
    ggchord_stop(caller, ": length must be a numeric vector")
  bad_len <- ifelse(
    is_pt,
    !is.finite(n) | n <= 0,
    !is.finite(n) | n < 1 | n > 2^53 - 1 | n != trunc(n)
  )
  if (any(bad_len)) {
    if (any(is_pt[bad_len])) {
      ggchord_stop(caller, ": length must contain complete positive finite sequence lengths")
    }
    ggchord_stop(caller, ": length must contain complete positive exact integer sequence lengths")
  }
  if (is.null(out[["topology"]])) out$topology <- rep(NA_character_, nrow(out))
  if (!is.character(out$topology) || any(!is.na(out$topology) & !out$topology %in% c("linear", "circular")))
    ggchord_stop(caller, ": topology must be 'linear' or 'circular' when supplied")
  out
}

ggchord_check_reference_claim <- function(reference, claim, facet_fields, subset, caller) {
  at <- match(claim$seq_id, reference$seq_id)
  if (anyNA(at) || (!subset && length(at) != nrow(reference)))
    ggchord_stop(caller, ": conflicting reference accession sets")
  original <- ggchord_focus_source(reference)
  proposed <- ggchord_focus_source(claim)
  for (field in c("seq_id", "origin", "length")) {
    left <- original[[field]]
    right <- proposed[[field]]
    if (!identical(unname(left[at]), unname(right)))
      ggchord_stop(caller, ": conflicting reference source ", field)
  }
  fields <- unique(c("length", "domain_type", "topology", facet_fields))
  for (name in fields) {
    left <- reference[[name]]
    right <- claim[[name]]
    # A display subset may omit ancillary facet columns and inherit them only
    # for reference membership. It cannot redefine any value that it supplies.
    if (subset && is.null(right) && name %in% facet_fields) next
    if (!isTRUE(all.equal(left[at], right, check.attributes = FALSE)))
      ggchord_stop(caller, ": conflicting reference ", name)
  }
  invisible(at)
}

ggchord_reference_roles <- c("seq_id", "length", "start", "end", "domain_type", "topology", "ring_id")

ggchord_apply_seq_metadata <- function(ref, param, field, caller, declared = FALSE) {
  if (is.null(param)) return(ref)
  ids <- ref$seq_id
  if (is.null(names(param))) {
    values <- rep(param, length(ids))
  } else {
    unknown <- setdiff(names(param), ids)
    if (length(unknown))
      ggchord_stop(caller, ": unknown seq_id in ", field, ": ", paste(unknown, collapse = ", "))
    values <- unname(param[match(ids, names(param))])
  }
  existing <- ref[[field]]
  if (field == "topology") declared <- TRUE
  conflict <- rep_len(declared, length(ids)) & !is.na(values) & !is.na(existing) & existing != values
  if (any(conflict))
    ggchord_stop(caller, ": ", field, " parameter conflicts with declared reference ", field)
  ref[[field]][!is.na(values)] <- values[!is.na(values)]
  ref
}

ggchord_reference_claim <- function(data, mapping, caller, topology = NULL, domain_type = NULL,
    resolved = NULL) {
  if ("seq_ring" %in% names(mapping))
    ggchord_stop(caller, ": use ring_id instead of seq_ring")
  mapping <- ggchord_apply_canonical_mapping(mapping, data, "reference")
  has_bounds <- all(c("start", "end") %in% names(mapping))
  ggchord_required_mapping(mapping, if (has_bounds) c("seq_id", "start", "end") else c("seq_id", "length"), caller)
  claim <- ggchord_map_roles(data, mapping, setdiff(ggchord_reference_roles, names(resolved)), caller)
  claim[names(resolved)] <- resolved
  claim[setdiff(ggchord_reference_roles, names(mapping))] <- NULL
  explicit_domain <- "domain_type" %in% names(mapping)
  if (!is.null(domain_type)) {
    claim <- ggchord_apply_seq_metadata(claim, domain_type, "domain_type", caller, declared = explicit_domain)
  }
  out <- ggchord_reference_table(claim, caller)
  out <- ggchord_apply_seq_metadata(out, topology, "topology", caller)
  out
}

ggchord_resolve_reference <- function(plot) {
  if (isTRUE(plot$ggchord$reference_resolved)) return(plot)
  data <- if (!is_waiver(plot$data)) plot$data
  global <- !is.null(data) && (all(c("seq_id", "length") %in% names(plot$mapping)) ||
    all(c("seq_id", "start", "end") %in% names(plot$mapping)) ||
    inherits(data, "ggchord_seq_df"))
  global_mapping <- if (global) ggchord_apply_canonical_mapping(plot$mapping, data, "reference")
  global_claim <- if (global) ggchord_reference_claim(data, global_mapping, "ggchord()")
  reference <- global_claim
  domain_declared <- if (global) rep("domain_type" %in% names(global_mapping), nrow(reference)) else logical()
  declared_by_parameter <- function(ref, param) {
    if (is.null(param)) return(rep(FALSE, nrow(ref)))
    if (is.null(names(param))) return(rep(!is.na(param), nrow(ref)))
    !is.na(param[match(ref$seq_id, names(param))])
  }
  default_layers <- integer()
  facet <- plot$facet$params
  fields <- names(c(facet$facets, facet$rows, facet$cols))
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (!identical(layer$ggchord_params$type, "seq")) next
    input <- layer$ggchord_input_data
    mapping <- layer$ggchord_input_mapping %||% aes()
    l_topo <- layer$ggchord_params$seq_topology
    l_domain <- layer$ggchord_params$seq_domain_type
    if (is.null(input) && !any(ggchord_reference_roles %in% names(mapping))) {
      default_layers <- c(default_layers, i)
      next
    }
    shared <- NULL
    if (isTRUE(layer$inherit.aes)) {
      for (key in setdiff(names(plot$mapping), names(mapping))) mapping[[key]] <- plot$mapping[[key]]
      if (global && is.null(input)) {
        # An inherited role on the same source uses the registered value.
        # Local overrides and separately supplied observations get their own evaluation.
        inherited <- setdiff(intersect(ggchord_reference_roles, names(global_mapping)),
          names(layer$ggchord_input_mapping))
        shared <- global_claim[inherited]
      }
    }
    if (is.function(input)) input <- input(data)
    input <- input %||% data
    mapping <- ggchord_apply_canonical_mapping(mapping, input, "reference")
    claim <- ggchord_reference_claim(input, mapping, "geom_seq()",
      topology = l_topo, domain_type = l_domain, resolved = shared)
    claim_declared <- ("domain_type" %in% names(mapping)) | declared_by_parameter(claim, l_domain)
    # Keep the source mask intact. Only the resolved reference roles are
    # carried to downstream mapping on the render-owned copy.
    resolved_layer <- reconstruct_layer(layer, layer$data, layer$mapping)
    resolved_layer$ggchord_input_data <- input
    resolved_layer$ggchord_params$reference_roles <- claim[intersect(ggchord_reference_roles, names(claim))]
    plot$layers[[i]] <- resolved_layer
    if (is.null(reference)) {
      reference <- claim
      domain_declared <- claim_declared
    } else {
      if (!is.null(l_topo)) reference <- ggchord_apply_seq_metadata(reference, l_topo, "topology", "geom_seq()")
      if (!is.null(l_domain)) reference <- ggchord_apply_seq_metadata(reference, l_domain, "domain_type", "geom_seq()",
        declared = domain_declared)
      at <- ggchord_check_reference_claim(reference, claim, fields, global, "geom_seq()")
      domain_declared[at] <- domain_declared[at] | claim_declared
    }
  }
  if (is.null(reference)) ggchord_stop(
    "ggchord(): supply a complete reference in ggchord(data = ...) or geom_seq(data = ...)")
  for (i in default_layers) {
    layer <- plot$layers[[i]]
    params <- layer$ggchord_params
    reference <- ggchord_apply_seq_metadata(reference, params$seq_topology, "topology", "geom_seq()")
    reference <- ggchord_apply_seq_metadata(reference, params$seq_domain_type, "domain_type", "geom_seq()",
      declared = domain_declared)
    domain_declared <- domain_declared | declared_by_parameter(reference, params$seq_domain_type)
  }
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (!identical(layer$ggchord_params$type, "seq")) next
    copy <- reconstruct_layer(layer, layer$data, layer$mapping)
    if (i %in% default_layers && global) {
      copy$ggchord_input_data <- data
      copy$ggchord_params$reference_roles <- reference[intersect(ggchord_reference_roles, names(reference))]
    } else if (!is.null(copy$ggchord_params$reference_roles)) {
      roles <- copy$ggchord_params$reference_roles
      at <- match(roles$seq_id, reference$seq_id)
      roles[c("domain_type", "topology")] <- reference[at, c("domain_type", "topology"), drop = FALSE]
      copy$ggchord_params$reference_roles <- roles
    }
    plot$layers[[i]] <- copy
  }
  # Reference row order is retained for group declaration defaults.
  rownames(reference) <- NULL
  plot$ggchord$reference_table <- reference
  plot$ggchord$data$seq_data <- reference
  plot$ggchord$complete_reference_ids <- reference$seq_id
  plot$ggchord$reference_resolved <- TRUE
  plot
}

ggchord_sequence_reference_data <- function(plot) {
  ggchord_resolve_reference(plot)$ggchord$data$seq_data
}

ggchord_prepare_instances <- function(plot, seqs) {
  if (isTRUE(plot$ggchord$instances_prepared)) return(plot)
  arrangement <- plot$ggchord$sequence_layout
  windows <- arrangement$windows
  domain_map <- ggchord_domain_types(seqs, "layout_sequences(windows)")
  order <- arrangement$order %||% seqs$seq_id
  order_origin <- ggchord_domain_start(order, seqs)
  order_end <- ggchord_domain_end(order, seqs)
  has_custom_origin <- any(order_origin != ggchord_local_origin(order, seqs))
  configured <- !is.null(arrangement$ring_ids) || any(vapply(plot$layers, function(l) !is.null(l$ggchord_params$between), logical(1)))
  mirrored <- isTRUE(plot$coordinates$ggchord_sankey)
  if (is.null(windows) && !mirrored && !configured && !has_custom_origin) {
    plot$ggchord$instance_table <- data.frame(instance_id = order, seq_id = order,
      declared_order = seq_along(order), window_start = order_origin,
      window_end = order_end)
    if (!is.null(arrangement$groups))
      plot$ggchord$instance_table$seq_group_id <- arrangement$groups$seq_group_id
    if (!is.null(arrangement$ring_ids))
      plot$ggchord$instance_table$ring_id <- unname(arrangement$ring_ids[order])
    return(plot)
  }
  refs <- windows$seq_id %||% order
  ids <- windows$instance_id %||% order
  if (mirrored) {
    ids <- c(paste0("left:", ids), paste0("right:", ids))
    refs <- rep(refs, 2L)
  }
  side <- if (mirrored) rep(c("left", "right"), each = length(ids) / 2L) else rep(NA_character_, length(ids))
  instances <- data.frame(instance_id = ids, seq_id = refs,
    declared_order = seq_along(ids), key = ids, side = side,
    domain_type = unname(domain_map[refs]), stringsAsFactors = FALSE)
  if (!is.null(arrangement$groups))
    instances$seq_group_id <- rep(arrangement$groups$seq_group_id, if (mirrored) 2L else 1L)
  if (!is.null(arrangement$ring_ids))
    instances$ring_id <- rep(unname(arrangement$ring_ids[order]), if (mirrored) 2L else 1L)
  derivation <- plot$ggchord$magnify_instances
  if (!is.null(derivation)) {
    instances$source_instance_id <- derivation$pred[match(instances$instance_id, derivation$instance_id)]
    attr(instances, "magnify_reference") <- plot$ggchord$magnify_reference
  }
  original <- plot$ggchord$data
  virtual <- seqs[match(instances$seq_id, seqs$seq_id), , drop = FALSE]
  # Keep the biological reference when display keys acquire an instance prefix.
  provenance <- ggchord_focus_source(virtual)
  virtual$.source_seq_id <- provenance$seq_id
  virtual$.source_origin <- provenance$origin
  virtual$.source_length <- provenance$length
  if (!is.null(windows)) {
    w_pt <- ggchord_is_point_domain(unname(domain_map[as.character(windows$seq_id)]))
    w_dom_start <- ggchord_domain_start(windows$seq_id, seqs)
    w_dom_end <- ggchord_domain_end(windows$seq_id, seqs)
    if (any(!w_pt)) {
      for (key in c("start", "end")) {
        x <- windows[[key]][!w_pt]
        if (any(x < 1 | x != trunc(x)))
          ggchord_stop("windows ", key, " must contain positive integer source positions")
      }
    }
    if (any(w_pt)) {
      if (any(windows$start[w_pt] >= windows$end[w_pt]))
        ggchord_stop("windows start must be strictly less than end on point-domain sequences")
      if (any(windows$start[w_pt] < w_dom_start[w_pt] | windows$end[w_pt] > w_dom_end[w_pt]))
        ggchord_stop("windows start/end must lie within the point-domain reference bounds")
    }
    at <- rep(seq_len(nrow(windows)), if (mirrored) 2L else 1L)
    instances$window_start <- windows$start[at]
    instances$window_end <- windows$end[at]
    if (!is.null(windows$ring_id)) instances$ring_id <- windows$ring_id[at]
    inst_origin <- ifelse(ggchord_is_point_domain(instances$domain_type), 0, 1)
    inst_dom_start <- ggchord_domain_start(instances$seq_id, seqs)
    virtual$.source_origin <- provenance$origin + instances$window_start - inst_dom_start
    virtual$length <- as.numeric(instances$window_end - instances$window_start + inst_origin)
    virtual$start <- NULL
    virtual$end <- NULL
    for (field in setdiff(names(windows), c("instance_id", "seq_id", "start", "end", "orientation", "ring_id", "row_id")))
      virtual[[field]] <- windows[[field]][at]
  } else if (has_custom_origin) {
    # Normalize native arbitrary-origin continuous references into local [0, L]
    # while keeping full true source bounds [start, end] on display_instances.
    instances$window_start <- ggchord_domain_start(instances$seq_id, seqs)
    instances$window_end <- ggchord_domain_end(instances$seq_id, seqs)
    virtual$.source_origin <- provenance$origin
    virtual$start <- NULL
    virtual$end <- NULL
  }
  plot$ggchord$facet_reference <- virtual
  virtual$seq_id <- instances$key
  routes <- omissions <- list()
  facet <- plot$facet$params
  facet_keys <- names(c(facet$facets, facet$rows, facet$cols))
  numeric_fields <- c("seq_radius", "seq_curvature", "seq_labels", "seq_thickness_mm",
    "seq_label_radius", "seq_label_rotation", "seq_label_size", "seq_label_hjust", "seq_label_vjust",
    "gene_width", "gene_label_radial_offset", "gene_label_circum_offset", "gene_label_circum_limit",
    "gene_label_rotation", "ribbon_gap", "front_gap_mm", "link_gap", "label_size", "label_offset")
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]; p <- layer$ggchord_params
    if (is.null(p)) next
    type <- p$type
    fallback <- if (type %in% c("gene", "gene_label", "gene_label_repel")) ggchord_annotation_fallback(original) else
      if (type %in% c("ribbon", "link_segment")) original$ribbon_data else if (type == "seq_region") p$regions else original$seq_data
    input <- if (type %in% c("link", "link_point")) ggchord_resolve_layer_input(layer) else ggchord_resolve_layer_input(layer, fallback)
    if (isTRUE(p$anchor_roles_needed))
      p$resolved_anchor_roles <- attr(input, "ggchord_anchor_roles", exact = TRUE)
    source <- attr(input, "ggchord_source")
    # Routing rewrites accessions and can omit or replicate rows. Facets
    # belong to the source observations, including their factor levels.
    keys <- intersect(facet_keys, names(input))
    if (length(keys)) p$instance_facet_source <- input[keys]
    if (type %in% c("ribbon", "link", "link_segment", "link_point")) {
      input_rows <- seq_len(nrow(input))
      retain <- function(keep,reason) {
        if (any(!keep)) omissions[[length(omissions)+1L]] <<- data.frame(
          layer_id=layer$ggchord_layer_id,input_row=input_rows[!keep],reason=reason,
          seq_id=as.character(input$seq_id[!keep]),seq_id2=as.character(input$seq_id2[!keep]))
        input <<- input[keep,,drop=FALSE]; input_rows <<- input_rows[keep]
      }
      if (!is.null(input) && nrow(input)) {
        if (any(!input$seq_id %in% seqs$seq_id | !input$seq_id2 %in% seqs$seq_id))
          ggchord_stop("Instance routing: unknown source sequence ID")
        retain(input$seq_id %in% instances$seq_id & input$seq_id2 %in% instances$seq_id,"sequence_not_displayed")
        if (mirrored && !isTRUE(plot$coordinates$sankey_self_links))
          retain(as.character(input$seq_id) != as.character(input$seq_id2),"self_link_filtered")
        if (!is.null(p$pairs)) {
          key <- function(q,s) paste(pmin(q,s), pmax(q,s), sep="\r")
          retain(key(input$seq_id,input$seq_id2) %in% key(p$pairs$seq_id,p$pairs$seq_id2),"pair_not_selected")
        }
      }
      routed <- ggchord_route_instances(input, instances, p$between, layer$ggchord_layer_id,
        mirrored, input_rows, exact_windows = !is.null(derivation))
      if (!is.null(derivation) && NROW(routed$omissions))
        omissions[[length(omissions) + 1L]] <- routed$omissions
      input <- routed$data
      if (!is.null(routed$rows)) input_rows <- input_rows[routed$rows]
      p$visual_source <- ggchord_visual_rows(p$visual_source, input_rows)
      field <- paste0(type, "_ctrl_point")
      p[[field]] <- ggchord_link_control_rows(p[[field]], input_rows)
      if (length(keys)) p$instance_facet_rows <- input_rows
      if (nrow(routed$report)) {
        routed$report$allow_repeated <- isTRUE(p$allow_repeated)
        routes[[length(routes)+1L]] <- routed$report
      }
      if (!is.null(p$between)) {
        if (isTRUE(p$adjacent_only)) {
          delta <- abs(match(input$seq_id,instances$key)-match(input$seq_id2,instances$key))
          adjacent <- delta == 1L | ((!isTRUE(plot$coordinates$ggchord_collinear) || isTRUE(plot$coordinates$ggchord_radial)) & delta == nrow(instances)-1L)
          if (any(!adjacent)) ggchord_stop("between conflicts with explicit adjacent_only=TRUE")
        } else p$adjacent_only <- FALSE
      }
      p$pairs <- NULL
      if (mirrored) p$adjacent_only <- FALSE
    } else if (!is.null(input) && "seq_id" %in% names(input)) {
      location <- p$annotation_location %||% p$anchor_location
      label_boundary <- NULL
      if (is.null(location) && type == "domain_label" && NROW(input) &&
          ggchord_label_kind(p, input) == "site") {
        location <- ggchord_annotation_location(input, caller = "Site label")
        if (location == "cut") {
          label_boundary <- ggchord_site_label_boundary(input, seqs$length[match(input$seq_id, seqs$seq_id)])
          if (is.null(input$source_seq_id)) input$source_seq_id <- input$.source_seq_id %||% input$seq_id
          if (is.null(input$.source_row)) input$.source_row <- seq_len(nrow(input))
        }
      }
      follow_target <- type == "domain_label" && !isTRUE(p$anchor_default_data) &&
        NROW(p$anchor_data) && "window_start" %in% names(instances)
      expanded <- ggchord_instance_expand(input, instances,
        reference = ggchord_reference_layer(type, p$label_kind), location = location,
        check_window = !follow_target, label_boundary = label_boundary,
        feature = type == "gene",
        circular_lengths = if (isTRUE(plot$coordinates$ggchord_circular))
          setNames(seqs$length, seqs$seq_id))
      if (type == "seq_break" && "window_start" %in% names(instances) && nrow(expanded$data)) {
        window <- instances[match(expanded$data$seq_id, instances$key), , drop = FALSE]
        flags <- ggchord_seq_break_flags(input)
        full_start <- ggchord_domain_start(window$seq_id, seqs)
        full_end <- ggchord_domain_end(window$seq_id, seqs)
        expanded$data$.truncated_left <- flags$left[expanded$rows] | window$window_start > full_start
        expanded$data$.truncated_right <- flags$right[expanded$rows] | window$window_end < full_end
      }
      # A separate label table follows its target's visibility in each window.
      if (follow_target && NROW(expanded$data)) {
        matching <- ggchord_label_match(input, p$anchor_data, p$label_kind,
          isTRUE(p$anchor_same_source), p$anchor_location, cache = p$role_map_cache)
        members <- attr(matching, "entity_rows") %||% as.list(matching)
        targets <- ggchord_instance_expand(p$anchor_data, instances, location = p$anchor_location)
        visible <- split(targets$rows, targets$data$seq_id)
        keep <- vapply(seq_along(expanded$rows), function(row) {
          any(members[[expanded$rows[row]]] %in% visible[[expanded$data$seq_id[row]]])
        }, logical(1))
        expanded$data <- expanded$data[keep, , drop = FALSE]
        expanded$rows <- expanded$rows[keep]
      }
      p$body_member_rows <- ggchord_body_member_rows(layer, input, expanded$rows)
      input <- expanded$data
      p$visual_source <- ggchord_visual_rows(p$visual_source, expanded$rows)
      if (length(keys)) p$instance_facet_rows <- expanded$rows
      if (!is.null(source)) {
        source$rows <- source$rows[expanded$rows]
        p$input_source <- source
      }
    }
    if (type %in% c("gene", "gene_label", "gene_label_repel"))
      layer$ggchord_annotation_origin <- layer$ggchord_input_data
    layer$ggchord_input_data <- input
    p$instance_input <- TRUE
    if (!is.null(p$reference) && is.null(p$resolved_domain_type))
      p$resolved_domain_type <- ggchord_domain_types(p$reference)
    p$reference_ids <- NULL  # validated before replacing accessions with instance keys
    p$reference <- NULL
    layer$ggchord_input_transform <- NULL
    p["source_stat"] <- list(NULL)
    for (role in intersect(union(layer$ggchord_role_aes, ggchord_position_controls),
        names(layer$ggchord_input_mapping)))
      layer$ggchord_input_mapping[[role]] <- new_quosure(sym(role), emptyenv())
    for (field in intersect(names(p), numeric_fields)) p[[field]] <- ggchord_instance_param(p[[field]], instances)
    if (type == "seq") {
      p$backbone_input <- NULL
      p$seq_labels <- p$seq_labels %||% setNames(instances$seq_id, instances$key)
      entities <- unique(instances$seq_id)
      colours <- setNames(chord_default_palette(length(entities)), entities)
      p$seq_colors <- setNames(unname(colours[instances$seq_id]), instances$key)
    }
    layer$ggchord_params <- p
    plot$layers[[i]] <- layer
  }
  report <- ggchord_rbind_fill(routes) %||% data.frame()
  coord <- plot$coordinates
  if (!is.null(coord$collinear_anchor) || !is.null(coord$collinear_segments)) {
    source_coord <- coord
    coord <- ggproto(NULL, source_coord)
    anchor <- coord$collinear_anchor
    if ((!is.null(windows) || has_custom_origin) && !is.null(anchor)) {
      # Anchors use source coordinates, including when an instance selects
      # the destination. Expand once, then hand local positions to the layout.
      if (is.numeric(anchor) && !is.object(anchor) && !is.null(names(anchor))) {
        anchor <- data.frame(seq_id = names(anchor), pos = as.numeric(unname(anchor)),
          stringsAsFactors = FALSE)
      }
      if (!is.null(anchor[["instance_id"]])) {
        at <- match(anchor$instance_id, instances$instance_id)
        stated <- arrangement$anchor[["seq_id"]]
        if (anyNA(at) || (!is.null(stated) && (anyNA(stated) ||
            any(as.character(stated) != instances$seq_id[at]))))
          ggchord_stop("layout_sequences(): anchor instance must match its source")
        anchor$seq_id <- instances$seq_id[at]
      }
      point <- !is.null(anchor[["position"]])
      if (point) anchor$pos <- anchor$position
      anchor <- ggchord_instance_expand(anchor, instances)$data
      if (point) {
        anchor$position <- anchor$pos
        anchor$pos <- NULL
      }
      coord$collinear_anchor <- anchor
    } else if (!is.null(anchor) && any(!anchor$seq_id %in% instances$key)) {
      coord$collinear_anchor <- ggchord_instance_expand(anchor, instances)$data
    }
    plot$coordinates <- coord
  }
  plot$ggchord$instance_table <- instances
  plot$ggchord$complete_display_instances <- instances
  arrangement$order <- instances$key
  if (mirrored) for (field in c("orientation", "gap", "row_gap", "radius", "curvature")) {
    value <- arrangement[[field]]
    if (!is.null(value)) arrangement[[field]] <- setNames(rep(value, 2L), instances$key)
  }
  plot$ggchord$sequence_layout <- arrangement
  plot$ggchord$data$seq_data <- virtual
  plot$ggchord$display_instances <- instances
  plot$ggchord$instance_routing <- report
  plot$ggchord$instance_omissions <- ggchord_rbind_fill(omissions) %||% data.frame()
  plot$ggchord$instances_prepared <- TRUE
  plot
}

# Validate actual displayed source rows after pair/adjacency/direction filtering.
# This also runs when ordinary Chord/Collinear need no instance expansion.
ggchord_check_displayed_hsps <- function(layout, plot) {
  identities <- list()
  routes <- layout$instance_routing
  if (is.data.frame(routes) && nrow(routes)) {
    routes$retained <- FALSE
    routes$repeated_display <- FALSE
  }
  for (layer in plot$layers) {
    component <- layer$ggchord_type
    if (is.null(component) || !component %in% c("ribbon", "link", "link_segment")) next
    id <- layer$ggchord_layer_id
    input <- layout$layer_inputs[[id]][[component]]
    geometry <- layout$layer_geometry[[id]][[component]]
    visible <- unique(geometry$source_row)
    if (identical(layer$ggchord_params$ribbon_stat$type, "bundle")) {
      members <- layout$layer_layouts[[id]]$ribbon_stat_report$source_rows[visible]
      visible <- as.integer(unlist(strsplit(members, ",", fixed = TRUE)))
      input <- ggchord_resolve_layer_input(layer, plot$ggchord$data$ribbon_data)
    }
    if (is.data.frame(routes) && nrow(routes)) {
      at <- which(routes$layer_id == id)[visible]
      routes$retained[at] <- TRUE
    }
    if (!"source_hsp_id" %in% names(input)) next
    stable <- as.character(input$source_hsp_id)
    if (anyNA(stable) || any(!nzchar(stable)))
      ggchord_stop("source_hsp_id must be nonempty when supplied")
    if (!length(visible)) next
    identities[[length(identities) + 1L]] <- data.frame(
      source_hsp_id = stable[visible], allow_repeated = isTRUE(layer$ggchord_params$allow_repeated))
  }
  identity <- ggchord_rbind_fill(identities)
  if (is.data.frame(identity) && nrow(identity)) {
    repeated <- duplicated(identity$source_hsp_id) | duplicated(identity$source_hsp_id, fromLast = TRUE)
    if (any(repeated & !identity$allow_repeated)) ggchord_stop(
      "A declared source_hsp_id is displayed more than once; use disjoint layer data or allow_repeated=TRUE explicitly")
    if (is.data.frame(routes) && nrow(routes)) routes$repeated_display <-
      routes$retained & routes$source_scope == "declared" &
      routes$source_hsp_id %in% identity$source_hsp_id[repeated]
  }
  layout$instance_routing <- routes
  layout
}

ggchord_restore_instance_data <- function(data, instances, fields = names(data)) {
  if (!is.data.frame(data) || !nrow(data) || is.null(instances)) return(data)
  # Input keys are display addresses. A restored source name can itself be
  # another display address, so resolve each endpoint once, not once per alias.
  for (field in intersect(c("seq_id", "seq_id2"), intersect(fields, names(data)))) {
    subject <- field == "seq_id2"
    aliases <- if (subject) "s_instance" else
      c("display_instance_id", if ("seq_id2" %in% names(data)) "q_instance")
    key <- as.character(data[[field]])
    at <- match(key, instances$key)
    # Some callers pass already restored rows. Retain their display address
    # when it identifies this source. A resolved address outranks a selector.
    selector <- if (subject) "instance_id2" else "instance_id"
    for (tag in intersect(c(selector, rev(aliases)), names(data))) {
      stated <- match(as.character(data[[tag]]), instances$instance_id)
      restored <- !is.na(stated) & !is.na(key) & key == instances$seq_id[stated]
      at[restored] <- stated[restored]
    }
    known <- !is.na(at)
    if (!any(known)) next
    for (tag in aliases) {
      if (!tag %in% names(data)) data[[tag]] <- rep(NA_character_, nrow(data))
      data[[tag]][known] <- instances$instance_id[at[known]]
    }
    data[[field]][known] <- instances$seq_id[at[known]]
  }
  data
}
