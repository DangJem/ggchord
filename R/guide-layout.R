# Joint layout operates on trained guides, without retraining scales or data.
ggchord_guide_constraints <- function(source, params) {
  explicit <- source$ggchord$theme_explicit %||% list()
  constraints <- list(position=NULL, direction=NULL, nrow=NULL, ncol=NULL,
    width=FALSE, height=FALSE)
  for (aes in params$aesthetic) {
    scale <- source$scales$get_scales(aes)
    guide <- source$guides$guides[[aes]] %||% scale$guide
    user <- if (inherits(guide, "Guide") && !isTRUE(attr(guide, "ggchord_fusion_default"))) guide$params else list()
    constraints$position <- constraints$position %||% user$position %||% explicit$legend.position
    constraints$direction <- constraints$direction %||% user$direction %||% explicit$legend.direction
    for (name in c("nrow", "ncol")) constraints[[name]] <- constraints[[name]] %||% user[[name]]
    for (axis in c("width", "height")) {
      field <- paste0("key.",axis)
      value <- user$theme[[paste0("legend.",field)]] %||% user$theme$legend.key.size %||%
        explicit[[paste0("legend.",field)]] %||% explicit$legend.key.size
      constraints[[axis]] <- constraints[[axis]] || !is.null(value)
    }
  }
  constraints
}

ggchord_guide_size <- function(grob) c(
  width=convertWidth(grobWidth(grob),"mm",TRUE),
  height=convertHeight(grobHeight(grob),"mm",TRUE))

# Native discrete guide drawing separates prepared glyphs from their grid
# arrangement. Reuse components within one candidate search, where its
# trained key, decoration, theme and device are fixed. Custom guide methods
# and custom glyph callbacks retain the ordinary drawing protocol.
ggchord_guide_candidate_drawer <- function(guide, params, theme) {
  native <- ggplot2::GuideLegend
  method <- function(guide, name) environment(guide[[name]])$f
  standard <- function(name) identical(method(guide, name), method(native, name))
  methods <- c("draw", "setup_params", "setup_elements", "override_elements", "build_title",
    "build_ticks", "build_labels", "arrange_layout", "assemble_drawing", "add_title", "draw_early_exit")
  # Verified against the 4.0 GuideLegend drawing contract. Keep native
  # drawing for future minor versions whose method dependencies may change.
  builtin <- utils::packageVersion("ggplot2") < "4.1.0" &&
    identical(class(guide)[1L], "GuideLegend") && all(vapply(methods, standard, logical(1)))
  if (builtin && isTRUE(params$ggchord_composite)) {
    keys <- params$ggchord_key_layers
    builtin <- length(keys) > 0L && all(vapply(keys, function(x) isTRUE(x$builtin), logical(1))) &&
      all(vapply(c("build_decor", "measure_grobs"), function(name)
        identical(topenv(environment(method(guide, name))), asNamespace("ggchord")), logical(1)))
  } else if (builtin) {
    builtin <- standard("build_decor") && standard("measure_grobs") &&
      all(vapply(params$decor, function(part) {
        draw <- part$draw_key
        if (!is.function(draw)) return(FALSE)
        inner <- environment(draw)$f %||% draw
        top <- topenv(environment(inner))
        identical(top, asNamespace("ggplot2")) || identical(top, asNamespace("ggchord")) &&
          !exists("draw", envir = environment(inner), inherits = FALSE)
      }, logical(1)))
  }
  if (!builtin) return(function(p) guide$draw(theme = theme, position = p$position,
    direction = p$direction, params = p))

  components <- new.env(parent = emptyenv())
  reuse <- function(name, key, draw) {
    entries <- components[[name]]
    for (entry in entries) if (identical(entry$key, key)) return(entry$value)
    value <- draw()
    components[[name]] <- c(entries, list(list(key = key, value = value)))
    value
  }
  cached <- ggproto(NULL, guide,
    build_title = function(label, elements, params)
      reuse("title", list(label, elements$title), function() guide$build_title(label, elements, params)),
    build_labels = function(key, elements, params)
      reuse("labels", list(key$.label, elements$text), function() guide$build_labels(key, elements, params)),
    build_decor = function(decor, grobs, elements, params)
      reuse("decor", list(elements$key, elements$key_just, elements$width_cm, elements$height_cm,
        params$theme, params$ggchord_key_expand), function() guide$build_decor(decor, grobs, elements, params)))
  function(p) reuse("layout", p[c("direction", "nrow", "ncol", "theme", "ggchord_key_expand")],
    function() cached$draw(theme = theme, position = p$position, direction = p$direction, params = p))
}

ggchord_guide_candidates <- function(guide, params, theme, source) {
  generated <- all(vapply(params$aesthetic, function(aes) {
    g <- source$guides$guides[[aes]] %||% source$scales$get_scales(aes)$guide
    isTRUE(attr(g, "ggchord_fusion_default"))
  }, logical(1)))
  locks <- ggchord_guide_constraints(source, params)
  position <- params$position %||% theme$legend.position %||% "right"
  if (is.numeric(position)) position <- "inside"
  direction <- params$direction %||% theme$legend.direction %||%
    if (position %in% c("top","bottom")) "horizontal" else "vertical"
  known <- class(guide)[1] %in% c("GuideLegend", "GuideColourbar", "GuideColoursteps")
  discrete <- inherits(guide,"GuideLegend") && !inherits(guide,"GuideColourbar")
  prune_guides <- ggchord_opt("opt_guide_pruning", TRUE)
  positions <- if (!known || !is.null(locks$position) || position == "inside") position else
    unique(c(position,"right","bottom","left","top"))
  n_keys <- if (discrete) nrow(params$key) else 0L
  columns <- if (!known || !discrete || !is.null(locks$nrow) || !is.null(locks$ncol)) {
    list(params$ncol)
  } else if (prune_guides && n_keys > 4L) {
    cand_cols <- sort(unique(pmax(1L, pmin(n_keys, as.integer(c(
      1L, 2L, 3L, 4L, round(sqrt(n_keys)), ceiling(n_keys / 2L), min(8L, n_keys)
    ))))))
    c(list(params$ncol), as.list(setdiff(cand_cols, params$ncol %||% integer())))
  } else {
    c(list(params$ncol), as.list(setdiff(unique(c(seq_len(min(8L, n_keys)),
      ceiling(n_keys / seq_len(min(8L, n_keys))))), params$ncol %||% integer())))
  }
  candidates <- list()
  draw_candidate <- ggchord_guide_candidate_drawer(guide, params, theme)
  for (where in positions) {
    natural_dir <- if (where %in% c("top", "bottom")) "horizontal" else "vertical"
    directions <- if (!known || !is.null(locks$direction)) direction else if (prune_guides && where != position)
      natural_dir else unique(c(natural_dir, direction))
    for (orientation in directions) for (column in columns) {
      p <- params
      p$position <- where; p$direction <- orientation
      if (discrete && known && is.null(locks$nrow) && is.null(locks$ncol)) {
        p$ncol <- column; p$nrow <- NULL
      }
      if (!discrete && known && orientation != direction && !locks$width && !locks$height) {
        width <- p$theme$legend.key.width; height <- p$theme$legend.key.height
        if (!is.null(width) && !is.null(height)) {
          p$theme$legend.key.width <- height; p$theme$legend.key.height <- width
        }
      }
      if (generated) {
        default_guide <- ggchord_fusion_identity_guide(source, list(source$ggchord$theme_explicit), direction = orientation)
        p$theme <- default_guide$params$theme
      }
      changed <- as.integer(where != position) * 2 + as.integer(orientation != direction) +
        as.integer(!isTRUE(all.equal(column,params$ncol)))
      composite <- isTRUE(params$ggchord_composite)
      can_expand <- composite && any(lengths(ggchord_legend_requested_size(p,
        source$ggchord$theme_explicit)) == 0L)
      if (composite) p$ggchord_key_expand <- FALSE
      repeat {
        grob <- draw_candidate(p)
        size <- ggchord_guide_size(grob)
        if (any(!is.finite(size))) break
        crowded <- composite && ggchord_legend_crowded(grob)
        if (isTRUE(p$ggchord_key_expand) && crowded &&
            identical(size, candidates[[length(candidates)]]$size)) break
        candidates[[length(candidates)+1L]] <- list(params=p,grob=grob,size=size,
          position=where,direction=orientation,change=changed,locks=locks,
          requested_position=position,known=known,crowded=crowded)
        if (!crowded || !can_expand || isTRUE(p$ggchord_key_expand)) break
        p$ggchord_key_expand <- TRUE
      }
    }
  }
  candidates
}

# Measure the actual guide-box viewport in the same gtable grid as the panel.
ggchord_guide_bounds <- function(table, canvas) {
  origin <- grid::deviceLoc(unit(0,"npc"),unit(0,"npc"),valueOnly=TRUE)
  origin <- c(origin$x,origin$y)*25.4
  pushViewport(viewport(layout=grid::grid.layout(length(table$heights),length(table$widths),
    widths=table$widths,heights=table$heights,respect=table$respect)))
  on.exit(popViewport(),add=TRUE)
  rows <- lapply(which(grepl("^guide-box",table$layout$name)),function(i) {
    grob <- table$grobs[[i]]
    if (inherits(grob,"zeroGrob")) return(NULL)
    entry <- table$layout[i,]
    pushViewport(viewport(layout.pos.row=seq.int(entry$t,entry$b),
      layout.pos.col=seq.int(entry$l,entry$r)))
    on.exit(popViewport(),add=TRUE)
    if (!is.null(grob$vp)) {
      pushViewport(grob$vp)
      on.exit(popViewport(),add=TRUE)
    }
    lower <- grid::deviceLoc(unit(0,"npc"),unit(0,"npc"),valueOnly=TRUE)
    upper <- grid::deviceLoc(unit(1,"npc"),unit(1,"npc"),valueOnly=TRUE)
    bounds <- c(lower$x,upper$x,lower$y,upper$y)*25.4-rep(origin,each=2L)
    data.frame(guide=table$layout$name[i],xmin_mm=bounds[1],xmax_mm=bounds[2],
      ymin_mm=bounds[3],ymax_mm=bounds[4],
      overflow=any(bounds[c(1,3)] < -.01 | bounds[c(2,4)] > canvas+.01))
  })
  ggchord_rbind_fill(rows) %||% data.frame()
}

ggchord_guide_joint_layout <- function(built, source, evaluate = NULL, positions = NULL,
    candidate_cache = NULL) {
  canvas <- ggchord_render_dimensions()
  if (any(!is.finite(canvas))) return(list(built=built,report=list(status="unavailable")))
  if (identical(built$plot$theme$legend.position, "none")) return(list(built = built,
    table = ggchord_base_gtable(built), report = list(status = "no_guides", guides = data.frame())))
  collection <- ggproto(NULL,built$plot$guides)
  guides <- lapply(collection$guides,function(g) ggproto(NULL,g))
  params <- collection$params
  if (!length(guides)) return(list(built=built,report=list(status="no_guides",guides=data.frame())))
  theme <- built$plot$theme
  # Native complete themes can leave directional spacing to inheritance.
  # package_box consumes resolved units, whereas guide drawing resolves text.
  for (name in c("legend.spacing.x", "legend.spacing.y"))
    theme[[name]] <- ggplot2::calc_element(name, theme)
  candidates <- NULL
  cache_sig <- NULL
  if (!is.null(candidate_cache)) {
    # Strip per-build ggproto_method closure environments (e.g. decor[[j]]$draw_key)
    # so the cache actually hits across refinement passes.
    strip_env <- function(x) {
      if (is.function(x)) return(list(formals = formals(x), body = body(x)))
      if (is.environment(x)) return(NULL)
      if (is.list(x)) {
        nm <- names(x)
        keep <- if (!is.null(nm)) nm != "super" else rep(TRUE, length(x))
        return(lapply(x[keep], strip_env))
      }
      x
    }
    clean_params <- lapply(params, function(p) {
      keep_fields <- intersect(c("aesthetic", "title", "key", "override.aes",
        "position", "direction", "nrow", "ncol", "byrow", "reverse", "order",
        "theme", "ggchord_composite", "decor", "nbin", "barwidth", "barheight",
        "limits", "breaks", "labels"), names(p))
      strip_env(p[keep_fields])
    })
    cache_sig <- list(
      guide_classes = lapply(guides, function(g) class(g)[1L]),
      params = clean_params,
      theme = strip_env(theme[intersect(c("legend.position", "legend.direction",
        "legend.spacing.x", "legend.spacing.y", "legend.box", "legend.key.size",
        "legend.key.width", "legend.key.height", "legend.text", "legend.title"), names(theme))]),
      canvas = canvas,
      positions = positions
    )
    if (!is.null(candidate_cache$sig) && identical(candidate_cache$sig, cache_sig)) {
      candidates <- candidate_cache$candidates
    }
  }
  if (is.null(candidates)) {
    candidates <- lapply(seq_along(guides),function(i)
      ggchord_guide_candidates(guides[[i]],params[[i]],theme,source))
    if (!is.null(positions)) candidates <- lapply(candidates, function(items)
      Filter(function(item) item$position %in% positions, items))
    if (!is.null(candidate_cache)) {
      candidate_cache$sig <- cache_sig
      candidate_cache$candidates <- candidates
    }
  }
  if (any(lengths(candidates)==0L)) return(list(built=built,report=list(status="unmeasurable_guide")))
  # Keep all finalist drawing hooks for guides that supply their own layout.
  native_guides <- all(vapply(candidates, function(items) items[[1L]]$known, logical(1)))
  # The same ordered candidates can occupy a side in many joint layouts.
  # Their packaged size is specific to this theme, viewport and search.
  side_sizes <- if (native_guides && length(guides) > 1L)
    new.env(parent = emptyenv())
  score <- function(choices, index) {
    sizes <- matrix(0,4,2,dimnames=list(c("left","right","top","bottom"),c("width","height")))
    sides <- vapply(choices, `[[`, character(1), "position")
    for (side in rownames(sizes)) {
      rows <- which(sides == side)
      if (!length(rows)) next
      key <- if (!is.null(side_sizes)) paste(side,
        paste(rows, index[rows], sep = ":", collapse = "/"), sep = "/")
      size <- if (!is.null(key)) side_sizes[[key]]
      if (is.null(size)) {
        size <- ggchord_guide_size(collection$package_box(
          lapply(choices[rows], `[[`, "grob"), side, theme))
        if (!is.null(key)) side_sizes[[key]] <- size
      }
      sizes[side, ] <- size
    }
    remaining <- canvas-c(sum(sizes[c("left","right"),"width"]),sum(sizes[c("top","bottom"),"height"]))
    overflow <- sum(pmax(sizes[,1]/canvas[1]-1,0))+sum(pmax(sizes[,2]/canvas[2]-1,0))+
      sum(pmax(.4-remaining/canvas,0))
    extra <- if (is.null(evaluate)) list(penalty = 0, feasible = TRUE) else evaluate(sizes)
    list(score=overflow*1e4+extra$penalty+sum(vapply(choices,`[[`,numeric(1),"change"))*.01+
        sum(vapply(choices,`[[`,logical(1),"crowded"))*.1+
        sum(sizes[,1]*sizes[,2])/prod(canvas)*.001,
      budget_ok=overflow<=1e-10 && extra$feasible,remaining=remaining)
  }
  # Bounded deterministic beam: joint candidates compete across all visible
  # guides. Preserve trained ordering, labels, keys and scale semantics.
  beam <- if (!is.null(candidate_cache) && is.null(evaluate) &&
      !is.null(candidate_cache$sig) && identical(candidate_cache$sig, cache_sig) &&
      !is.null(candidate_cache$beam)) {
    candidate_cache$beam
  } else {
    beam_k <- if (ggchord_opt("opt_guide_pruning", TRUE)) 8L else 16L
    b <- list(list(choices=list(),index=integer(),score=0))
    for (i in seq_along(candidates)) {
      next_beam <- list()
      for (state in b) for (j in seq_along(candidates[[i]])) {
        chosen <- c(state$choices,list(candidates[[i]][[j]]))
        index <- c(state$index, j)
        evaluation <- score(chosen, index)
        next_beam[[length(next_beam)+1L]] <- list(choices=chosen,index=index,score=evaluation$score)
      }
      ordering <- order(vapply(next_beam,`[[`,numeric(1),"score"))
      b <- next_beam[head(ordering, beam_k)]
    }
    if (!is.null(candidate_cache) && is.null(evaluate)) {
      candidate_cache$beam <- b
      candidate_cache$side_sizes <- side_sizes
    }
    b
  }
  if (!is.null(candidate_cache) && is.null(evaluate) && !is.null(candidate_cache$side_sizes)) {
    side_sizes <- candidate_cache$side_sizes
  }
  winner <- NULL
  # Diversify finalists by (position, direction) and score with frame_only gtables
  # so a cramped primary side does not trigger false insufficient_space.
  seen_orient <- character()
  finalist_indices <- integer()
  max_finalists <- if (ggchord_opt("opt_guide_pruning", TRUE)) 4L else length(beam)
  for (bi in seq_along(beam)) {
    key_o <- paste(vapply(beam[[bi]]$choices, function(ch) paste(ch$position, ch$direction, sep = ":"), character(1)), collapse = "|")
    if (!(key_o %in% seen_orient) || length(finalist_indices) < 2L) {
      seen_orient <- c(seen_orient, key_o)
      finalist_indices <- c(finalist_indices, bi)
    }
    if (length(finalist_indices) >= max_finalists) break
  }
  for (bi in finalist_indices) {
    state <- beam[[bi]]
    # The beam is sorted. Measurement can only add a penalty, and ties
    # belong to the earlier state, as in which.min().
    if (native_guides && !is.null(winner) && winner$feasible && state$score >= winner$score) break
    trial <- built
    trial$plot$guides <- ggproto(NULL,collection)
    trial$plot$guides$guides <- guides
    trial$plot$guides$params <- setNames(lapply(state$choices,`[[`,"params"),names(params))
    table <- ggchord_base_gtable(trial, frame_only = TRUE)
    bounds <- ggchord_guide_bounds(table,canvas)
    panel <- ggchord_panel_context(table,trial)
    evaluation <- score(state$choices, state$index)
    feasible <- evaluation$budget_ok && !any(bounds$overflow) && identical(panel$status,"measured")
    final_score <- state$score + if (feasible) 0 else 1e6
    if (is.null(winner) || final_score < winner$score) {
      winner <- list(built=trial,table=NULL,choices=state$choices,index=state$index,
        bounds=bounds,feasible=feasible,score=final_score)
    }
    if (feasible && native_guides) break
  }
  if (!is.null(winner) && is.null(winner$table)) {
    winner$table <- ggchord_base_gtable(winner$built)
  }
  rows <- lapply(seq_along(winner$choices),function(i) {
    choice <- winner$choices[[i]]; p <- choice$params
    discrete <- choice$known && !inherits(guides[[i]], "GuideColourbar")
    grid <- if (discrete) guides[[i]]$setup_params(p) else list()
    data.frame(aesthetic=paste(p$aesthetic,collapse=","),title=paste(p$title,collapse=" "),
      type=if(inherits(guides[[i]],"GuideColourbar")) "continuous" else
        if(choice$known) "discrete" else "custom",
      requested_position=choice$requested_position,final_position=choice$position,direction=choice$direction,
      rows=grid$nrow %||% NA_integer_,columns=grid$ncol %||% NA_integer_,
      n_items=nrow(p$key),width_mm=unname(choice$size[1]),height_mm=unname(choice$size[2]),
      position_locked=!is.null(choice$locks$position),direction_locked=!is.null(choice$locks$direction),
      grid_locked=!is.null(choice$locks$nrow)||!is.null(choice$locks$ncol),
      candidate_count=length(candidates[[i]]),selected_candidate=winner$index[i],
      reason=if(!choice$known) "custom_guide_preserved" else if(!winner$feasible)
        "constraints_exceed_space" else if(choice$change==0) "requested_layout_fits" else "joint_space_budget")
  })
  list(built=winner$built,table=winner$table,report=list(
    status=if(winner$feasible) "feasible" else "insufficient_space",
    guides=ggchord_rbind_fill(rows),bounds=winner$bounds,
    canvas_mm=canvas,minimum_panel_fraction=.4,
    candidate_sizes=lapply(candidates,function(items) do.call(rbind,lapply(items,function(x)
      data.frame(position=x$position,direction=x$direction,
        width_mm=unname(x$size[1]),height_mm=unname(x$size[2])))))))
}
ggchord_geometry_guides <- function(parent, explicit, composite, explicit_aes) {
  force(parent)
  force(explicit)
  force(composite)
  force(explicit_aes)
  ggproto(NULL, parent,
    build = function(self, scales, layers, labels, layer_data, theme = NULL) {
      guides <- if (composite) ggproto(NULL, self,
        ggchord_legend_columns = ggchord_legend_columns(layers, layer_data)) else self
      ggproto_parent(parent, guides)$build(scales, layers, labels, layer_data, theme)
    },
    train = function(self, scales, labels) {
      if (composite) {
        # Guides$build repeats each scale once per aesthetic in registry order.
        # Record that identity before native merge, including multi-channel scales.
        first <- vapply(scales, function(scale) scale$aesthetics[1L], character(1))
        source <- cumsum(self$aesthetics == first)
        self$ggchord_key_sources <- split(source, self$aesthetics)
        self$ggchord_discrete_aes <- self$aesthetics[vapply(scales,
          function(scale) scale$is_discrete(), logical(1))]
      }
      ggproto_parent(parent, self)$train(scales, labels)
      params <- self$params
      if (composite) {
        automatic <- setdiff(self$ggchord_discrete_aes, explicit_aes)
        # GuideLegend keeps only one .value column after merge. Remember
        # each scale's own ordered breaks before that information is lost.
        defaults <- Filter(function(p) length(p$aesthetic) == 1L &&
          p$aesthetic %in% automatic && !is.null(p$key$.value), params)
        self$ggchord_default_key_breaks <- setNames(lapply(defaults, ggchord_legend_breaks),
          vapply(defaults, `[[`, character(1), "aesthetic"))
      }
      groups <- split(seq_along(params), vapply(params, function(p)
        paste(p$order, p$hash), character(1)))
      shared <- character()
      for (rows in groups) {
        if (length(rows) < 2L) next
        group <- params[rows]
        scoped <- any(vapply(group, function(p)
          any(startsWith(p$aesthetic, "ggchord_scope_")), logical(1)))
        palettes <- if (scoped) lapply(group, ggchord_legend_palette)
        coloured <- which(lengths(palettes) > 0L)
        split_palettes <- length(unique(palettes[coloured])) > 1L
        # Keep ambiguous sets of independently scoped palette guides separate.
        pair <- if (composite && (!split_palettes || length(coloured) == 2L))
          ggchord_legend_shared_category(group, self$guides[rows],
            self$ggchord_legend_columns, self$ggchord_discrete_aes)
        shared <- c(shared, pair)
        if (split_palettes) for (i in coloured) {
          p <- group[[i]]
          suffix <- if (length(p$aesthetic) == 1L && p$aesthetic %in% names(pair)) {
            paste0("category_", pair[[p$aesthetic]])
          } else rlang::hash(palettes[[i]])
          params[[rows[i]]]$hash <- paste0(p$hash, "_", suffix)
        }
      }
      self$ggchord_shared_categories <- shared
      self$params <- params
    },
    process_layers = function(self, layers, data = NULL, theme = NULL) {
      originals <- self$guides
      roles <- if (composite) vapply(layers, ggchord_legend_role, character(1))
      if (any(nzchar(roles))) for (i in seq_along(originals)) {
        guide <- originals[[i]]
        if (!identical(class(guide)[1L], "GuideLegend") ||
            !all(self$params[[i]]$aesthetic %in% self$ggchord_discrete_aes)) next
        self$guides[[i]] <- ggchord_composite_guide(guide, self$ggchord_key_sources,
          explicit, self$ggchord_default_key_breaks, self$ggchord_shared_categories)
      }
      ggproto_parent(parent, self)$process_layers(layers, data, theme)
      for (i in seq_along(self$params)) {
        if (isTRUE(self$params[[i]]$ggchord_composite)) next
        self$guides[[i]] <- originals[[names(self$guides)[i]]]
        if (inherits(self$guides[[i]], "GuideLegend")) {
          self$params[[i]]$decor <- ggchord_legend_separate_keys(self$params[[i]]$decor)
        }
      }
    })
}

# The native legend hash includes title and labels but omits mapped colours.
ggchord_legend_palette <- function(params) {
  aesthetic <- grep("(^|_)(colou?r|fill(_from|_to)?)$", params$aesthetic, value = TRUE)
  if (!length(aesthetic)) return(NULL)
  colours <- params$key[[aesthetic[1L]]]
  if (!length(colours)) return(NULL)
  rgba <- function(x) if (length(x)) unname(grDevices::col2rgb(x, alpha = TRUE))
  list(breaks = rgba(colours), ramp = if (is.list(params$decor)) rgba(params$decor$colour))
}

ggchord_legend_separate_keys <- function(decor) {
  if (length(decor) < 2L || !all(vapply(decor, function(x)
    is.list(x) && is.function(x$draw_key) && !is.null(x$data$.id), logical(1)))) return(decor)
  # ggplot2 retains a row for each break in each layer, including hidden keys.
  # Give the visible glyphs distinct slots within that one labelled row.
  ids <- decor[[1L]]$data$.id
  active <- vapply(decor, function(x) {
    data <- x$data
    ids %in% data$.id[data$.draw %||% TRUE]
  }, logical(length(ids)))
  active <- matrix(active, nrow = length(ids))
  count <- rowSums(active)
  if (all(count < 2L)) return(decor)
  rank <- integer(length(ids))
  for (i in seq_along(decor)) {
    rank <- rank + active[, i]
    decor[[i]]$draw_key <- ggchord_legend_place_key(decor[[i]]$draw_key, ids, rank, count)
  }
  decor
}

ggchord_legend_place_key <- function(draw, ids, rank, count) {
  force(draw); force(ids); force(rank); force(count)
  function(data, params, size) {
    glyph <- draw(data, params, size)
    row <- match(data$.id, ids)
    if (length(row) != 1L || is.na(row) || count[row] < 2L) return(glyph)
    n <- count[row]
    key <- grobTree(glyph, vp = viewport(y = 1 - (rank[row] - .5) / n,
      height = unit(1 / n, "npc"), clip = "on"))
    attr(key, "width") <- attr(glyph, "width")
    attr(key, "height") <- max(.38, attr(glyph, "height"), rep_len(size, 2L)[2L] / 10) * n
    key
  }
}
