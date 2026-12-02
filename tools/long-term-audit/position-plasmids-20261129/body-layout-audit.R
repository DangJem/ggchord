pkgload::load_all(quiet=TRUE,helpers=FALSE)
root <- Sys.getenv("GGCHORD_PLASMID_AUDIT", "tools/long-term-audit/position-plasmids-20261129")
folders <- commandArgs(trailingOnly = TRUE)
if (!length(folders)) folders <- c("old","before","matched","after","matched-after")
# Optional folder=linewidth selects a variant's ggplot2 polygon stroke.
variants <- strsplit(folders, "=", fixed=TRUE)
folders <- vapply(variants, `[[`, "", 1L)
linewidths <- setNames(vapply(variants, function(x) {
  stopifnot(length(x) <= 2L)
  if (length(x) == 2L) as.numeric(x[2L]) else .27
}, numeric(1)), folders)
stopifnot(all(is.finite(linewidths) & linewidths >= 0))
reports <- list()
pairs <- list()
details <- list()
for (folder in folders) for (file in list.files(file.path(root, folder), pattern="[.]rds$",full.names=TRUE)) {
  stroke_mm <- linewidths[[folder]] * ggplot2::.pt * 25.4 / 96
  l <- readRDS(file)
  if (!is.null(l$layout)) l <- l$layout
  g <- l$layer_geometry$annotations$gene_poly
  if (!is.data.frame(g)||!nrow(g)) next
  g <- g[g$.component %in% c("polygon", "point", "interval_marker"), , drop = FALSE]
  if (!nrow(g)) next
  slug <- sub("[.]rds$","",basename(file))
  metric <- l$render_context$units_per_mm
  radius <- sqrt((g$x / metric[1L])^2 + (g$y/metric[2L])^2)
  min_r <- tapply(radius - stroke_mm / 2,g$lane,min)
  max_r <- tapply(radius + stroke_mm / 2,g$lane,max)
  centers <- tapply(-g$normal_offset / mean(metric),g$lane,mean)
  boundary <- l$backbone_bounds$inner[1L]/mean(metric)
  fresh <- data.frame(recipe=folder, id=slug, features=length(unique(g$feature_id)),
    radius_mm=l$backbone_bounds$center[1L]/mean(metric), lanes=length(min_r),
    first_center_mm=centers[1L], inner_backbone_to_fill_outline_mm=boundary-max_r[1L],
    lane_gaps_mm=paste(round(head(min_r,-1)-tail(max_r,-1), 3L), collapse="|"),
    inner_radius_mm=tail(min_r,1L), passes=l$render_context$refinement_passes,
    converged=isTRUE(l$render_context$converged))
  ids <- unique(g$feature_id)
  by_unit <- split(g,factor(g$feature_id, levels=ids))
  contours <- lapply(by_unit, function(d) {
    # An interval and its midpoint marker belong to one source feature.
    # Keep their contours separate when checking them against every other feature.
    parts <- split(d, interaction(d$.component, d$group, drop = TRUE))
    p <- lapply(parts, function(piece) {
      list(xy=as.matrix(piece[c("x","y")]),
        closed=nrow(piece)>2L && !all(piece$.shape_paint %in% "path"),stroke=stroke_mm / 2)
    })
    ggchord_body_footprint(p,metric)
  })
  fill_only <- lapply(contours, function(parts) lapply(parts, function(part) {
    part$bounds <- part$bounds - part$stroke * c(-1,1,-1,1)
    part$stroke <- 0
    part
  }))
  lane <- vapply(by_unit,function(unit)unit$lane[1L],numeric(1))
  flags <- lapply(seq_along(ids), function(i) {
    at <- which(seq_along(lane) > i)
    hit <- at[vapply(at,function(j)ggchord_body_footprints_overlap(contours[[i]],contours[[j]]),logical(1))]
    if (!length(hit)) return(NULL)
    data.frame(recipe=folder,id=slug,lane=unname(lane[i]), other_lane=unname(lane[hit]),
      a=as.character(by_unit[[i]]$label[1]), b=vapply(unname(by_unit[hit]),function(x)as.character(x$label[1]),character(1)),
      fill_contact=vapply(hit,function(j)ggchord_body_footprints_overlap(fill_only[[i]],fill_only[[j]]),logical(1)),
      stringsAsFactors=FALSE)
  })
  pairs[[length(pairs)+1L]] <- do.call(rbind, flags)
  contacts <- do.call(rbind, flags)
  fresh$actual_same_lane_stroke_collisions <- if(NROW(contacts)) sum(contacts$lane == contacts$other_lane) else 0L
  fresh$actual_all_lane_stroke_collisions <- NROW(contacts)
  fresh$actual_fill_collisions <- if(NROW(contacts)) sum(contacts$fill_contact) else 0L
  reports[[length(reports)+1L]] <- fresh
  details[[length(details)+1L]] <- data.frame(recipe=folder,id=slug,entity=names(lane),
    label=vapply(by_unit,function(x) as.character(x$label[1L]), character(1)),
    lane=unname(lane)+(folder=="old"), start=vapply(by_unit,function(x)x$start[1],numeric(1)),
    end=vapply(by_unit,function(x)x$end[1],numeric(1)),
    depth_mm=vapply(by_unit,function(x) -x$normal_offset[1L]/mean(metric),numeric(1)))
}
report <- do.call(rbind,reports)
print(transform(report, radius_mm=round(radius_mm,1), first_center_mm=round(first_center_mm,2),
 inner_backbone_to_fill_outline_mm=round(inner_backbone_to_fill_outline_mm,2), inner_radius_mm=round(inner_radius_mm,1)),
 row.names=FALSE)
write.csv(report, file.path(root,"body-layout-audit.csv"), row.names=FALSE)
write.csv(do.call(rbind,pairs), file.path(root,"body-layout-contour-collisions.csv"),row.names=FALSE)
write.csv(do.call(rbind,details), file.path(root,"body-layout-unit-lanes.csv"),row.names=FALSE)
