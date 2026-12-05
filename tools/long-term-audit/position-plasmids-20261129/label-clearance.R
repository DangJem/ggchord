# Rscript --vanilla tools/long-term-audit/position-plasmids-20261129/label-clearance.R RDS_DIRECTORY OUTPUT.csv [MAP_SLUG ...]
# Save one row per attached text in OUTPUT.csv and an accompanying
# OUTPUT-summary.csv with per-map and pooled measures. All lengths are mm.
# Exterior spacing uses the painted text/frame footprint and the outer edge
# of the sequence ring. Interior spacing uses the closest point on any of
# the label's own source polygons, including tiny interval markers. Labels
# printed on their feature bodies are excluded from both spacing measures.
# The one-pixel screen test uses the PNG's native dpi and projects each elbow
# onto both segments of every other external route. Exclude contacts at the
# start and end of those segments (0.25 mm), so the count describes apparent
# intermediate joins. It is a proximity measure, independent of crossings.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
manifest <- jsonlite::read_json("tools/long-term-audit/position-plasmids-20261129/manifest.json")
if ("readme" %in% args[-(1:2)])
  manifest <- c(manifest, list(list(slug = "readme", dpi = 144)))
if (length(args) > 2L) manifest <- Filter(function(m) m$slug %in% args[-(1:2)], manifest)
norm <- function(x,y) sqrt(x*x + y*y)

# Distance from an actual printed rectangle to the filled source outline.
# Work in the coordinate system of each glyph. Segment clipping catches
# crossing edges even when all the corners are outside the other shape.
to_shape <- function(x,y,b) {
  u <- (x-b$cx)*cos(b$angle)+(y-b$cy)*sin(b$angle)
  v <- -(x-b$cx)*sin(b$angle)+(y-b$cy)*cos(b$angle)
  hw <- b$ow/2; hh <- b$oh/2
  vertex <- norm(pmax(abs(u)-hw,0),pmax(abs(v)-hh,0))
  edge <- c(seq_along(u)[-1],1L); du <- u[edge]-u; dv <- v[edge]-v
  crossed <- (v>0)!=(v[edge]>0)
  if (sum(u[crossed] - v[crossed]*du[crossed]/dv[crossed] > 0) %% 2L ||
      min(vertex)==0) return(0)
  clip_axis <- function(coord,delta,half) {
    lo <- (-half-coord)/delta; hi <- (half-coord)/delta
    fixed <- abs(delta)<1e-12
    lo[fixed] <- ifelse(abs(coord[fixed])>half,Inf,-Inf)
    hi[fixed] <- Inf
    list(lo=pmin(lo,hi),hi=pmax(lo,hi))
  }
  a <- clip_axis(u,du,hw); z <- clip_axis(v,dv,hh)
  if (any(pmax(0,a$lo,z$lo)<=pmin(1,a$hi,z$hi))) return(0)
  corners <- expand.grid(x=c(-hw,hw),y=c(-hh,hh))
  min(vertex, vapply(seq_len(nrow(corners)),function(k) {
    dx <- corners$x[k]-u; dy <- corners$y[k]-v
    along <- pmin(1,pmax(0,(dx*du+dy*dv)/pmax(du*du+dv*dv,1e-20)))
    min(norm(dx-along*du,dy-along*dv))
  }, numeric(1)))
}

measure <- function(case) {
  layout <- readRDS(file.path(args[1],paste0(case$slug,".rds")))
  scale <- unname(layout$render_context$units_per_mm)
  stopifnot(abs(scale[1]-scale[2]) < 1e-7, layout$render_context$status=="measured")
  geom <- dplyr::bind_rows(lapply(layout$layer_geometry,`[[`,"domain_label"))
  pos <- layout$annotation_positions
  labels <- geom[geom$.component=="text",,drop=FALSE]
  labels$region <- pos$selected_region[match(labels$request_id,pos$request_id)]
  lines <- geom[geom$.component=="leader",,drop=FALSE]
  paths <- split(lines,lines$request_id)
  outer <- lines[lines$request_id %in% labels$request_id[labels$region=="outside"],,drop=FALSE]
  attachments <- pos$leader_attachment[match(unique(outer$request_id), pos$request_id)]
  direction <- vapply(attachments, function(pt) atan2(pt$y/scale[2],pt$x/scale[1]), numeric(1))
  neighbours <- vapply(direction, function(a)
    sum(abs(atan2(sin(direction - a), cos(direction - a))) <= pi/18) - 1L, integer(1))
  names(neighbours) <- unique(outer$request_id)
  ax <- outer$x/scale[1]; ay <- outer$y/scale[2]
  dx <- (outer$xend-outer$x)/scale[1]; dy <- (outer$yend-outer$y)/scale[2]
  lengths <- norm(dx,dy)
  ring <- layout$backbone_bounds$outer[1]/scale[1]
  body <- layout$layer_geometry$annotations$gene_poly
  body <- body[body$.component %in% c("polygon","interval_marker"),,drop=FALSE]
  grouped <- split(body,body$feature_id)
  # The audit recipes use 0.18 ggplot2 polygon linewidth throughout.
  half_stroke <- .18 * ggplot2::.pt * 25.4 / 96 / 2
  result <- lapply(which(labels$region %in% c("inside","outside")),function(i) {
    row <- labels[i,,drop=FALSE]
    box <- row$.label_boxes[[1]]; glyph <- row$.label_glyphs[[1]]
    anchor <- if (NROW(glyph)==nrow(box)) cbind(glyph$text_x,glyph$text_y) else cbind(row$x,row$y)
    box$cx <- (box$cx-box$x)*25.4 + anchor[,1]/scale[1]
    box$cy <- (box$cy-box$y)*25.4 + anchor[,2]/scale[2]
    border <- if (row$.label_renderer %in% "box") .47 else 0
    box$ow <- box$w*25.4 + 2*border; box$oh <- box$h*25.4 + 2*border
    radial_x <- abs(box$cx*cos(box$angle)+box$cy*sin(box$angle))
    radial_y <- abs(-box$cx*sin(box$angle)+box$cy*cos(box$angle))
    closest <- min(norm(pmax(radial_x-box$ow/2,0),pmax(radial_y-box$oh/2,0)))
    leg <- paths[[row$request_id]]
    stem <- tail_mm <- other_mm <- gap <- NA_real_
    if (NROW(leg)==2L) {
      stem <- norm(leg$xend[1]-leg$x[1],leg$yend[1]-leg$y[1])/scale[1]
      tail_mm <- norm(leg$xend[2]-leg$x[2],leg$yend[2]-leg$y[2])/scale[1]
      if (row$region=="outside") {
        px <- leg$xend[1]/scale[1]-ax; py <- leg$yend[1]/scale[2]-ay
        along <- (px*dx+py*dy)/lengths
        keep <- is.finite(along) & outer$request_id!=row$request_id &
          along>.25 & lengths-along>.25
        if (any(keep)) other_mm <- min(norm(px[keep]-dx[keep]*along[keep]/lengths[keep],
          py[keep]-dy[keep]*along[keep]/lengths[keep]))
      }
    }
    if (row$region=="inside" && row$anchor_layer %in% "annotations") {
      # A collected label shares a source attachment among its member records.
      ix <- match(row$request_id,pos$request_id)
      at <- pos$leader_attachment[[ix]]
      same <- vapply(pos$leader_attachment,function(v)
        length(v$x)==1L && identical(c(v$x,v$y),c(at$x,at$y)), logical(1))
      ids <- unique(c(row$feature_id,pos$entity_id[same & pos$anchor_owner %in% "annotations"]))
      shapes <- unlist(lapply(grouped[intersect(ids,names(grouped))],function(b) split(b,b$group)),recursive=FALSE)
      if(length(shapes)) gap <- max(0, min(vapply(shapes,function(s) {
        min(vapply(seq_len(nrow(box)), function(j) to_shape(s$x/scale[1],s$y/scale[2],box[j,]), numeric(1)))
      }, numeric(1)))-half_stroke)
    }
    data.frame(slug=case$slug,request_id=row$request_id,label=row$label,region=row$region,
      segments=NROW(leg),first_mm=stem,second_mm=tail_mm,ratio=stem/tail_mm,
      outside_text_ring_mm=if(row$region=="outside") closest-ring else NA_real_,
      neighbours_within_10_degrees=unname(neighbours[row$request_id]),
      inside_text_body_mm=gap,elbow_to_other_segment_mm=other_mm,
      elbow_within_one_pixel=is.finite(other_mm) && other_mm < 25.4/case$dpi)
  })
  dplyr::bind_rows(result)
}
stopifnot(length(manifest)>0L)
detail <- dplyr::bind_rows(lapply(manifest,measure))
write.csv(detail,args[2],row.names=FALSE,na="")

summarize <- function(rows) {
  outer <- rows[rows$region=="outside",,drop=FALSE]
  inner <- rows[rows$region=="inside",,drop=FALSE]
  q <- function(x,p) if (any(is.finite(x))) unname(quantile(x,p,na.rm=TRUE)) else NA_real_
  data.frame(outside=nrow(outer),inside=nrow(inner),exterior_two_segments=sum(outer$segments==2L),
    exterior_first_longer=sum(outer$ratio>1,na.rm=TRUE),
    exterior_first_over_twice_last=sum(outer$ratio>2,na.rm=TRUE),
    max_first_to_last=q(outer$ratio,1),
    elbows_within_one_pixel_of_other_route=sum(outer$elbow_within_one_pixel),
    min_outside_ring_mm=q(outer$outside_text_ring_mm,0),
    p10_outside_ring_mm=q(outer$outside_text_ring_mm,.1),
    median_outside_ring_mm=q(outer$outside_text_ring_mm,.5),
    sparse_median_mm=q(outer$outside_text_ring_mm[outer$neighbours_within_10_degrees <= 1L],.5),
    dense_median_mm=q(outer$outside_text_ring_mm[outer$neighbours_within_10_degrees >= 6L],.5),
    measured_inside_bodies=sum(is.finite(inner$inside_text_body_mm)),
    min_inside_own_body_mm=q(inner$inside_text_body_mm,0),
    p10_inside_own_body_mm=q(inner$inside_text_body_mm,.1),
    median_inside_own_body_mm=q(inner$inside_text_body_mm,.5))
}
groups <- c(split(detail,detail$slug),list(ALL=detail))
summary <- dplyr::bind_rows(lapply(groups,summarize),.id="slug")
write.csv(summary,paste0(tools::file_path_sans_ext(args[2]),"-summary.csv"),row.names=FALSE,na="")
