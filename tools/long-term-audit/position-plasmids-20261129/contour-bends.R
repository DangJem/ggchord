# Rscript --vanilla tools/long-term-audit/position-plasmids-20261129/contour-bends.R RDS_DIRECTORY OUTPUT_PREFIX [MAP_SLUG ...]
# Audit final drawn polylines and actual printed text footprints, without running the solver.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
suppressPackageStartupMessages(pkgload::load_all(quiet = TRUE, helpers = FALSE, export_all = FALSE))
manifest <- jsonlite::read_json('tools/long-term-audit/position-plasmids-20261129/manifest.json')
if ('readme' %in% args[-(1:2)])
  manifest <- c(manifest, list(list(ref='pETDuet-1', slug='readme', width=16.5, height=8, dpi=144)))
if (length(args) > 2L) manifest <- Filter(function(case) case$slug %in% args[-(1:2)], manifest)
stopifnot(length(manifest) > 0)
length2d <- function(x, y) sqrt(x*x + y*y)
bind <- dplyr::bind_rows
metric <- function(x, which) if (length(x)) which(x, na.rm = TRUE) else NA_real_

# Final angles and positions of arc letters are in native panel coordinates;
# prepared box widths and offsets are in inches on the output device.
painted <- function(x, scale) {
  box <- x$.label_boxes[[1L]]
  if (!NROW(box)) stop('No measured footprint for ', x$request_id)
  glyph <- x$.label_glyphs[[1L]]
  anchors <- if (NROW(glyph) == nrow(box)) cbind(glyph$text_x, glyph$text_y) else cbind(x$x, x$y)
  box$cx <- (box$cx - box$x)*25.4 + anchors[, 1L]/scale[1L]
  box$cy <- (box$cy - box$y)*25.4 + anchors[, 2L]/scale[2L]
  edge <- if (x$.label_renderer %in% 'box') .47 else 0
  box$ow <- box$w * 25.4 + 2*edge
  box$oh <- box$h * 25.4 + 2*edge
  box$request_id <- x$request_id
  box
}

edge_gap <- function(box, x, y) {
  dx <- x - box$cx; dy <- y - box$cy
  u <- abs(cos(box$angle)*dx + sin(box$angle)*dy) - box$ow/2
  v <- abs(-sin(box$angle)*dx + cos(box$angle)*dy) - box$oh/2
  min(ifelse(u <= 0 & v <= 0, pmax(u,v), length2d(pmax(u,0),pmax(v,0))))
}

analyse <- function(case) {
  l <- readRDS(file.path(args[1L], paste0(case$slug,'.rds')))
  scale <- unname(l$render_context$units_per_mm)
  stopifnot(length(scale) == 2L, all(scale > 0), l$render_context$status == 'measured')
  geom <- bind(lapply(l$layer_geometry,function(g) g$domain_label))
  placed <- l$annotation_positions
  visible <- geom[geom$.component == 'text' & !is.na(geom$label) & nzchar(geom$label),,drop=FALSE]
  stopifnot(!anyDuplicated(visible$request_id))
  boxes <- bind(lapply(seq_len(nrow(visible)),function(i) painted(visible[i,,drop=FALSE], scale)))
  ctx <- l$render_context
  device_file <- tempfile(fileext='.png')
  ragg::agg_png(device_file, width=case$width, height=case$height, units='in', res=case$dpi)
  on.exit({grDevices::dev.off(); unlink(device_file)}, add=TRUE)
  axis <- ggchord:::ggchord_annotation_text_obstacles(list(),l,scale=scale*25.4,clear_axis=TRUE)
  for (k in intersect(c('cx','cy','w','h','ow','oh'),names(axis))) axis[[k]] <- axis[[k]] * 25.4
  pos <- placed[match(visible$request_id,placed$request_id),,drop=FALSE]
  outside <- pos$selected_region %in% 'outside'
  labels <- data.frame(slug=case$slug,request_id=visible$request_id,label=visible$label,region=pos$selected_region,
    allowed=vapply(pos$candidate_regions,paste,character(1L),collapse='/'),reason=pos$fallback_reason,
    x=visible$x,y=visible$y,polar_deg=atan2(visible$y,visible$x)*180/pi,rotation_deg=visible$angle,
    x_page_mm=ctx$panel_bounds_mm[['xmin']]+(visible$x-ctx$x_range[1])/scale[1],
    y_page_mm=ctx$panel_bounds_mm[['ymin']]+(visible$y-ctx$y_range[1])/scale[2])
  segments <- geom[geom$.component == 'leader',,drop=FALSE]
  paths <- data.frame(request_id=segments$request_id, x0=segments$x/scale[1L],y0=segments$y/scale[2L],
    x1=segments$xend/scale[1L],y1=segments$yend/scale[2L])
  paths$len <- with(paths,length2d(x1-x0,y1-y0))
  stopifnot(all(is.finite(paths$len)))
  paths <- paths[paths$len > 1e-7,,drop=FALSE]
  owners <- match(paths$request_id, visible$request_id)
  stopifnot(!anyNA(owners))
  pairs <- ggchord:::ggchord_crossing_leader_pairs(data.frame(x1=paths$x0,y1=paths$y0,
    x2=paths$x1,y2=paths$y1), owners)
  reference <- if (case$slug == 'readme') ggchord::flagship_circular_example$dense else
    ggchord::flagship_circular_example$references[[case$ref]]
  cuts <- reference$sites
  boundary <- dplyr::coalesce(cuts$cut_top, cuts$cut_bottom)
  cut_rows <- which(vapply(pos$source_anchor, function(anchor) identical(anchor$kind, 'site'), logical(1)))
  recorded_members <- unlist(pos$source_members[cut_rows], use.names = FALSE)
  expected_members <- cuts$site_id[!is.na(boundary)]
  mark_layers <- vapply(l$layer_inputs, function(layer) 'restriction_site' %in% names(layer), logical(1))
  ring <- unname(l$sequence_reference$lens[1L])
  per_label <- lapply(which(outside),function(i) {
    tx <- visible[i,,drop=FALSE]; id <- tx$request_id
    p <- placed[match(id,placed$request_id),,drop=FALSE]
    source <- p$source_anchor[[1L]]; anchor <- p$leader_attachment[[1L]]
    line <- paths[owners == i,,drop=FALSE]; n <- nrow(line)
    src <- as.numeric(source$pos); raw <- source$coordinate_type
    source_correct <- NA
    if (i %in% cut_rows) {
      members <- p$source_members[[1L]]
      rows <- match(members, cuts$site_id)
      printed_boundary <- if ('cut_boundary' %in% names(tx)) tx$cut_boundary else tx$boundary
      source_correct <- length(rows) > 0 && !anyNA(rows) && raw == 'interbase' &&
        setequal(members, tx$source_members[[1L]]) && all(cuts$accver[rows] == source$accver) &&
        all(boundary[rows] == src) && printed_boundary == src
    }
    source_x <- p$display_anchor[[1L]]$x/scale[1L]; source_y <- p$display_anchor[[1L]]$y/scale[2L]
    ax <- anchor$x/scale[1L]; ay <- anchor$y/scale[2L]
    n_bends <- 0L; turn <- height <- min_leg <- join_gap <- departure <- ray <- end_gap <- NA_real_
    sx <- sy <- ex <- ey <- NA_real_
    if(n) {
      sx <- line$x0[1]; sy <- line$y0[1]; ex <- line$x1[n]; ey <- line$y1[n]
      dx <- line$x1-line$x0; dy <- line$y1-line$y0
      departure <- (sx*dx[1]+sy*dy[1])/length2d(sx,sy)
      ray <- acos(pmax(-1,pmin(1,departure/line$len[1]))) * 180/pi
      end_gap <- edge_gap(boxes[boxes$request_id==id,,drop=FALSE],ex,ey)
      if(n>1L) {
        a <- seq_len(n-1L); b <- a+1L
        join_gap <- max(length2d(line$x1[a]-line$x0[b],line$y1[a]-line$y0[b]))
        turns <- atan2(abs(dx[a]*dy[b]-dy[a]*dx[b]),dx[a]*dx[b]+dy[a]*dy[b])*180/pi
        turn <- max(turns); n_bends <- sum(turns>1e-5)
        chord <- length2d(ex-sx,ey-sy)
        height <- if(chord>1e-7) max(abs((line$x1[a]-sx)*(ey-sy)-(line$y1[a]-sy)*(ex-sx))/chord) else NA_real_
        min_leg <- min(line$len)
      }
    }
    kind <- if(n==0L) 'none' else if(n==1L) 'straight' else if(n_bends==0L) 'collinear' else
      if(n_bends==1L) 'one_bend' else 'multiple_bends'
    other <- boxes[boxes$request_id != id,,drop=FALSE]
    own_cut_radius <- cut_start_error <- cut_outer_gap <- cut_stem_beyond_outer <- NA_real_
    if (isTRUE(source_correct)) {
      theta <- l$rotation * pi / 180 + l$sequence_reference$orientation[1L] * 2 * pi * (src %% ring) / ring
      radial <- c(cos(theta), sin(theta)) / scale
      center <- l$backbone_bounds$center[1L] * radial
      outer <- l$backbone_bounds$outer[1L] * sqrt(sum(radial^2))
      own_cut_radius <- length2d(source_x - center[1L], source_y - center[2L])
      if (n > 0L) {
        rim <- l$backbone_bounds$outer[1L] * radial
        cut_start_error <- length2d(sx - rim[1L], sy - rim[2L])
        cut_outer_gap <- length2d(sx, sy) - outer
        cut_stem_beyond_outer <- length2d(line$x1[1L], line$y1[1L]) - outer
      }
    }
    data.frame(slug=case$slug, request_id=id, label=tx$label, anchor_owner=p$anchor_owner,
      source_coordinate=src, coordinate_type=raw, source_cut_matches=source_correct,
      cut_start_error_mm = cut_start_error, cut_outer_gap_mm = cut_outer_gap,
      cut_stem_beyond_outer_mm = cut_stem_beyond_outer,
      cut_anchor_error_mm=unname(own_cut_radius), arrangement=p$selected_arrangement, leader_policy=tx$.leader_policy,
      geometry=kind, segments=n, turns=n_bends, turn_deg=turn, elbow_height_mm=height,
      min_leg_mm=min_leg, join_gap_mm=join_gap, first_leg_outward_mm=departure,
      radial_departure_deg=ray, start_x_mm=sx,start_y_mm=sy, elbow_x_mm=if(n>1)line$x1[1] else NA,
      elbow_y_mm=if(n>1)line$y1[1] else NA, end_x_mm=ex,end_y_mm=ey,
      anchor_error_mm=length2d(sx-ax,sy-ay), own_text_edge_gap_mm=end_gap,
      crosses_other_text=n>0 && ggchord:::ggchord_inner_leader_hits(line,other),
      crosses_axis_text=n>0 && ggchord:::ggchord_inner_leader_hits(line,axis),
      crosses_other_leader=any(pairs==i), stringsAsFactors=FALSE)
  })
  detail <- bind(per_label)
  # Follow real source bearings through the origin. Window and tolerance
  # describe this physical comparison and do not constrain the solver.
  eligible <- which(detail$geometry == 'one_bend' & is.finite(detail$start_x_mm))
  source_angle <- atan2(detail$start_y_mm, detail$start_x_mm) * 180 / pi
  ordered <- eligible[order(source_angle[eligible])]
  next_row <- c(tail(ordered, -1L), head(ordered, 1L))
  arc <- (source_angle[next_row] - source_angle[ordered]) %% 360
  keep <- arc > 1e-4 & arc <= 10
  a <- ordered[keep]
  b <- next_row[keep]
  side <- sign(detail$end_x_mm)
  word_y <- labels$y_page_mm[match(detail$request_id, labels$request_id)]
  edge_angle <- atan2(detail$end_y_mm, detail$end_x_mm) * 180 / pi
  edge_radius <- length2d(detail$end_x_mm, detail$end_y_mm)
  adjacent <- data.frame(slug = rep(case$slug, length(a)),
    first = detail$label[a], second = detail$label[b], source_arc_deg = arc[keep],
    edge_arc_deg = (edge_angle[b] - edge_angle[a] + 180) %% 360 - 180,
    reading_step_mm = ifelse(side[a] == side[b], side[b] * (word_y[b] - word_y[a]), NA_real_),
    radius_step_mm = abs(edge_radius[b] - edge_radius[a]))
  regular <- detail$leader_policy %in% 'auto'
  bent <- detail$geometry == 'one_bend'
  summary <- data.frame(slug=case$slug,source_requests=nrow(placed),visible_labels=nrow(visible),
    source_cut_records = length(expected_members), cut_boundaries = length(unique(stats::na.omit(boundary))),
    cut_labels = length(cut_rows), independent_cut_labels = sum(is.na(pos$anchor_owner[cut_rows])),
    cut_mark_layers = sum(mark_layers), cut_mark_geometry_rows = NROW(l$restriction_sites),
    cut_member_errors = length(setdiff(expected_members, recorded_members)) +
      length(setdiff(recorded_members, expected_members)) + sum(duplicated(recorded_members)),
    max_cut_start_error_mm = metric(stats::na.omit(detail$cut_start_error_mm), max),
    min_cut_outer_gap_mm = metric(stats::na.omit(detail$cut_outer_gap_mm), min),
    max_cut_outer_gap_mm = metric(stats::na.omit(detail$cut_outer_gap_mm), max),
    min_cut_stem_beyond_outer_mm = metric(stats::na.omit(detail$cut_stem_beyond_outer_mm), min),
    outside=nrow(detail),auto=sum(regular),explicit=sum(!regular),no_leader=sum(detail$geometry=='none'),
    straight=sum(detail$geometry=='straight'),one_bend=sum(bent),multiple_bends=sum(detail$geometry=='multiple_bends'),
    collinear=sum(detail$geometry=='collinear'),
    elbows_under_0_1_mm=sum(bent & detail$elbow_height_mm<.1,na.rm=TRUE),
    min_turn_deg=metric(detail$turn_deg[bent],min),median_turn_deg=metric(detail$turn_deg[bent],median),
    max_turn_deg=metric(detail$turn_deg[bent],max), min_radial_departure_mm=metric(stats::na.omit(detail$first_leg_outward_mm),min),
    starts_not_outward=sum(detail$first_leg_outward_mm<=1e-7,na.rm=TRUE),source_cut_errors=sum(!detail$source_cut_matches,na.rm=TRUE),
    max_cut_anchor_error_mm=metric(stats::na.omit(detail$cut_anchor_error_mm),max),
    max_attachment_error_mm=metric(stats::na.omit(detail$anchor_error_mm),max),max_join_gap_mm=metric(stats::na.omit(detail$join_gap_mm),max),
    max_own_text_edge_gap_mm=metric(stats::na.omit(detail$own_text_edge_gap_mm),max),
    endpoints_inside_own_text=sum(detail$own_text_edge_gap_mm < -1e-6,na.rm=TRUE),
    outside_leaders_cross_text=sum(detail$crosses_other_text),
    outside_leaders_cross_axis_text=sum(detail$crosses_axis_text),
    outside_intersecting_leader_pairs=sum(outside[pairs[,1]]|outside[pairs[,2]]),
    all_intersecting_leader_pairs=nrow(pairs),
    adjacent_pairs = nrow(adjacent),
    backward_rows = sum(adjacent$reading_step_mm < -.15, na.rm = TRUE),
    backward_angles = sum(adjacent$edge_arc_deg < -.15),
    max_radius_step_mm = metric(adjacent$radius_step_mm, max),
    max_row_step_mm = metric(abs(stats::na.omit(adjacent$reading_step_mm)), max))
  list(detail=detail,summary=summary,labels=labels,adjacent=adjacent)
}
results <- lapply(manifest,analyse)
for (field in c('detail','summary','labels','adjacent')) write.csv(bind(lapply(results,`[[`,field)),
  paste0(args[2L],'-',field,'.csv'),row.names=FALSE,na='')
