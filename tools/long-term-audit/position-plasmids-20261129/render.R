# Explicit thirteen-map quality experiment, outside the default test suite.
# Run from the repository root; optional arguments: phase[,phase] and manifest IDs.
# The perimeter phase draws the same current recipe with the alternative exterior layout.
# before/ and matched/ are archived observations of d0750da8; do not overwrite them.
args <- commandArgs(TRUE)
variants <- if(length(args)) strsplit(args[[1L]],',',fixed=TRUE)[[1L]] else c('after','matched-after')
chosen <- if(length(args)>1L) args[-1L] else character()
pkgload::load_all(quiet=TRUE,helpers=FALSE,export_all=FALSE)
library(ggplot2)
root <- Sys.getenv('GGCHORD_PLASMID_AUDIT', 'tools/long-term-audit/position-plasmids-20261129')
manifest <- jsonlite::read_json(file.path(root,'manifest.json'),simplifyVector=FALSE)
current <- new.env(); sys.source('examples/flagship-circular.R',current)
matched <- lapply(manifest,function(case) {
  s <- paste(readLines(file.path(root,'recipes',if(case$id=='map-tripz') 'map-tripz.R' else 'case-circular.R')),collapse='\n')
  s <- sub('position_feature_stack\\(\\s*spacing = 1.3, direction = "negative", order = "priority"\\s*\\)',
    'position_plasmid_inside(lane_gap = 1.3, order = "priority")',s,perl=TRUE)
  s <- gsub('position_offset(0)','position_feature_offset(0)',s,fixed=TRUE)
  s <- sub('size = if (overview) 3.6 else 3.0,','size = if (overview) 3.6 else 3.0,\n      outer_size = if (overview) NULL else 3.3,',s,fixed=TRUE)
  s <- sub('offset = if (overview) 3 else 0, fit = "none",\n        outer_size = if (overview) NULL else 3.3','offset = if (overview) 3 else 0, fit = "none"',s,fixed=TRUE)
  s <- sub('arrangement = "local", side = if (overview) "positive" else "both",',
    'region = "on_feature", fallback = c("inside", "outside"),\n        arrangement = "local", side = if (overview) "positive" else "both",',s,fixed=TRUE)
  s <- gsub('arrangement = "local", orientation = "horizontal", side = "positive",',
    'region = "outside", arrangement = "local", orientation = "horizontal", side = "positive",',s,fixed=TRUE)
  env <- new.env(); eval(parse(text=s),env);env
})
cat('Loaded current package source and both explicit recipe families\n');flush.console()
for(variant in variants) {
  out <- file.path(root,variant);dir.create(out,showWarnings=FALSE,recursive=TRUE)
  results <- list()
  for(i in seq_along(manifest)) {
    case<-manifest[[i]]; if(length(chosen) && !case$id %in% chosen) next; reference<-flagship_circular_example$references[[case$ref]]
    warnings<-character();start<-proc.time()[['elapsed']]
    path<-file.path(out,case$slug)
    res<-tryCatch(withCallingHandlers({
      env <- if(startsWith(variant,'matched')) matched[[i]] else current
      outside_features <- if(!startsWith(variant,'matched') && variant!='before' && case$ref=='pTRIPZ') reference$features$feature_id[reference$features$label=='tet operator'] else character()
      args <- list(reference)
      if (!startsWith(variant, 'matched') && variant != 'before')
        args$outside_features <- outside_features
      if (variant == 'same-width') args$feature_linewidth <- .27
      p<-do.call(env$draw_reference_map,args)+
        layout_annotations(scenario='plasmid',on_failure='warn',
          outside=if (variant == 'perimeter') 'perimeter' else NULL)
      ragg::agg_png(paste0(path,'.png'),case$width,case$height,units='in',res=case$dpi,background=case$background)
      t<-ggplot_gtable(ggplot_build(p));grid::grid.newpage();grid::grid.draw(t)
      l<-attr(t,'ggchord_render_layout');grDevices::dev.off()
      saveRDS(l,paste0(path,'.rds'))
      a<-l$annotation_positions;b<-l$body_positions
      write.csv(a[vapply(a,is.atomic,logical(1))],paste0(path,'-labels.csv'),row.names=FALSE)
      write.csv(b[vapply(b,is.atomic,logical(1))],paste0(path,'-bodies.csv'),row.names=FALSE)
      lines<-ggchord:::ggchord_rbind_fill(lapply(l$layer_geometry,function(g){d<-g$domain_label;if(NROW(d))d[d$.component=='leader',,drop=FALSE]}))
      crossings<-if(NROW(lines))nrow(ggchord:::ggchord_crossing_leader_pairs(
        data.frame(x1=lines$x,y1=lines$y,x2=lines$xend,y2=lines$yend),match(lines$request_id,unique(lines$request_id)))) else 0
      list(error=NULL,status=as.list(table(a$status)),regions=as.list(table(a$selected_region)),
        body_units=NROW(b),lanes=max(b$position_lane,na.rm=TRUE),
        radius_mm=l$backbone_bounds$center/l$render_context$units_per_mm[1],
        measured=l$render_context$status,converged=l$render_context$converged,
        crossings=crossings,text_crossings=if(NROW(lines))length(unique(lines$request_id[lines$.leader_crosses_text %in% TRUE])) else 0)
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
    error=function(e){if(grDevices::dev.cur()>1)try(grDevices::dev.off(),silent=TRUE);list(error=conditionMessage(e))})
    res$seconds<-proc.time()[['elapsed']]-start;res$warnings<-unique(warnings)
    results[[case$ref]]<-res
    jsonlite::write_json(results,file.path(out,'summary.json'),pretty=TRUE,auto_unbox=TRUE,null='null')
    cat(variant,case$ref,jsonlite::toJSON(res,auto_unbox=TRUE,null='null'),'\n');flush.console()
  }
}
