# Rscript --vanilla compare.R BEFORE_OUTPUT AFTER_OUTPUT REPORT_DIRECTORY
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
sides <- setNames(args[1:2], c("before","after"))
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
cases <- c("arrows-small","arrows","dense","edges")
raw <- do.call(rbind, lapply(names(sides),function(side) {
  files <- list.files(sides[[side]],pattern="[.]csv$",full.names=TRUE)
  do.call(rbind,lapply(files,function(f) data.frame(version=side,read.csv(f))))
}))
checks <- do.call(rbind, lapply(cases,function(case) {
  rows <- raw[raw$case==case,]
  ids <- split(rows$id,rows$version)
  stopifnot(setequal(ids$before,ids$after))
  export <- lapply(sides,function(d) readRDS(file.path(d,paste0(case,"-1-export.rds"))))
  same_export <- identical(export$before,export$after)
  hash <- vapply(export,digest::digest,"",algo="sha256",serializeVersion=2)
  stopifnot(same_export,hash[1]==hash[2])
  checks <- lapply(ids$before,function(id) {
    stem <- file.path(sides,paste0(case,"-",id))
    geometry <- lapply(paste0(stem,"-geometry.rds"),readRDS)
    pngs <- lapply(paste0(stem,".png"),png::readPNG,native=TRUE)
    same_geometry <- identical(geometry[[1]],geometry[[2]])
    same_raster <- identical(pngs[[1]],pngs[[2]])
    stopifnot(same_geometry,same_raster)
    data.frame(case, id, public_position_rows=nrow(export$before$position),
      public_text_rows=nrow(export$before$geometry$text), width_px=ncol(pngs[[1]]),
      height_px=nrow(pngs[[1]]), same_geometry, same_raster, same_export,
      export_sha256=unname(hash[1]))
  })
  do.call(rbind,checks)
}))
write.csv(raw,file.path(args[3],"plots.csv"),row.names=FALSE)
write.csv(checks,file.path(args[3],"equivalence.csv"),row.names=FALSE)
print(aggregate(cbind(total,build,gtable)~version+case,raw,median))
