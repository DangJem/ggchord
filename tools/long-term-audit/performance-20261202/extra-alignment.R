# From the repository root: Rscript --vanilla tools/long-term-audit/performance-20261202/extra-alignment.R output.csv
# Compare only the coordinate lookup on the same machine and R process.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(pkgload::load_all(quiet = TRUE, helpers = FALSE, export_all = FALSE))
before <- new.env(parent = asNamespace('ggchord'))
base_code <- system2('git', c('show', 'c3ccaf2b:R/data-alignment.R'), stdout = TRUE)
stopifnot(is.null(attr(base_code, 'status')))
# Run the archived lookup algorithm against today's column names in both
# variants. This relabels its fields before timing and leaves its loops intact.
field_names <- c(alignment_column = 'col', source_position = 'pos', symbol = 'letter')
for (old in names(field_names)) {
  base_code <- gsub(paste0('\\b', old, '\\b'), field_names[[old]], base_code)
}
eval(parse(text = base_code), before)
variants <- list(before = before$map_alignment_position, after = map_alignment_position)
compare <- function(cells, query, from = 'source', to = 'alignment', instance = NULL,
                    expect_error = FALSE) {
  run <- function(f) tryCatch(f(cells, query, from = from, to = to, instance = instance),
    error = function(e) conditionMessage(e))
  expected <- run(variants$before)
  stopifnot(is.data.frame(expected) == !expect_error, identical(expected, run(variants$after)))
}

# The fixture contains two display rows for one source, opposite directions,
# and gaps. Focus adds overlapping windows and local position metadata.
meta <- data.frame(accver = c('A:a','B|b'), source_accver = 'shared',
  start = c(10, 12), strand = c('+', '-'), source_length = 50L)
cells <- as_ggchord_alignment(c('A:a' = 'AC-G', 'B|b' = 'A-CT'), alphabet = 'DNA', source_data = meta)
loci <- data.frame(accver = 'shared', start = c(9,11), end = c(11,13), locus_id = c('w:1','w|2'))
refs <- data.frame(accver = 'shared', length = 50L, sequence_unit = 'bp', topology = 'linear')
focused <- focus_ggchord_data(ggchord_data(refs, alignments=list(cells=cells)), loci)$alignments$cells
q <- data.frame(source_accver = c('shared','shared','missing','shared',NA,'shared'),
  pos = c(10,10,10,NA,12,12))
for (table in list(cells, cells[nrow(cells):1L, ], focused, cells[FALSE, ])) {
  for (to in c('source','alignment')) {
    compare(table,q,to=to)
    query <- table[c('accver','col')]
    compare(table, query, from='alignment', to=to)
    compare(table, query[FALSE, ], from='alignment', to=to)
  }
}
compare(cells,q,instance='A:a')
compare(cells,q,instance='missing',expect_error=TRUE)
compare(rbind(cells,cells[1L,]),q,expect_error=TRUE)
compare(cells[FALSE,],q[FALSE,])
cyclic <- as_ggchord_alignment(c(A='A-CG'),alphabet='DNA',circular=TRUE,
  source_data=data.frame(accver='A',source_accver='circle',start=4,strand='+',source_length=5))
compare(cyclic,data.frame(source_accver='circle',pos=c(5,1,5,4,2,NA)))
registered <- register_ggchord_alignment(
  ggplot2::ggplot(cells,ggplot2::aes(col,accver,label=letter)) + geom_alignment(),
  cells)
compare(registered,q)
large_pos <- cells
large_pos$pos <- large_pos$pos + 2^52
q$pos <- q$pos + 2^52
compare(large_pos,q)
row.names(cells) <- paste('custom',seq_len(nrow(cells)))
compare(cells, data.frame(accver=c('A:a','A:a','B|b','missing'), col=c(3L,3L,2L,1L)),
  from='alignment',to='source')
cells$accver <- factor(cells$accver)
compare(cells,data.frame(accver=factor(c('A:a','B|b','A:a')),col=c(3,2,1)),
  from='alignment',to='source')

alignment <- read_aligned_fasta('examples/alignment/opuntia-aligned.fasta', alphabet='DNA')
measure <- function(fun, repeat_count=4L) {
  gc(FALSE)
  start <- proc.time()[['elapsed']]
  for (i in seq_len(repeat_count)) fun()
  1000 * (proc.time()[['elapsed']] - start) / repeat_count
}
rows <- list()
for (n in c(1L, 32L, 160L)) for (from in c('alignment','source')) {
  keys <- if (from=='alignment') c('accver','col') else c('source_accver','pos')
  to <- if (from=='alignment') 'source' else 'alignment'
  query <- alignment[round(seq(1L,nrow(alignment),length.out=n)),keys,drop=FALSE]
  if(n>1L) {query[n-1L,] <- query[1L,];query[[2L]][n] <- 100000L}
  compare(alignment,query,from,to)
  for (i in seq_len(7L)) for (version in if (i %% 2L) c('before','after') else c('after','before')) {
    elapsed <- measure(function() variants[[version]](alignment,query,from=from,to=to))
    rows[[length(rows)+1L]] <- data.frame(cells=nrow(alignment),queries=n,from=from,
      iteration=i,version=version,ms=round(elapsed,3))
  }
}
results <- do.call(rbind,rows)
write.csv(results,args[1L],row.names=FALSE)
print(aggregate(ms~queries+from+version,results,median),row.names=FALSE)
