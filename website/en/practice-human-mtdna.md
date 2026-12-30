How do you render a compact circular organelle genome that preserves heavy-strand (`+`) versus light-strand (`-`) gene layout, dense transfer RNAs, and an origin-crossing control region (`D-loop`) without breaking circular coordinate topology? This **R1** practice case draws the official human mitochondrial revised Cambridge Reference Sequence (**rCRS**, `NC_012920.1`, `16,569 bp`, NCBI RefSeq Public Domain).

{{figure:practice-human-mtdna}}

## Source NCBI RefSeq coordinates and origin-crossing D-loop {#inputs}

The bundled table `inst/extdata/practice/human_rcrs_mtdna.tsv` parses all `37` canonical human mitochondrial genes (`13` protein-coding CDS, `2` rRNA, `22` tRNA) plus the two boundary halves of the origin-crossing `D-loop` (`16,024–16,569 bp` and `1–576 bp`) directly from the NCBI RefSeq `NC_012920.1` feature table in 1-based closed `bp`.

{{step:practice-human-mtdna:inputs}}

## Stranded respiratory-complex arrows and tRNA ring {#plot}

On `coord_circular(start_angle = 0, direction = "clockwise", fit = "labels")`, `geom_seq_region()` highlights the origin-crossing gold `D-loop` at 12 o'clock, `geom_gene()` with `position_lanes_strand()` places heavy-strand (`+`) genes outside and light-strand (`-`, `ND6`) inside coloured by respiratory complex, and `geom_feature()` draws all `22` `tRNA` blocks cleanly along the backbone.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (verbatim NCBI RefSeq `NC_012920.1` feature coordinates, US Government Public Domain; Andrews et al., *Nature Genetics* 1999).
- **Coordinate domain**: Circular 1-based closed `bp` (`1..16,569 bp`).
- **Related guides**: [Circular maps](circular.md), [Circular intervals](circular-intervals.md), and [Plasmid map cases](plasmid-catalog.md).

## Complete code and figure {#complete}

{{example:practice-human-mtdna}}
