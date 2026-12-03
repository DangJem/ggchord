A source sequence can provide observed letters at a locus. An existing alignment can additionally preserve its gap columns. Use those observations when a detail needs more evidence than an interval boundary.

## Register the character-to-source correspondence {#register}

The bundled detail table contains source-positioned bases on OQ646790.1. Take its first 24 rows, map each symbol to its alignment column and use `register_ggchord_alignment()` to attach the recorded source coordinates to the character plot. In this window the first three symbols are A, T and G at positions 11,006–11,008.

## Read eight actual bases in the detail {#zoom}

Select alignment columns 9–16, recover their source bounds and request `level = "residue"`. The lower panel enlarges 11,014–11,021 bp. Read ATCCAAGG from the boxes and trace them back to the same eight positions in the upper row.

{{example:fusion-character-window}}

## Decide what to show at export size {#fit}

With `level = "auto"`, the available characters and their measured size help select the detail level. A smaller panel can return to a feature window. A gap occupies an alignment column but has no source residue. A wrapped row has its own display instance. Follow [residue positions](residue-positions.md) to query a specific copy, or trace [the six-panel case](case-fusion.md) from the genome overview to the final base window.
