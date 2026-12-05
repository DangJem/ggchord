A match can tell us that two intervals correspond. What does the DNA actually say at a particular position in one of them? To answer that question, start with the letters themselves and their address. We will draw a row of 24 bases, open a window on eight of them and check exactly what the detail should read.

## Give the excerpt an address {#register}

The first 24 letters of CDS WGH15551.1 come from the positive strand of reference OQ646790.1. Name the short string after the CDS. In the source table, `accver` identifies that string and `source_accver` identifies the complete reference on which it was read. Its first base is 11,006, while the reference continues to 57,367 bp. [See this CDS in the six-panel study](case-fusion.md#inputs).

{{step:fusion-character-window:source}}

Create the compact alignment object. Expand it with `alignment_cells()` to inspect individual positions. Inspect the first three cells. Column 1 is A at source base 11,006; T and G take the next two addresses. Here there are no gaps and the strand is positive, so each step to the right adds one to the source position.

{{step:fusion-character-window:cells}}

## Draw the row before choosing a window {#overview}

Give the alignment object from the previous step to `ggchord()`. It keeps the source address for every observed letter and uses `coord_alignment()` for the grid. Add `geom_alignment()` to draw the cells. Read the first three letters against the printed rows above. The horizontal numbers count columns in the excerpt.

{{step:fusion-character-window:overview}}

The grid preserves every alignment column, including a gap with no source base. To read letters along a backbone, keep the reference name and length in the main table and give `geom_residue()` a separate table of positions and letters above `geom_seq()`. Here two panels show all 24 positions and enlarge just eight of them. [See the circular backbone example](../../man/geom_residue.Rd).

## Read eight actual bases in the detail {#zoom}

Request source bases 11,014 through 11,021. Counting both ends gives eight bases. The first is eight places to the right of 11,006, so it is column 9; the last is column 16. Read those letters from the data before comparing the two panels.

{{step:fusion-character-window:window}}

## Run the complete example {#complete}

`fusion_magnify_auto()` uses the reference name and the two bounds to find that part of the overview. `level = "residue"` asks for letters. With one column the new panel sits below the original. Follow the leaders from overview columns 9–16 down to the eight enlarged cells. The detail axis gives their source positions and the letters spell ATCCAAGG. When both rows use their defaults, the overview keeps each cell at most three quarters as wide as its counterpart in the detail. The larger letters help you read the short sequence without changing its source positions.

{{example:fusion-character-window}}

## Decide what to show at export size {#fit}

Use `level = "auto"` when the available space should help decide whether to show letters or features. If the source provides only interval endpoints, those bounds alone cannot recover the DNA between them. An actual alignment may also contain gaps, which occupy a column without consuming a source base. [Follow a gapped or wrapped row](residue-positions.md), or [trace the same CDS through the six-panel case](case-fusion.md).
