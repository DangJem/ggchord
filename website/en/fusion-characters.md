An interval tells you where to look, but its endpoints cannot tell you which letters are there. To show actual bases in a detail panel, give ggchord both the letters and a way to find the source position of each one. This example needs only 24 letters. We will locate their first base on the full reference and then read an eight-base window back from the figure.

## Register the character-to-source correspondence {#register}

The 24 letters in the script come from the positive strand of OQ646790.1 at 11,006–11,029 bp, at the start of CDS WGH15551.1. The reference is 57,367 bp long. `as_ggchord_alignment()` uses the recorded start and strand to map letters to positions, and `register_ggchord_alignment()` attaches that map to the plot. The first three positions read A, T, G. [See the source case](case-fusion.md#inputs).

## Read eight actual bases in the detail {#zoom}

Give `level = "residue"` the source window 11,014–11,021 bp. Those eight positions correspond to columns 9–16 in the excerpt. Read ATCCAAGG in the detail panel and trace the same letters in the overview.

{{example:fusion-character-window}}

## Decide what to show at export size {#fit}

With `level = "auto"`, the available characters and their measured size help select the detail level. A smaller panel can return to a feature window. A gap occupies an alignment column but has no source residue. A wrapped row has its own display instance. Follow [residue positions](residue-positions.md) to query a specific copy, or trace [the six-panel case](case-fusion.md) from the genome overview to the final base window.
