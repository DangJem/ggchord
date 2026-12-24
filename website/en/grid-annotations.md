Because every cell in `coord_grid()` retains both its alignment `column` and its source position `pos`, you can layer quantitative column tracks, interbase restriction cuts, and intramolecular pairing arcs directly onto a residue alignment.

## Column tracks, boundary cuts and pairing arcs {#overlays}

Here `alignment_statistics()` computes per-column non-gap occupancy for a top bar track (`geom_track_col()`). On the reference row, `geom_cuts(..., coord_space = "column")` marks a staggered EcoRI cut between bases, and `geom_link_line(..., route = "arc", coord_space = "column")` links a base pair within the same row.

{{example:grid-cuts-arcs}}

## Column space vs. source space {#spaces}

Overlay layers on a grid accept two explicit coordinate spaces:

- `coord_space = "column"` addresses discrete alignment columns directly.
- `coord_space = "source"` projects 1-based source positions across any internal gaps automatically.

Intramolecular arcs (`route = "arc"`) link positions within a single wrap block; straight or curved cross-row links connect different rows in the same block. Links spanning separate wrap blocks fail loudly rather than drawing broken lines across block breaks.

> **Related topics in Data and operations:** [Quantitative tracks](tracks.md) and [Scale scope](scale-scope.md).

Next: [Protein alignments, reference dot-diff and logo methods](grid-proteins.md), or view the [CHS protein alignment flagship](case-grid.md).
