Protein multiple sequence alignments span twenty amino acids and carry up to `log2(20)` ≈ 4.32 bits of Shannon information per column. Two built-in features make conserved catalytic cores and point substitutions effortless to read: reference dot-diff mode on `geom_grid()` and selectable logo height scaling on `geom_logo()`.

## Highlight substitutions with reference dot-diff mode {#reference-diff}

When 90% of residues match a focal sequence, colouring every cell creates visual noise. Passing `reference = "Ref"` to `geom_grid()` prints the full amino-acid sequence on the reference row while replacing identical residues in other rows with quiet dots (`.`). Only genuine substitutions and gaps (`-`) draw colour — and with `ggchord(aln)`, the entire plot takes just six lines.

Built-in protein palettes on `scale_fill_residue("AA", palette = ...)` include `"default"`, `"chemistry"`, `"chemistry2"`, `"clustalx_static"`, and `"taylor"`, or you can supply a custom named hex vector as in the CHS flagship.

{{example:grid-protein-diff}}

## Compare probability and information-content (bits) logos {#logo-methods}

`geom_logo()` offers two main height scales (plus `"count"`):

- **`method = "probability"`** stretches every column to full height (`0..1`), showing exact residue proportions even at variable sites.
- **`method = "bits"`** scales column height by Shannon information content, making invariant catalytic positions tower cleanly above variable residues.

{{example:grid-logo-methods}}

> **Related topics in Data and operations:** [Character positions and alignments](residue-positions.md), [Themes and palettes](themes-palettes.md), and [Sequence search, translation and statistics](sequence-biology.md).

Continue to the complete 60-column real plant alignment in the [CHS protein alignment flagship](case-grid.md).
