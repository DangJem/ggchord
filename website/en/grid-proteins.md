While nucleotide alignments use four bases, protein multiple sequence alignments span twenty amino acids with rich biochemical diversity and much higher Shannon information capacity (up to `log2(20)` ≈ 4.32 bits per column). This lesson shows how to read protein alignments, switch `geom_grid()` into reference dot-diff mode, and compare sequence logo height methods.

## Highlight substitutions with reference dot-diff mode {#reference-diff}

In dense alignments where most residues match a focal sequence, colouring every single cell can hide the few positions that actually diverged. Passing `reference = "<row_id>"` to `geom_grid()` keeps the full amino-acid letters on the reference row while replacing matching residues on all other rows with a quiet dot (`.`). Only genuine substitutions and alignment gaps (`-`) draw colour, letting evolutionary mutations and N-terminal indels jump off the page immediately.

You can choose among several built-in amino-acid palettes via `scale_fill_residue("AA", palette = ...)`: `"default"`, `"chemistry"`, `"chemistry2"`, `"clustalx_static"`, `"taylor"`, or supply your own soft editorial hex vector via `values = ...`.

{{example:grid-protein-diff}}

## Compare probability and information-content (bits) logos {#logo-methods}

`geom_logo()` supports two primary height scales above each alignment block:

- **`method = "probability"`** scales every column to uniform full height (`0..1`), stacking residue glyphs in direct proportion to observed frequency. Every column fills the same vertical band, making minor-allele fractions easy to compare even in variable regions.
- **`method = "bits"`** scales each column's total height by Shannon information content (`log2(alphabet_size) - entropy`). Conserved catalytic residues tower cleanly above variable loops, immediately spotlighting functional signatures.

The paired Fusion figure below renders the exact same chalcone synthase (CHS) alignment block under both logo modes so you can inspect the visual difference directly.

{{example:grid-logo-methods}}

> **Data and operations deep dive:** Learn how alignment columns, source positions, and gaps interact in [Residue coordinates and alignments](residue-positions.md), inspect residue palettes in [Styling, themes and palettes](styling.md), and explore frequency/difference summaries in [Sequence search, translation and statistics](sequence-biology.md).
