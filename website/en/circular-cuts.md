A mark at `396 bp` could mean an enzyme recognition motif starting at base `396`, or a strand cleavage falling *between* bases `396` and `397`. `ggchord` separates sequence searches, primer binding intervals, residue sites, and interbase cleavage boundaries cleanly — both on a full plasmid ring and zoomed down to single nucleotides.

## Scan and plot primers and cuts directly on a circular plasmid {#ring-scan}

Start from a real FASTA file (`pUC19.fna` bundled inside `ggchord`). Setting `keep_sequence = TRUE` retains the DNA string so **`find_restriction_sites()`** and **`find_primer_bindings(..., primers = primer_catalog())`** locate true cut boundaries and sequencing primers directly on the closed ring (`circular = TRUE`). Because both helpers return canonical typed tables, `geom_primer(data = primers)` and `geom_cuts(data = cuts)` work cleanly without manual column boilerplate.

{{example:circular-primers-cuts-ring}}

## Locate recorded primer intervals in a zoomed window {#binding}

Now inspect the `370–490 bp` multi-cloning region of pUC19 at higher resolution. Stored annotations place `M13 fwd` at `379–395 bp` (`+` strand) and `M13 rev` at `465–481 bp` (`-` strand), with arrowheads pointing in their `5' -> 3'` extension directions.

{{example:circular-primer-sites}}

## Read staggered cut boundaries at base resolution {#boundaries}

Zoom further to bases `394–403`. The shaded EcoRI recognition interval spans `396–401 bp`; the central point at `pos` marks the first recognised base. The top-strand cut falls immediately after base `396` (`cut_top = 396`) and the bottom-strand cut immediately after base `400` (`cut_bottom = 400`). Interbase boundaries count preceding bases (`0..L`, where `0` lies before base `1`); a missing `NA` boundary records an unknown cut position.

{{example:circular-cut-detail}}

Use `geom_site()` for single-base positions and `geom_cuts()` for known cleavage boundaries (`boundary` and `boundary2`). Here `shape = "tick"` displays top and bottom nicks separately.

> **Related topics in Data and operations:** [Sequence search, translation and statistics](sequence-biology.md) and [Coordinates, units and identity](coordinates-identity.md).

Next: manage crowded callouts and inspect placement diagnostics on dense plasmid maps in [Reading dense plasmid maps](circular-density.md).
