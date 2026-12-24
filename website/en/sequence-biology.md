`ggchord` never silently runs motif searches, primer matching, restriction digests, or protein translation behind your back during plotting. Instead, it provides an explicit, inspectable suite of preparation functions so every biological coordinate, enzyme cut boundary, and sequence statistic can be audited before it reaches a layer.

## Primers, restriction sites, common features and sequence statistics {#search-and-stats}

Six core helpers turn raw DNA or protein sequence tables directly into standard `ggchord` data frames:

- **`primer_catalog()`** and **`find_primer_bindings()`** match standard sequencing primers (or your own primer table) onto linear or circular molecules (`circular = TRUE`), recording annealed bases, mismatches, and uniqueness.
- **`find_restriction_sites()`** and **`filter_restriction_sites()`** scan REBASE enzyme recognition motifs (recording exact interbase `cut_top` / `cut_bottom` boundaries and overhang types) and filter to single cutters, 6-bp cutters, or commercial enzymes.
- **`find_common_features()`** detects standard plasmid elements (`ori`, `AmpR`, promoters, terminators) against the bundled curated plasmid feature database.
- **`sequence_statistics()`** computes exact length, GC%, and AT% across sequence tables, while **`build_ggchord_cds()`** + **`translate_ggchord_cds()`** assemble coding models and translate them using an explicit NCBI genetic code (for example `genetic_code = 11L` for bacterial/plasmid coding sequences).
- **`alignment_frequencies()`** and **`alignment_differences()`** summarize column-by-column residue counts and substitutions relative to a chosen reference row on any aligned sequence object.

{{example:biology-search-stats}}

## Pipe search results straight into a circular plasmid map {#plasmid-scan}

Because every search helper returns canonical `seq_id`, `start`/`end` (or `pos`), `strand`, and unique identifier columns (`primer_id`, `site_id`), you can feed their outputs directly into **`geom_primer()` / `geom_primer_label()`**, **`geom_site()` / `geom_site_label()`**, and **`geom_cuts()` / `geom_cuts_label()`** under **`layout_annotations(preset = "circular_inside")`** — keeping shapes and text labels independently bound and collision-checked.

{{example:biology-plasmid-scan}}

> **Related guides:** Apply these annotations in [Circular maps and plasmid primers](circular-cuts.md), explore the 13-plasmid catalogue in [Plasmid map catalogue](plasmid-catalog.md), and inspect protein alignments in [Protein alignments, reference diffs and domains](grid-proteins.md).
