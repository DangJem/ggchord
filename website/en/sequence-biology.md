Drawing a plot in `ggchord` never silently searches motifs, anneals primers, digests sequences, or translates proteins behind your back. Instead, explicit preparation helpers return ordinary, inspectable data frames that you can audit before passing them into plotting layers.

## Primers, restriction sites, common features and sequence statistics {#search-and-stats}

Six preparation helpers turn raw DNA or protein sequences into canonical `ggchord` tables:

- **`primer_catalog()`** and **`find_primer_bindings()`** anneal standard sequencing primers (or custom primer tables) onto linear or circular molecules (`circular = TRUE`), recording exact spans, mismatches, and uniqueness.
- **`find_restriction_sites()`** and **`filter_restriction_sites()`** scan REBASE recognition motifs with exact interbase `cut_top` / `cut_bottom` boundaries and filter to single cutters or selected enzymes.
- **`find_common_features()`** annotates standard plasmid cassettes (`ori`, `AmpR`, promoters, terminators) against the bundled database.
- **`sequence_statistics()`** computes length, GC%, and AT%; **`build_ggchord_cds()`** + **`translate_ggchord_cds()`** assemble and translate coding models under an explicit NCBI genetic code (e.g., `genetic_code = 11L`).
- **`alignment_frequencies()`** and **`alignment_differences()`** tabulate per-column residue counts and substitutions relative to a reference row.

{{example:biology-search-stats}}

## Pipe search results straight into a circular plasmid map {#plasmid-scan}

Because search outputs already use canonical `seq_id`, `start`/`end` (or `pos`), `strand`, and unique IDs (`primer_id`, `site_id`), they connect directly to `geom_primer()` / `geom_primer_label()` and `geom_site()` / `geom_site_label()` under `layout_annotations(preset = "circular_inside")`.

{{example:biology-plasmid-scan}}

> **Related guides:** [Primer sites and restriction cuts](circular-cuts.md), [Plasmid map catalogue](plasmid-catalog.md), and [Protein alignments and reference diffs](grid-proteins.md).
