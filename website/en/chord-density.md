With dozens or hundreds of BLAST hits, plotting every individual ribbon quickly fills the centre of a chord diagram with crossing bands. `coord_chord()` pairs with four dedicated tools to restore structure without altering your raw evidence: automatic ordering (`suggest_sequence_layout()`), corridor bundling (`stat_link_bundle()`), density shading (`stat_link_density()`), and clade grouping (`seq_groups()`).

## Reduce crossings and summarize dense hits {#bundling}

Start by letting `suggest_sequence_layout()` inspect your sequence and link tables; it returns an `order` and `orientation` (`1` / `-1`) vector you pass directly into `layout_sequences()` to untangle avoidable crossings.

To summarize dense pairwise matches, stack two statistical link layers directly on the raw link table:

- **`stat_link_bundle()`** merges neighbouring collinear hits into binned corridors (`bins`, `min_bundle`) and exposes `after_stat(n_members)` for colour or alpha encoding.
- **`stat_link_density()`** computes binned match density (`normalization = "none"` or `"pair_max"`) and exposes `after_stat(density)` so high-density syntenic hot spots stand out.

{{example:chord-bundle-density}}

## Separate clades with group gaps, brackets and break marks {#groups-and-breaks}

When references fall into clades, species, or plasmid families, pass `group_by = seq_groups(by = ..., order = ...)` to `layout_sequences()` and widen the inter-clade spacing with `coord_chord(group_gap = ...)`.

Three lightweight helpers complete grouped chord layouts:

- **`geom_seq_group_label(bracket = TRUE)`** draws clade titles and enclosing arcs outside (or inside) each group.
- **`position_offset_ends(offset, offset2)`** steps ribbon ends cleanly off the backbone so bands never swallow thin sequence lines.
- **`geom_seq_break()`** marks splice points or omitted loci (`shape = "slash"` or `"zigzag"`) without changing source coordinates.

{{example:chord-groups-breaks}}

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md), [Evidence operations](evidence-operations.md), and [Scale scope](scale-scope.md).

Continue to the complete four-genome worked study in the [four-genome chord flagship](case-chord.md).
