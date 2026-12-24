When a chord diagram compares large genomes or hundreds of BLAST hits, individual ribbons quickly stack into an unreadable tangle. This lesson introduces four tools designed for real-world density and structural grouping in `coord_chord()`: automatic crossing reduction (`suggest_sequence_layout()`), interval bundling (`stat_link_bundle()`), link density heat shading (`stat_link_density()`), and grouped arc sectors with break markers (`seq_groups()`, `geom_seq_group_label()`, `geom_seq_break()`, and `position_offset_ends()`).

## Reduce crossings and summarize dense hits {#bundling}

Before adjusting aesthetics, check whether the order and display orientation of your sequences are creating avoidable crossings. `suggest_sequence_layout()` inspects your reference table and link table to return a suggested `order` vector and `orientation` vector (`1` or `-1`) that you can feed straight into `layout_sequences()`.

Next, when hundreds of small pairwise hits cluster along the same syntenic corridor, replace raw `geom_link_ribbon()` calls with two statistical link layers:

- **`stat_link_bundle()`** aggregates adjacent links into binned corridors (controlled by `bins` and `min_bundle`) and exposes computed variables such as `after_stat(n_members)` for fill or alpha mapping.
- **`stat_link_density()`** evaluates binned link density across each sequence pair (`normalization = "none"` or `"pair_max"`) and exposes `after_stat(density)` so hot spots stand out immediately.

{{example:chord-bundle-density}}

## Separate clades with group gaps, brackets and break marks {#groups-and-breaks}

Biologically related sequences often belong to distinct clades, species, or plasmid families. Passing `group_by = seq_groups(by = ..., order = ...)` to `layout_sequences()` partitions the circle into logical groups, and `coord_chord(group_gap = ...)` inserts extra angular clearance between groups without enlarging gaps inside each group.

Three companion layers polish grouped chord figures for publication:

- **`geom_seq_group_label()`** adds clade or family titles (optionally with `bracket = TRUE`) cleanly outside or inside each group arc.
- **`position_offset_ends(offset, offset2)`** nudges ribbon endpoints radially off the backbone so ribbons never swallow thin backbone bands or gene tracks.
- **`geom_seq_break()`** marks discontinuous loci or splice points along any backbone with `"slash"` or `"zigzag"` symbols while preserving exact source coordinates.

{{example:chord-groups-breaks}}

> **Data and operations deep dive:** Explore sequence ordering, windows, and multi-instance layout rules in [Sequence layout, windows and groups](multi-sequence-layout.md), link bundling helpers in [Evidence operations](evidence-operations.md), and scoped fill legends in [Scale scope](scale-scope.md).
