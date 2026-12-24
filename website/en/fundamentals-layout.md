Every multi-sequence coordinate system (`coord_chord()`, `coord_collinear()`, `coord_spokes()`, `coord_sankey()`, and multi-ring `coord_circular()`) shares one unified sequence-layout controller: **`layout_sequences()`**. Changing how sequences are ordered, reversed, windowed, or grouped never mutates your underlying biological coordinates — ticks, gene intervals, and links always keep their true `1..L` addresses.

## Control order, orientation and length scaling {#order-orientation}

Four core arguments inside `layout_sequences()` govern how references sit on the canvas:

- **`order`**: character vector specifying the exact display order of sequences (or window `instance_id` values).
- **`orientation`**: named vector of `1` (forward) and `-1` (reversed), such as `orientation = c(Phage_B = -1)`. Reversing a sequence flips its **display direction** to untangle crossings while preserving every gene's true biological `strand` and coordinate numbers.
- **`length_mode`**: `"proportional"` (default) keeps physical lengths faithful to true bp/aa lengths; `"equal"` scales every backbone to the same visual span when comparing molecules of wildly different sizes.
- **`group_by = seq_groups(by = ..., order = ...)`**: partitions references into clades, species, or rings, unlocking `group_gap` on the coordinate system and `geom_seq_group_label(bracket = TRUE)` for group brackets.

## Focus on display windows without rewriting coordinates {#windows}

Often you want to omit an uninformative middle region or inspect only two loci from a long chromosome without re-indexing every gene from 1. Pass a `windows` table (`instance_id`, `seq_id`, `start`, `end`, and optional `row_id` to keep two pieces on the same collinear row) to `layout_sequences()`, then mark the omitted interior cleanly with **`geom_seq_break()`**.

{{example:fundamentals-sequence-layout}}

Look closely at `Phage_A` and `Phage_B` in the figure above:

1. `Phage_A` renders two separate display instances (`Phage_A_left` covering `1..400` and `Phage_A_right` covering `550..1000`) on one row separated by a `double_slash` break mark, yet the right segment still begins at tick `550` rather than resetting to `1`.
2. `Phage_B` is reversed (`orientation = c(Phage_B = -1)`), so its backbone arrow points right-to-left and its ticks count down from `900` to `1`. Because `links` recorded `strand2 = "-"`, flipping `Phage_B` untwists the ribbon automatically.

## Display instances vs. source sequences {#instances}

Whenever a single source sequence appears twice in one plot — for example, split into two windows (`Phage_A_left` and `Phage_A_right`) or mirrored onto two banks in `coord_sankey()` — each visible copy owns a unique **`instance_id`** while sharing the same **`seq_id`**. Mapping `instance_id` in a gene or label layer lets you target one copy specifically without duplicating or altering source data.

Note one structural rule: in `coord_collinear()`, combining explicit `row_id` inside `windows` with `group_by = seq_groups()` is rejected because both mechanisms assign rows. Use `windows` with `row_id` for multi-piece rows, or use `group_by = seq_groups()` to cluster full sequences into clade bands.

> **Further reading in Data and operations:** See [Sequence layout, windows and groups](multi-sequence-layout.md) and [Coordinates, instances and identity](coordinates-identity.md).

Next: stack overlapping features into clean lanes and attach repelled labels in [Feature lanes, label binding and sides](fundamentals-annotations.md).
