Draw the same A and B references as arcs and as parallel rows. Panel widths, the shared colour scale and the location of its key control different properties of the result.

## Allocate space to the reading task {#space}

The row view needs room to compare positions along a straight axis. A two-column `layout_fusion_grid()` gives it 1.4 times the width of the arc view and leaves 4 mm between them. Change the widths while retaining the original accession lengths and geometry rules.

{{example:fusion-scales-and-guides}}

## Train colours on selected layers {#colour}

The two layer IDs are both `backbone`. A table with `panel_path` and `layer_id` selects one specific layer in each view. `scale_for()` trains one colour scale on these selected layers. Add another sequence to a single view and the joint domain can include that sequence as well.

## Choose the location of the keys {#legends}

`guides = "collect"` gathers eligible outside legends. Collecting guides alone does not train a shared scale. For a nested composition give each view a stable name, carry the successive names in its path and decide which subtree should keep its own guides. Next, [connect two source intervals](fusion-source-links.md).
