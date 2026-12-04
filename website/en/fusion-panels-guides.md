If A is green in an overview, a reader will usually look for that same green when finding A in a second panel. Making panels wider gives labels more space, but it cannot give their colours a common meaning. Here the same references appear twice. We will allocate space to the two views, give their backbones a common colour scale, and decide where to put the key a reader will use.

## Allocate space to the reading task {#space}

The row view needs room to compare positions along a straight axis. A two-column `layout_fusion_grid()` gives it 1.4 times the width of the arc view and leaves 4 mm between them. Change the widths while retaining the original accession lengths and geometry rules.

The scale needs an address for each layer it will train. Both layers have the ID backbone; the two panel names tell them apart. In the final figure the shared key associates the same colour with the same reference in either panel.

{{step:fusion-scales-and-guides:targets}}

Use those addresses to select both backbones in the combined plot; read the shared key alongside the panels.

{{example:fusion-scales-and-guides}}

## Train colours on selected layers {#colour}

The two layer IDs are both `backbone`. A table with `panel_path` and `layer_id` selects one specific layer in each view. `scale_for()` trains one colour scale on these selected layers. Add another sequence to a single view and the joint domain can include that sequence as well.

## Choose the location of the keys {#legends}

`guides = "collect"` gathers eligible outside legends. Collecting guides alone does not train a shared scale. For a nested composition give each view a stable name, carry the successive names in its path and decide which subtree should keep its own guides. Next, [connect two source intervals](fusion-source-links.md).
