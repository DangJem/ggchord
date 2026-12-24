Two common needs arise as soon as a Sankey comparison grows beyond two toy sequences: fitting wide landscape layouts with directional flow cues, and keeping genes or sequence labels on only one side of the mirrored pair so annotations do not duplicate.

## Horizontal banks, hit bundling and directional ribbon tips {#horizontal-and-tips}

Setting `coord_sankey(axis = "x")` lays the query bank along the top and the subject bank along the bottom. Before plotting dense alignments, **`bundle_ggchord_links()`** condenses neighbouring collinear hits into summary corridors carrying `n_members`, and `geom_link_ribbon(tip = "to")` adds crisp directional tips pointing from query to subject.

{{example:sankey-horizontal-tips}}

## Annotate the query and subject banks independently {#instances}

Every sequence in a Sankey plot owns two display instance IDs: **`"left:<seq_id>"`** for the query bank and **`"right:<seq_id>"`** for the subject bank. These canonical prefixes stay `"left:"` (query / top bank) and `"right:"` (subject / bottom bank) in **both** vertical (`axis = "y"`) and horizontal (`axis = "x"`) orientations, keeping code consistent across rotations. Mapping `instance_id` inside `geom_gene()` or `geom_seq_label()` lets you put stranded gene arrows exclusively on the query bank while keeping clean sequence names on the subject bank.

{{example:sankey-instance-filter}}

> **Related topics in Data and operations:** [Coordinates, instances and identity](coordinates-identity.md) and [Evidence operations](evidence-operations.md).

Continue to the complete four-genome worked study in the [four-genome Sankey flagship](case-sankey.md).
