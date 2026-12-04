“Position 6” is not yet a complete address. It might be the sixth base of a whole sequence, or the sixth base of a window cut out of its middle. With a drawing on screen you might also be looking at the second copy of that same window. To find the right mark, first ask what is being counted and where counting starts. Then ask which copy you are looking at.

## Count residues and boundaries {#units}

A one-based closed interval from 1 to 100 contains 100 bases or amino acids. The centre of base 1 is a site at `pos = 1`. The boundary before it is cut 0; the boundary after it is cut 1. A motif beginning at the first base can have distinct top and bottom strand cuts. When a boundary is unknown, retain the known recognition position and leave the missing cut as `NA`.

| Space | Example | Meaning |
| --- | --- | --- |
| Reference | A, bases 31–48 | The gene interval on the 100 bp reference. |
| Local window | Bases 6–23 within the window 26–53 | The same gene, with five flanking bases on each side. |
| Display | Normalised panel coordinates, e.g. `x = 0.5`, `y = 0.5` | The centre of the panel at the specified device size. |

[Reproduce this coordinate conversion](projection.md#window). A position query accepts normalised panel coordinates. An offset in millimetres sets the physical distance between a graphic and its anchor. Native protein coordinates use aa. A [CDS projection](projection.md#cds) supplies genomic bases when the biological correspondence is known.

## Select a particular displayed copy {#identity}

The layout displays A twice, as `top` and `bottom`, with B as `middle`. The first ribbon connects A 20–40 at the top to B 30–50 in the middle. The second connects A 70–75 at the bottom to B 10–15 in the middle. Each endpoint names the copy where it should appear.

Read each ribbon as a pair of addresses. Both rows name A and B, but they name different displayed copies of A. Check that difference against the two ribbons in the final plot.

{{step:layout-instances:addresses}}

Draw the two ribbons. For each one, start at a copy of A and trace its other end to the middle row.

{{example:layout-instances}}

Use `accver` to identify the sequence, an annotation ID to identify a feature, and a layer ID to specify which layer to query. Select `instance_id` from a position query to recover an individual window or wrapped line. In a Fusion, the panel path identifies the child view; on a dot plot the query must specify the axis. [Query a wrapped line](residue-positions.md#query).
