Imagine trying to read a whole molecule and the bases of one short region in the same picture. At a scale that fits the molecule, the individual bases would be too small. A Fusion figure gives each view its own space and coordinates. You can then tell the reader how the views are related. Start with two different sequences so it is easy to see the difference between placing panels together and connecting their contents.

## Place the independent views side by side {#draw}

Draw the example A (100 bp) as a circle and B (80 bp) as a vertical row. `ggchord_fusion()` receives the named views and `layout_fusion_grid()` places them side by side.

{{example:fusion-panels}}

Find the last tick on each sequence. One panel's ruler extends to 100 and the other's to 80. At this point the grid knows where the panels sit, but it has no information about a match. That information arrives in the next example as one row with two spans.

## Add a correspondence when the data support it {#adapt}

One interval pair connects A at 20–40 bp in the circular panel to B at 30–50 bp in the vertical panel. Place the ribbon on the Fusion root and name the child views in its mapping.

{{example:first-fusion}}

Try following the same accession in each panel. A and B belong to different references, so this ribbon pairs two intervals; the panel named `detail` is not a zoom of A. A true magnification uses the same reference interval in the overview and detail.

## Choose the next adjustment {#shared-guides}

Arrange space, colours and legends in [panel layout and shared guides](fusion-panels-guides.md). For biological endpoints follow [source-linked panels](fusion-source-links.md). To display the same source window at two sizes see [automatic and manual detail views](fusion-magnification.md). For cross-panel scale scoping, legend participation, and physical export measurements, consult [Scale scope](scale-scope.md), [Legends and keys](legends.md), and [Measure and save](output.md) in **Data and operations**.

## Flagship figures {#flagships}

Start with a region in the overview, follow it into the gene panel and then into the base-level detail. The example shows how each panel keeps its own scale while both ends of a connector refer to real sequence positions.

{{flagships:fusion}}
