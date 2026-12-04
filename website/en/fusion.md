An overview and a detail may need different coordinate systems. Start with two working plots. Give each one a name so a later layer can identify exactly which panel to use.

## Place the independent views side by side {#draw}

Draw the example A (100 bp) as a circle and B (80 bp) as a vertical row. `ggchord_fusion()` receives the named views and `layout_fusion_grid()` places them side by side.

{{example:fusion-panels}}

## Add a correspondence when the data support it {#adapt}

One interval pair connects A at 20–40 bp in the circular panel to B at 30–50 bp in the vertical panel. Place the ribbon on the Fusion root and name the child views in its mapping.

{{example:first-fusion}}

Try following the same accession in each panel. A and B belong to different references, so this ribbon pairs two intervals; the panel named `detail` is not a zoom of A. A true magnification uses the same reference interval in the overview and detail.

## Choose the next adjustment {#shared-guides}

Arrange space, colours and legends in [panel layout and shared guides](fusion-panels-guides.md). For biological endpoints follow [source-linked panels](fusion-source-links.md). To display the same source window at two sizes see [automatic and manual detail views](fusion-magnification.md).
