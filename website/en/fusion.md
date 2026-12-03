An overview and a detail may need different coordinate systems. Start with two working plots. Give each one a name so a later layer can identify exactly which panel to use.

## Place the independent views side by side {#draw}

The circular overview contains the full MT108731.1 phage. The vertical panel shows MT108731.1 with MT118296.1, each at its own full length. `ggchord_fusion()` receives the named plots and `layout_fusion_grid()` puts them in two columns with a 3 mm gap.

{{example:fusion-panels}}

## Add a correspondence when the data support it {#adapt}

The circled genome shares one observed HSP with the other phage in the vertical panel. A ribbon added to the Fusion root can project those two source intervals into the panels chosen in its mapping. Follow the added ribbon in this second figure while the child views keep their local coordinates.

{{example:first-fusion}}

## Choose the next adjustment {#shared-guides}

Arrange space, colours and legends in [panel layout and shared guides](fusion-panels-guides.md). For biological endpoints follow [source-linked panels](fusion-source-links.md). To display the same source window at two sizes see [automatic and manual detail views](fusion-magnification.md).
