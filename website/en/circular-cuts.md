A mark at 396 bp could mean that an enzyme recognises a sequence starting at base 396, or that one strand is cut immediately after that base. Those are two places you can distinguish when you zoom in. First locate two binding annotations on the [pUC19 map](case-circular.md#inputs). Then narrow the window enough to see the individual bases and the gaps between them.

## Locate the recorded binding intervals {#binding}

Start with the 370–490 bp window of pUC19. The annotations place M13 fwd at 379–395 bp on the plus strand and M13 rev at 465–481 bp on the minus strand. Use their bounds and strand to draw the two arrows. Their location on this map comes from the stored annotations.

{{example:circular-primer-sites}}

## Read the two cut boundaries at base resolution {#boundaries}

Zoom to bases 394–403. The shaded recognition interval spans 396–401 bp; the central point at `pos` marks the first recognized base. The top cut falls just after base 396 and the bottom cut just after 400. `cut_top` and `cut_bottom` count preceding bases. In this convention boundary zero lies before base 1; a missing cut value records an unknown boundary.

{{example:circular-cut-detail}}

Use `geom_site()` for a base position. By default, `geom_restriction_site()` draws one short tick at the top boundary, or at the bottom boundary if only that one is known. Here `shape = "cut"` shows both strands separately. On the full map, the [outside labels](annotations.md) use the recorded boundaries directly.
