A binding interval, the first recognized base and a strand cut use different coordinates. The examples below list the two M13 binding annotations and the EcoRI coordinates from the [complete pUC19 case](case-circular.md#inputs).

## Locate the recorded binding intervals {#binding}

Start with the 370–490 bp window of pUC19. The annotations place M13 fwd at 379–395 bp on the plus strand and M13 rev at 465–481 bp on the minus strand. Use their bounds and strand to draw the two arrows. Their location on this map comes from the stored annotations.

{{example:circular-primer-sites}}

## Read the two cut boundaries at base resolution {#boundaries}

Zoom to bases 394–403. The shaded recognition interval spans 396–401 bp; the central point at `pos` marks the first recognized base. The top cut falls just after base 396 and the bottom cut just after 400. `cut_top` and `cut_bottom` count preceding bases. In this convention boundary zero lies before base 1; a missing cut value records an unknown boundary.

{{example:circular-cut-detail}}

Use ordinary `geom_site()` for a base position and `geom_restriction_site()` for the two boundaries. When several enzyme names compete for room in the full map, keep their anchors and [arrange the labels](annotations.md).
