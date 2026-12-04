Imagine spotting a match in a four-genome overview and asking, “What is actually written near that location?” You would first isolate the matched pair, then narrow the range to the surrounding genes, then read a few bases from one coding sequence. This figure puts those steps on one page. Panels A–C help you find the pair; D, E and F progressively narrow the question until the first 60 bases of the selected coding sequence can be read. To see why a band between panels needs its own data, [connect two small panels with one interval pair](fusion.md#adapt) before following the six views in this figure.

## Choose the six views of the study {#inputs}

The script reads `flagship_fusion_example`. Its selection includes one HSP per sequence pair chosen closest to 4,000 bp, three CDS per sequence, the actual windows and the character cells. The two `fusion_magnify_manual()` calls link the prepared detail views D→E and E→F.

The study object supplies the four full references, selected HSP and CDS tables, detail windows and character cells. A–C use the same observations. D selects an aligned pair, E shows the surrounding CDS context, and F plots letters from the reference. The display names in the layout identify these six independent views.

{{snippet:case-fusion:inputs}}

For example, the code for D reuses the relationship layers with the two full reference lengths and the selected HSP. It then places the two rows in collinear coordinates. E will use only the local windows on those same references.

{{snippet:case-fusion:drawing}}

<a id="small-example"></a>

## Distinguish a relationship from a magnified window {#layers}

Three sets of source intervals connect A–B, A–C and C–D. The code gives each end its panel path before combining the rows. In the final assembly the root ribbon layers read those paths. Two manual magnifications then pair D with E and E with F using the study windows; their outlines and leaders mark which region is being shown at another scale.

{{snippet:case-fusion:connections}}

Read one row per pair of panel names. The count tells you how many interval connections to follow between those two views. D→E and E→F use magnification windows and have a different visual cue: the outlines and leaders.

{{step:case-fusion:panel-pairs}}

<a id="reading"></a>

In D the selected HSP spans 11,415–13,891 bp on OQ646790.1. E adds 800 bp on either side to show 10,615–14,691 bp. Follow the dashed leaders to F to read the first 60 bases of the CDS at 11,006–11,065 bp. The window changes scale at each step.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 16 × 14 in canvas at 120 dpi.

{{example:case-fusion}}
