Locate an observed alignment in a four-reference comparison, then open the sequence window around it. The final panel reads the first 60 bases of a nearby coding sequence (CDS). Each of the six panels retains its own source coordinates.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 16 × 14 in at 120 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-fusion}}

<a id="reading"></a>

## Follow the evidence {#reading}

Read A (chord), B (collinear) and C (radial) first. Their six HSPs and twelve selected CDS provide the overview. Cross-panel ribbons mark selected source correspondences. Their legend has a different meaning from the identity scale on ribbons inside a panel.

In D, the HSP spans 7,922–10,392 bp on MT118296.1 and 11,415–13,891 bp on OQ646790.1. E adds 800 bp on each side, bringing the OQ646790.1 window to 10,615–14,691 bp. Follow the dashed leaders from the CDS in E to F. Its first 60 bases occupy 11,006–11,065 bp, immediately upstream of the HSP on the source reference.

<a id="small-example"></a>

## Try a smaller example {#small-example}

Arrange the illustrative A circle and B row in the [two-panel guide](fusion.md). In the complete case, compare a real source-interval ribbon with the leaders that delimit a magnified window.

{{preview:fusion-panels}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The public script reads `flagship_fusion_example`. Its selection includes one HSP per sequence pair chosen closest to 4,000 bp, three CDS per sequence, the actual windows and the character cells. The two `fusion_magnify_manual()` calls link the prepared detail views D→E and E→F.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
