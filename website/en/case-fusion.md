Follow one observed alignment from a four-reference overview to its local window and finally to 60 recorded source bases. The six panels have different scales and each has its own source coordinates.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 16 × 14 in at 120 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-fusion}}

<a id="reading"></a>

## Follow the evidence {#reading}

Read A (chord), B (collinear) and C (radial) first. Their six HSPs and twelve selected CDS provide the overview. Cross-panel ribbons mark selected source correspondences. Their legend has a different meaning from the identity scale on ribbons inside a panel.

In D, the selected interval spans MT118296.1 at 7,922–10,392 bp and OQ646790.1 at 11,415–13,891 bp. Follow the outlined windows into E, whose axes retain genomic coordinates. The dashed leaders then delimit the 60 observed bases shown in F. Their letters come from the source sequence.

<a id="small-example"></a>

## Try a smaller example {#small-example}

Begin with the [two-panel guide](fusion.md) to place independent views. Return here to compare a source-interval ribbon with the decoration that identifies a magnified window.

{{preview:fusion-panels}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The public script reads `flagship_fusion_example`. Its selection includes one HSP per sequence pair chosen closest to 4,000 bp, three CDS per sequence, the actual windows and the character cells. The two `fusion_magnify_manual()` calls link the prepared detail views D→E and E→F.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
