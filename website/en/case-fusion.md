Start with the same four genomes shown four ways. A chord diagram (A), a horizontal Sankey diagram (B) and a radial view (C) help you spot the shared intervals. The four collinear rows in D put each genome on a straight ruler. From there, follow one matched pair into E to see neighbouring genes, then follow one of those genes into F to read 60 bases. To practise tracing a connection, [connect two small panels with one interval pair](fusion.md#adapt).

## Choose the six views of the study {#inputs}

The four overview panels use the same data from `flagship_fusion_example`. We choose one observed HSP per sequence pair (the one closest to 4,000 bp) and three coding sequences (CDS) per genome. The result is six ribbons and twelve gene arrows on each overview, even though their positions on the page change.

The study also stores the two smaller windows, the genes in those windows and the 60 character cells. These supply E and F. The magnification leaders use the original reference accessions and coordinates to connect the drawings.

{{snippet:case-fusion:inputs}}

In B the upper bank carries the query copies and the lower bank carries the subject copies. A band joins the matching intervals across the two banks. In D each sequence appears once, on its own full-length row. This makes it easier to locate the two windows that E will enlarge.

{{snippet:case-fusion:sankey}}

{{snippet:case-fusion:drawing}}

<a id="small-example"></a>

## Distinguish a relationship from a magnified window {#layers}

Three sets of intervals connect A–B, A–C and C–D. Each end names its panel. B shows each accession twice, so `sinstance` selects its subject copy. Internally this bank keeps the name `right:` even when the Sankey is horizontal and the bank is drawn below. The D→E and E→F leaders instead outline the intervals enlarged in the next view.

{{snippet:case-fusion:connections}}

Read one row per pair of panel names. The count tells you how many interval connections to follow between those two views. D→E and E→F use magnification windows and have a different visual cue: the outlines and leaders.

{{step:case-fusion:panel-pairs}}

<a id="reading"></a>

Find MT118296.1 and OQ646790.1 in D. E enlarges 7,122–11,192 bp on the first reference and 10,615–14,691 bp on the second. On OQ646790.1 the selected HSP spans 11,415–13,891 bp, leaving 800 bp at either end. In that same window, follow the CDS to F and read its first 60 bases at 11,006–11,065 bp.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 16 × 14 in canvas at 120 dpi.

{{example:case-fusion}}
