Start with the same four genomes shown four ways. A chord diagram (A), a horizontal Sankey diagram (B) and a radial view (C) help you spot the shared intervals. The four collinear rows in D put each genome on a straight ruler. From there, follow one matched pair into E to see neighbouring genes, then follow one of those genes into F to read 60 bases. To practise tracing a connection, [connect two small panels with one interval pair](fusion.md#adapt).

## Choose the six views of the study {#inputs}

The four overviews use the same six observed matches (HSPs), one for each pair of references. For each pair we take the HSP closest to 4,000 bp in length. A coding sequence (CDS) appears if its source annotation gives a product name other than `hypothetical protein`, or if it overlaps either end of a displayed HSP or one of the two zoom windows. A CDS that meets several conditions appears once per reference copy. With these annotations the four references contribute 5, 24, 41 and 30 CDS, respectively, in the order MT108731.1, MT118296.1, OQ646790.1 and OR222515.1.

Each outlined window in D contains six of those arrows. E draws the visible part of all twelve. To keep the names legible, E labels the CDS with the longest visible span on each row and the CDS enlarged in F. For example, the six CDS on MT118296.1 share the product name `hypothetical protein`, which appears once. Follow the lower row into F to read 60 bases of the labelled CDS.

{{snippet:case-fusion:inputs}}

In B the upper bank carries the query copies and the lower bank carries the subject copies. A band joins the matching intervals across the two banks. In D each sequence appears once, on its own full-length row. This makes it easier to locate the two windows that E will enlarge.

{{snippet:case-fusion:sankey}}

{{snippet:case-fusion:drawing}}

<a id="small-example"></a>

## Distinguish a relationship from a magnified window {#layers}

Three sets of intervals connect A–B, A–C and C–D. Each end names its panel. B shows each accession twice, so `instance_id2` selects its subject copy. Internally this bank keeps the name `right:` even when the Sankey is horizontal and the bank is drawn below. The D→E and E→F leaders instead outline the intervals enlarged in the next view.

{{snippet:case-fusion:connections}}

Read one row per pair of panel names. The count tells you how many interval connections to follow between those two views. D→E and E→F use magnification windows and have a different visual cue: the outlines and leaders.

{{step:case-fusion:panel-pairs}}

<a id="reading"></a>

Find MT118296.1 and OQ646790.1 in D. E enlarges 7,122–11,192 bp on the first reference and 10,615–14,691 bp on the second. On OQ646790.1 the selected HSP spans 11,415–13,891 bp, leaving 800 bp at either end. In that same window, follow the CDS to F and read its first 60 bases at 11,006–11,065 bp. The tick below the first cell reads 11,006 and the one below the last cell reads 11,065. The alignment coordinate chooses the columns to mark, and the x scale labels them with their source positions.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.2. The figure shown below uses a 16 × 14 in canvas at 120 dpi.

The layout gives each panel room in a different way. A uses more of its allocated width, the paired rows in B label outward, the names in C sit away from the outer arcs, and D spreads its rulers farther apart. The overview was rearranged without changing the links or source intervals leading into E and F.

{{example:case-fusion}}
