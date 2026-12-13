An alignment between two genomes is easier to interpret when you can also see the sequence on either side of it. This figure puts four complete genomes around a circle. Choose one coloured backbone, find a ribbon that touches it and trace its other end. Then return to the first end and look for a neighbouring gene arrow. Those three visible parts come from three different tables, introduced below in the order the figure uses them. New to these marks? The [two-sequence chord lesson](chord.md#draw) lets you follow one ribbon before looking for twelve in the complete figure.

## Identify the four references and their CDS {#inputs}

The script reads `flagship_comparison_example$chord`. It draws four complete reference lengths, 12 local alignment records (HSPs) and 20 protein-coding intervals (CDS). The source selection kept HSPs at least 900 bp long with identity of at least 75%, then selected up to three of the longest for each pair. Each selected CDS retains its source strand.

The backbone table gives each complete length. The links and CDS use those same accession names. The code gives every CDS a key made from accession, start, end and strand. The arrow and its name share that key, even when another CDS has the same annotation.

{{snippet:case-chord:inputs}}

The next layers colour each ribbon by the identity of its alignment and each backbone arrow by accession. The four backbone colours are reused across the other views.

{{snippet:case-chord:drawing}}

<a id="small-example"></a>

## Place ribbons, arrows and names {#layers}

The plot draws ribbons before sequence arrows. Ribbon fill maps to percent identity. The gene layer is named `genes`, so its separate fill scale can use strand and its text can attach by feature ID. For the two nearby labels at the start of each of two references, the code places the earlier name to the left of its anchor and the later name to the right.

{{snippet:case-chord:labels}}

The example uses more space between the annotations and the backbone, slightly wider text clearance and shorter lines of text. Elbow leaders approach the nearest visible side of the text instead of turning inside it.

Check the four selected anchors. On each of these references the earlier label extends left and the next extends right. The leader still ends at its own CDS.

{{step:case-chord:anchors}}

<a id="reading"></a>

On the finished plot, the ribbon from MT108731.1 at 26,298–51,139 bp meets MT118296.1 at 7,121–31,959 bp. Read its fill against the identity legend and each nearby CDS arrow against the strand legend.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.2. The figure shown below uses a 12 × 10 in canvas at 144 dpi.

{{example:case-chord}}
