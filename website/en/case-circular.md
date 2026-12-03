Read the 2,686 bp pUC19 circle from the backbone outwards. Nine feature intervals and the restriction annotations share this complete circular reference.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 10 × 8 in at 110 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-circular}}

<a id="reading"></a>

## Follow the evidence {#reading}

Locate the reverse-strand lacZα CDS from 146 to 469 bp. Compare its arrow and label with the other annotations. Feature tracks make room for overlapping intervals. Each bound label still refers to its own feature when it is moved away from the body.

Follow an outer callout back to its cut boundary. The 39 recorded observations occupy 33 distinct labelled boundaries. Several enzyme names can share one callout. The file’s nine annotated intervals include a primer-binding feature; the separate reference-primer table contains zero observations.

<a id="small-example"></a>

## Try a smaller example {#small-example}

The [single-sequence guide](circular.md) uses a 100 bp teaching ring to show where the backbone starts and which way it runs. The [catalogue](plasmid-catalog.md) applies the complete pUC19 drawing recipe to twelve other recorded references.

{{preview:puc-backbone}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The downloaded script selects `flagship_circular_example$references[["pUC19"]]` and calls the [installed map recipe](../../inst/examples/plasmid-map.R). The recipe exposes the public layer calls for features, cuts and primers. Features include their original strands and any segments; source cut boundaries stay distinct from the recorded start of recognition.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
