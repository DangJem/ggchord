Choose one of thirteen complete circular references. The table gives the sequence length, interval feature count, independent reference-primer count and the number of selected restriction observations. A repeated cut boundary counts once in the last column.

<a id="inputs"></a>

## Choose a reference {#inputs}

| Reference | Length (bp) | Features | Reference primers | Site records | Unique positions |
| --- | ---: | ---: | ---: | ---: | ---: |
| [pSB1C3](#catalogpsb) | 2070 | 7 | 2 | 38 | 33 |
| [pUC19](#catalogpuc) | 2686 | 9 | 0 | 39 | 33 |
| [pBR322](#catalogpbr) | 4361 | 6 | 0 | 47 | 42 |
| [pBluescript II SK(+)](#catalogblue) | 2961 | 14 | 0 | 48 | 42 |
| [pET-28a(+)](#catalogpet) | 5369 | 16 | 0 | 51 | 45 |
| [pETDuet-1](#catalogduet) | 5420 | 20 | 5 | 58 | 54 |
| [pDONR221](#catalogdonr) | 4761 | 11 | 0 | 47 | 42 |
| [pcDNA3.1(+)](#catalogpcdna) | 5428 | 13 | 0 | 51 | 47 |
| [pTRE-Tight-BI](#catalogtre) | 2856 | 15 | 0 | 47 | 44 |
| [pTRIPZ](#catalogtripz) | 13320 | 33 | 0 | 38 | 35 |
| [pCAMBIA1300](#catalogcambia) | 8959 | 17 | 0 | 42 | 37 |
| [pEarleyGate 201](#catalogearley) | 11779 | 21 | 0 | 39 | 37 |
| [pSpCas9(BB)-2A-GFP (PX458)](#catalogcas) | 9288 | 19 | 0 | 4 | 4 |

Each full-size image has its own R download. The scripts select a reference from `flagship_circular_example$references` and use the same [map recipe](../../inst/examples/plasmid-map.R). Draw the ordinary maps at 10 × 8 in, 110 dpi; pETDuet-1 uses 11 × 9 in at 110 dpi. The [input checksums](../../data-raw/flagship-data-sources.tsv) and [selection rules](../../data-raw/generate_flagship_data.R) identify the catalogue inputs.

To interpret an outer enzyme label, follow its leader to the top-strand cut boundary, or the bottom-strand boundary when the top is unknown. The recipe combines names at equal boundaries and keeps the contributing site IDs. The stored reference profile determines which observations enter each map; pETDuet-1 uses the recorded selection of unique cutters with a recognition length of at least six bases.

<a id="catalogpsb"></a>

## pSB1C3 {#catalogpsb}

Follow the two independently recorded primer annotations. Their direction and bp spans can be read separately from the 33 labelled cut boundaries.

{{example:map-psb}}

<a id="catalogpuc"></a>

## pUC19 {#catalogpuc}

Compare the lacZα arrow with the circular axis. The [complete pUC19 case](case-circular.md) walks through the nine features and the 33 labelled boundaries in this same image.

{{example:case-circular}}

<a id="catalogpbr"></a>

## pBR322 {#catalogpbr}

Six annotated intervals leave room to compare the backbone ruler with the external labels. The 47 selected site records give 42 distinct labelled positions.

{{example:map-pbr}}

<a id="catalogblue"></a>

## pBluescript II SK(+) {#catalogblue}

Read the reference length at the centre, then follow the exterior callouts back to the ring. The spatial order of the text along the margin can differ from the spacing between the corresponding cut boundaries.

{{example:map-blue}}

<a id="catalogpet"></a>

## pET-28a(+) {#catalogpet}

Read a short interval by following its label leader back to the correct track. The source table retains separate start and end positions for each of the sixteen features.

{{example:map-pet}}

<a id="catalogduet"></a>

## pETDuet-1 {#catalogduet}

The wider 11 × 9 in canvas accommodates twenty features, five reference primers and 54 labelled cut boundaries. This catalogue uses 58 selected site records. The independently selected dense pETDuet-1 example in the README uses 139.

{{example:map-duet}}

<a id="catalogdonr"></a>

## pDONR221 {#catalogdonr}

Follow the bands on the inner tracks before reading the 42 exterior cut positions. Some adjacent names share the same callout when their cut boundaries coincide.

{{example:map-donr}}

<a id="catalogpcdna"></a>

## pcDNA3.1(+) {#catalogpcdna}

The thirteen interval features and the 51 selected restriction observations use different location types. The table above counts each source record once even when several observations share an outer label.

{{example:map-pcdna}}

<a id="catalogtre"></a>

## pTRE-Tight-BI {#catalogtre}

Find the interval labelled as the bidirectional TRE promoter, then compare the stored strand with the drawn shape. Both sides of the marked interval can be located on the reference ruler.

{{example:map-tre}}

<a id="catalogtripz"></a>

## pTRIPZ {#catalogtripz}

Several feature names compete for space among 33 intervals. The script selects the tet operator’s feature ID for an exterior label. Follow the leader back to its own interval on the original track.

{{example:map-tripz}}

<a id="catalogcambia"></a>

## pCAMBIA1300 {#catalogcambia}

Use the 8,959 bp ruler to locate a bound feature label, then trace a neighbouring outer enzyme callout to its boundary. The two annotations can be close on the page while referring to different kinds of source positions.

{{example:map-cambia}}

<a id="catalogearley"></a>

## pEarleyGate 201 {#catalogearley}

Around a densely labelled sector, follow each short leader to its own body. The source segment endpoints and strand stay available even where a very short interval occupies only a small mark at this size.

{{example:map-earley}}

<a id="catalogcas"></a>

## pSpCas9(BB)-2A-GFP (PX458) {#catalogcas}

The four selected restriction observations occupy four boundaries, so most visible annotation labels belong to the nineteen interval features. Compare this distribution with the much denser pETDuet-1 exterior.

{{example:map-cas}}

[Draw a single-reference backbone](circular.md) · [Read the pUC19 layers](case-circular.md)
