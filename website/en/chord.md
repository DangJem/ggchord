Start with two complete phage genomes. An arc measures positions along one genome. You can read their lengths before adding any observations.

## Place the two references on the circle {#backbones}

Select MT108731.1 (64,323 bp) and MT118296.1 (32,090 bp) from the bundled reference table. `geom_seq()` draws the backbones and `coord_chord()` projects them onto arcs. The accession labels identify the arcs after they move. The longer arc occupies about twice the length of the shorter one.

{{example:first-backbones}}

Find 20,000 bp on both arcs. It lies much closer to the end of the shorter genome. An interval table alone cannot tell you where a genome ends; supply a complete length for every accession.

## Locate a coding interval {#features}

The CDS at 13,064–14,554 bp on MT108731.1 lies on the plus strand. [Add the first gene layer](chord-features.md) to place the arrow. The worked plot below includes the comparison interval as a landmark.

{{example:first-features}}

## Trace one observed alignment {#draw}

The first HSP for this ordered pair connects 26,298–51,139 bp on the longer reference to 7,121–31,959 bp on the shorter one. Follow the edges of the ribbon and read both intervals against the ticks.

{{example:first-chord}}

## Use your own references {#adapt}

Supply `accver` and the complete `length` in matching units. Select observations by the same accession strings, including any version suffix. The [data tables](data.md) show these fields side by side. Continue to [strand and gene placement](chord-features.md).
