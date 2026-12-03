A single-sequence circular map puts the complete reference on one closed path. Start with the annotated pUC19 plasmid, 2,686 bp long. The example runs directly from the bundled record.

## Draw and orient the pUC19 backbone {#draw}

The reference table supplies the accession and complete length; `geom_seq()` draws a double backbone. The default `start_angle = 0` in `coord_circular()` puts the origin at twelve o’clock. Locate the 500 bp tick and follow the increasing ticks clockwise. Base 2,686 is next to base 1.

{{example:puc-backbone}}

## Add annotation while keeping the same origin {#adapt}

Add the nine feature rows as a separate layer. The long AmpR CDS spans 1,626–2,486 bp. The short features near the multiple cloning site cluster on the other side. For a different plasmid, replace both the reference and the feature table and make sure the accession agrees in both.

{{example:first-circular}}

Next, [read feature intervals across the origin](circular-intervals.md), or open [the complete pUC19 map](case-circular.md) to find a specific annotation.
