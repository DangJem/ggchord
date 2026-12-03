Compare two positions in the drawing only after identifying their coordinate spaces. A nucleotide, a cut between nucleotides, a column of an alignment and a point measured on the device each have a different meaning.

## Count residues and boundaries {#units}

A one-based closed interval from 1 to 100 contains 100 bases or amino acids. The centre of base 1 is a site at `pos = 1`. The boundary before it is cut 0; the boundary after it is cut 1. A motif beginning at the first base can have distinct top and bottom strand cuts. When a boundary is unknown, retain the known recognition position and leave the missing cut as `NA`.

| Space | Example | Meaning |
| --- | --- | --- |
| Reference | pUC19, bases 146–469 | The recorded lacZα interval on the full sequence. |
| Local window | Bases 11–334 after adding ten flanking bases | The same coding interval inside a selected view. |
| Display | Normalised panel coordinates, e.g. `x = 0.5`, `y = 0.5` | The centre of the panel at the specified device size. |

[Reproduce this coordinate conversion](projection.md#window). A position query accepts normalised panel coordinates. An offset in millimetres sets the physical distance between a graphic and its anchor. Native protein coordinates use aa. A [CDS projection](projection.md#cds) supplies genomic bases when the biological correspondence is known.

## Select a particular displayed copy {#identity}

Here the left and right ends of each ribbon select a displayed copy of a reference. Follow the same accession label on the repeated rows. Giving a backbone a second place in the layout creates another target for an endpoint; it does not add an observation to the source table.

{{example:layout-instances}}

Use `accver` to identify the sequence, an annotation ID to identify a feature, and a layer ID to specify which layer to query. Select `instance_id` from a position query to recover an individual window or wrapped line. In a Fusion, the panel path identifies the child view; on a dot plot the query must specify the axis. [Query a wrapped line](residue-positions.md#query).
