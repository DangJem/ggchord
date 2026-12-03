To choose a table, ask what one row represents. A reference is a whole sequence. A feature, a signal value and a character occupy places on that reference. A link needs a location on each of two ends. The records below come from the bundled phage comparison, annotations and pUC19 signal.

## Declare complete references {#fields}

<div class="field-definitions">

| Field | Required? | Meaning |
| --- | --- | --- |
| `accver` | Yes | Exact sequence identifier, including the accession version where supplied. |
| `length` | Yes | Full reference length in the declared unit. |
| `sequence_unit` | For protein coordinates | `"aa"` counts amino acids. The nucleotide default is `"bp"`. |

</div>

| accver | length (bp) |
| --- | ---: |
| MT108731.1 | 64,323 |
| MT118296.1 | 32,090 |

Pass the full dictionary to `ggchord()`. A sequence can appear in a drawing with no matching intervals. Length gives its axis a meaningful end even in that case.

## Locate a feature {#features}

<div class="field-definitions">

| Field | Location kind | Meaning |
| --- | --- | --- |
| `accver`, `start`, `end` | Interval | Bounds on one reference, one-based and inclusive. Keep multipart segments together under their identity. |
| `pos` | Site | Centre of a known base or residue. |
| `cut_top`, `cut_bottom` | Cut | Interbase boundaries on each strand, counted from zero. Retain an unknown boundary as `NA`. |
| `feature_id`, `strand`, `type` | Annotation | Identity, biological strand and the class recorded by the source. |

</div>

| accver | start (bp) | end (bp) | strand | feature_id | type |
| --- | ---: | ---: | --- | --- | --- |
| MT108731.1 | 13,064 | 14,554 | + | cds-QIQ63803.1 | CDS |

This CDS comes from the installed GFF3. Its length is 1,491 bp, counting both endpoints. A label subset can carry the same `feature_id` as the feature layer.

## Match a pair of intervals {#alignments}

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `saccver` | Required | Query and subject reference IDs. |
| `qstart`, `qend`, `sstart`, `send` | Required for a span | Low and high inclusive bounds on each end of a normalized alignment. |
| `qstrand`, `sstrand`, `pident` | Where supported by the input | Biological strand on each side and measured percentage identity. |

</div>

| qaccver | qstart | qend | saccver | sstart | send | pident (%) |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| MT108731.1 | 26,298 | 51,139 | MT118296.1 | 7,121 | 31,959 | 98.612 |

The first HSP in the installed BLAST table supplies these values. The reader stores the reported directions in strand columns and preserves original endpoints in source columns. [Inspect a reverse record](import-relations.md#reverse).

## Connect two individual positions {#points}

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `qpos` | First end | Reference and single position. |
| `saccver`, `spos` | Second end | Reference and single position in the same unit. |

</div>

| qaccver | qpos (bp) | saccver | spos (bp) |
| --- | ---: | --- | ---: |
| MT108731.1 | 38,718 | MT118296.1 | 19,540 |

Here both positions are the **rounded-down midpoints** of the preceding HSP. Record this derivation if you convert a span to a line. The line retains the locations; the ribbon retains the full interval widths.

## Store a measurement or an alignment character {#measurements}

<div class="field-definitions">

| Field | Data role | Meaning |
| --- | --- | --- |
| `accver`, `start`, `end`, `value` | Interval measurement | Value with its source window and measurement unit. |
| `accver`, `alignment_column`, `symbol` | Character alignment | Row identity, column and observed character, including a gap. |

</div>

| accver | start (bp) | end (bp) | GC (%) |
| --- | ---: | ---: | ---: |
| pUC19 | 1 | 100 | 60 |

A window value can already be measured, as in this bedGraph row. Read [signals and counts](import-signals.md) before choosing a denominator. For actual letters and gaps, follow [the aligned FASTA example](residue-positions.md).

## Supply observations to their layers {#prepared}

A collection keeps the reference and named observation tables together. The example selects coding records on the two references, registers them under `features$cds`, then prints the first four rows of that component. Supply that table as layer data when you build the plot.

{{example:prepared-tables}}

[Build a first plot](installation.md#layers) · [Read sequences and annotations](import-sequences.md) · [Trace evidence after selection](evidence-operations.md)
