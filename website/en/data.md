These teaching tables use two references, A (100 bp) and B (80 bp). Each feature row belongs to one reference. Each link row names both of its ends. The last example puts the two references, two genes and one interval pair in a collection.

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
| A | 100 |
| B | 80 |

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

| accver | start (bp) | end (bp) | strand | feature_id |
| --- | ---: | ---: | --- | --- |
| A | 60 | 75 | + | g1 |
| B | 12 | 20 | - | g2 |

Counting both endpoints gives 16 bp for g1 and 9 bp for g2. The strand distinguishes their biological directions. A label layer can reuse the same `feature_id` to identify either gene.

## Match a pair of intervals {#alignments}

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `saccver` | Required | Query and subject reference IDs. |
| `qstart`, `qend`, `sstart`, `send` | Required for a span | Low and high inclusive bounds on each end of a normalized alignment. |
| `qstrand`, `sstrand`, `pident` | Where supported by the input | Biological strand on each side and measured percentage identity. |

</div>

| qaccver | qstart | qend | saccver | sstart | send |
| --- | ---: | ---: | --- | ---: | ---: |
| A | 20 | 40 | B | 30 | 50 |

One ribbon spans bases 20–40 on A and 30–50 on B. Both intervals are 21 bp long. For a file that records direction separately, [inspect a reverse-strand record](import-relations.md#reverse).

## Connect two individual positions {#points}

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `qpos` | First end | Reference and single position. |
| `saccver`, `spos` | Second end | Reference and single position in the same unit. |

</div>

| qaccver | qpos (bp) | saccver | spos (bp) |
| --- | ---: | --- | ---: |
| A | 30 | B | 40 |

The midpoint of 20–40 is 30 and the midpoint of 30–50 is 40. A line between these two sites shows their positions. Use the interval pair above when the drawing also needs the span at each end.

## Store a measurement or an alignment character {#measurements}

<div class="field-definitions">

| Field | Data role | Meaning |
| --- | --- | --- |
| `accver`, `start`, `end`, `value` | Interval measurement | Value with its source window and measurement unit. |
| `accver`, `alignment_column`, `symbol` | Character alignment | Row identity, column and observed character, including a gap. |

</div>

| accver | start (bp) | end (bp) | value (arbitrary units) |
| --- | ---: | ---: | ---: |
| A | 1 | 10 | 3 |

Here 3 is an illustrative signal across bases 1–10. [Read a measured GC window](import-signals.md) to see a value with units from a file. A character observation instead records a single alignment column and symbol, as in [the gap at column 343](residue-positions.md).

## Supply observations to their layers {#prepared}

The collection stores the two feature rows in `features$genes` and the interval pair in `links$matches`. Retrieve the named component to check its rows or use it as layer data.

{{example:prepared-tables}}

[Build a first plot](installation.md#layers) · [Read sequences and annotations](import-sequences.md) · [Trace evidence after selection](evidence-operations.md)
