To draw two sequences and a match, start by separating two questions. What sequences are available, and what was observed on them? Suppose A is 100 base pairs (bp) long and B is 80. Those two facts are enough to draw the rulers. A gene needs an address on one ruler. A match needs an address at both ends. Each section starts with one or two input records. Read a row as something you could point to in the drawing, then use the field guide below it to check a column name or unit.

## Declare complete references {#fields}

Start by listing the rulers themselves. If the last known annotation ends at base 75 of A, you still need to draw bases 76–100. A complete reference length provides that part too. The name in the first column is how later rows will find the right ruler.

| accver | length (bp) |
| --- | ---: |
| A | 100 |
| B | 80 |

Pass this reference table to `ggchord()`. A sequence can appear in a drawing with no matching intervals. Length gives its axis a meaningful end even in that case.

The fields below identify a reference and give the units for its length.

<div class="field-definitions">

| Field | Required? | Meaning |
| --- | --- | --- |
| `accver` | Yes | Exact sequence identifier, including the accession version where supplied. |
| `length` | Yes | Full reference length in the declared unit. |
| `sequence_unit` | For protein coordinates | `"aa"` counts amino acids. The nucleotide default is `"bp"`. |

</div>

## Locate a feature {#features}

Read the first row of the example below as “on A, from 60 through 75, there is a feature called g1”. The sequence name and the feature name do different jobs. Many features can all share A as their reference, while each can have its own label and strand.

| accver | start (bp) | end (bp) | strand | feature_id |
| --- | ---: | ---: | --- | --- |
| A | 60 | 75 | + | g1 |
| B | 12 | 20 | - | g2 |

Counting both endpoints gives 16 bp for g1 and 9 bp for g2. The strand distinguishes their biological directions. A label layer can reuse the same `feature_id` to identify either gene.

The fields below cover intervals, individual sites and cut boundaries. The two gene rows above use the interval fields.

<div class="field-definitions">

| Field | Location kind | Meaning |
| --- | --- | --- |
| `accver`, `start`, `end` | Interval | Bounds on one reference, one-based and inclusive. Keep multipart segments together under their identity. |
| `pos` | Site | Centre of a known base or residue. |
| `cut_top`, `cut_bottom` | Cut | Interbase boundaries on each strand, counted from zero. Retain an unknown boundary as `NA`. |
| `feature_id`, `strand`, `type` | Annotation | Identity, biological strand and the class recorded by the source. |

</div>

## Match a pair of intervals {#alignments}

Read the columns in two groups. The prefix `q` means query, the sequence being compared; `s` means subject, its partner. One row must name both partners because a pair cannot be reconstructed just from a list of unrelated features on A and B.

| qaccver | qstart | qend | saccver | sstart | send |
| --- | ---: | ---: | --- | ---: | ---: |
| A | 20 | 40 | B | 30 | 50 |

One ribbon spans bases 20–40 on A and 30–50 on B. Both intervals are 21 bp long. For a file that records direction separately, [inspect a reverse-strand record](import-relations.md#reverse).

Use the paired fields below to locate the two ends and, when available, retain what the alignment measured.

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `saccver` | Required | Query and subject reference IDs. |
| `qstart`, `qend`, `sstart`, `send` | Required for a span | Low and high inclusive bounds on each end of a normalized alignment. |
| `qstrand`, `sstrand`, `pident` | Where supported by the input | Biological strand on each side and measured percentage identity. |

</div>

## Connect two individual positions {#points}

Imagine marking the middle of each interval with a pin. To join just the pins, record one position on A and one on B.

| qaccver | qpos (bp) | saccver | spos (bp) |
| --- | ---: | --- | ---: |
| A | 30 | B | 40 |

The midpoint of 20–40 is 30 and the midpoint of 30–50 is 40. A line between these two sites shows their positions. Use the interval pair above when the drawing also needs the span at each end.

For an observed pair of individual positions, enter the two positions directly in these fields.

<div class="field-definitions">

| Field | Role | Meaning |
| --- | --- | --- |
| `qaccver`, `qpos` | First end | Reference and single position. |
| `saccver`, `spos` | Second end | Reference and single position in the same unit. |

</div>

## Store a measurement or an alignment character {#measurements}

Suppose you measured a signal across the first ten bases of A. One row can store both the place where it was measured and the value you obtained.

| accver | start (bp) | end (bp) | value (arbitrary units) |
| --- | ---: | ---: | ---: |
| A | 1 | 10 | 3 |

Here 3 is an illustrative signal across bases 1–10. [Read a measured GC window](import-signals.md) to see a value with units from a file. A character observation instead records a single alignment column and symbol, as in [the gap at column 343](residue-positions.md).

For a signal, record the unit of the value as well as the bounds of its window. For an alignment character, the column and the observed symbol identify the measurement instead.

<div class="field-definitions">

| Field | Data role | Meaning |
| --- | --- | --- |
| `accver`, `start`, `end`, `value` | Interval measurement | Value with its source window and measurement unit. |
| `accver`, `col`, `letter`, `pos` | Character alignment | Sequence row, alignment column, observed letter or gap, and its source position (missing for a gap). |

</div>

## Supply observations to their layers {#prepared}

The collection stores the two feature rows in `features$genes` and the interval pair in `links$matches`. Retrieve the named component to check its rows or use it as layer data.

{{example:prepared-tables}}

The printed result shows the two genes. Find g1 there, then read the match from the `hit` table in the code above. Their A endpoints differ: g1 starts at 60, while the match ends at 40. A plotting layer that receives the gene rows can draw g1. A ribbon layer needs the paired interval row to know where its other end belongs.

[Build a first plot](installation.md#layers) · [Read sequences and annotations](import-sequences.md) · [Trace evidence after selection](evidence-operations.md)
