**Data and operations** is the companion reference to the **Plotting guide**. Use it whenever a topic cuts across multiple coordinate systems: importing files into canonical tables, manipulating intervals and sequences, controlling shared layer/scale/layout/track mechanisms, or measuring and exporting final figures.

Start with a question about your data or workflow. If your observations are already in R, skip straight to [the smallest input tables](data.md) or [standard tables](standard-tables.md).

<a id="inputs"></a>

## Choose a reader from the evidence in your file {#inputs}

| Input | What it can provide | Read next |
| --- | --- | --- |
| FASTA, GFF3, GenBank, BED, VCF | Complete references, annotation segments or source variant positions | [Read sequences and annotations](import-sequences.md) |
| BLAST, PAF, BEDPE, chain, delta, memberships | Interval pairs, aligned blocks or group membership | [Read alignments and relationships](import-relations.md) |
| bedGraph, BigWig, input intervals for counting | Measured values or inputs to a window statistic | [Read signals and window statistics](import-signals.md) |
| Aligned FASTA, registered letters, CDS annotation | Alignment columns, their source positions or a protein-to-genome correspondence | [Character positions](residue-positions.md) · [Projection](projection.md) |

<span id="reader-results"></span>
<a id="results"></a>

## Follow a record through the figure {#results}

1. **Tables and file readers**: [Identify the tables](data.md) and review the [standard tables and field dictionary](standard-tables.md). Check a known endpoint against the original file.
2. **Coordinates, evidence and operations**: Verify [coordinate units and identities](coordinates-identity.md), [validate and select evidence](evidence-operations.md), [focus windows or project residues](projection.md), and inspect [character positions](residue-positions.md).
3. **Cross-coordinate plotting mechanisms**: Learn [layer grammar](layer-grammar.md), [arrange sequence backbones](multi-sequence-layout.md), [arrange features and bind labels](annotations.md), customize [feature shapes](feature-shapes.md), [connect positions and intervals](multi-sequence-links.md), add [quantitative tracks](tracks.md), separate [colours and scoped scales](styling.md) / [scale scope](scale-scope.md), control [legends and keys](legends.md), and apply [flexible parameters](parameters.md).
4. **Output, queries and diagnostics**: [Measure and save](output.md) at the intended physical size. To trace a missing observation or inspect a statistic, use [Provenance, diagnostics and performance](diagnostics.md).
