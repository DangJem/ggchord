Choose a reader by comparing a line from your file with the examples below. To trace a value through a figure, follow the short tables in the second section from their source coordinates to the displayed layer.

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

1. [Identify the tables](data.md) and their [coordinate units and identities](coordinates-identity.md). Check a known endpoint against the original file.
2. [Validate and select evidence](evidence-operations.md), then [focus a window or project residues](projection.md) when the question concerns one region.
3. [Choose the layer or scale](layer-grammar.md) that should carry the data. [Flexible parameters](parameters.md) explain how a named value applies to a particular reference or display instance.
4. [Measure and save](output.md) at the intended size. To trace a missing observation or inspect a statistic, use [Provenance, diagnostics and performance](diagnostics.md).
