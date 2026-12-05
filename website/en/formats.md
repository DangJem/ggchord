Start with a question about your file: what does one row tell you? A row could say where a gene sits on a sequence, which part of a second sequence matches it, or how much signal was measured across a window. Each can contain numbers called start and end, yet those numbers will feed different drawing layers. Pick the kind of evidence below. If your observations are already in R, skip straight to [the smallest input tables](data.md).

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
3. [Choose the layer or scale](layer-grammar.md) that should carry the data. See [Legends and keys](legends.md) to explain mapped values to readers, and [Flexible parameters](parameters.md) to apply a named value to a reference or display instance.
4. [Measure and save](output.md) at the intended size. To trace a missing observation or inspect a statistic, use [Provenance, diagnostics and performance](diagnostics.md).
