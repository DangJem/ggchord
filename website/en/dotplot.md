A dot plot maps the query sequence onto the horizontal axis and the subject sequence onto the vertical axis. Every point `(x, y)` represents a pair of coordinates; a local alignment (HSP) connects its start pair to its end pair as a diagonal segment whose slope immediately reveals relative orientation.

## Read a single segment from four coordinates {#draw}

This one-row HSP links A (`20–40 bp`) to B (`30–50 bp`). With both strands positive and both axes increasing, the segment rises cleanly from `(20, 30)` to `(40, 50)`.

{{example:first-dotplot}}

Bounds stay ascending (`start <= end`, `start2 <= end2`); `strand` and `strand2` decide which ends pair together. Keeping original source fields alongside canonical bounds lets you audit every slope against the raw alignment table.

## Read additional segments {#adapt}

Add two more matches: a short 6 bp forward match (`A 70–75` vs. `B 10–15`) that rises steeply to the right, and a reverse-strand match (`A 45–56` vs. `B 60–71`, `strand2 = "-"`) that falls from `(45, 71)` down to `(56, 60)`.

{{example:dotplot-pair}}

Recording `start2 <= end2` even on the minus strand separates a biological inversion from flipping a display axis — compare both effects in [source strand vs. displayed axis direction](dotplot-axes.md).

## Read ribbons alongside their dot-plot signatures {#patterns}

Each column below compares two synthetic sequences Q and S composed of 20-position blocks: collinear ribbons on top, the exact same intervals projected in `coord_dotplot()` underneath. Follow the rust-coloured **B** block across all five structural scenarios.

{{example:dotplot-block-patterns}}

| Pattern | Visual signature in `coord_dotplot()` |
| --- | --- |
| Baseline | A, B, C, D lie along one unbroken rising diagonal. |
| Inversion | B reverses on S; its ribbon twists and its segment falls from `(21, 40)` to `(40, 21)`. |
| Indel | An inserted block X on S shifts C and D upward by 20 positions, opening a vertical offset. |
| Relocation | B moves past D on S, keeping a rising slope shifted up to `61–80`. |
| Duplication | One copy of B on Q matches two copies on S, producing two parallel segments above `21–40`. |

## Plot exact k-mer word matches {#words}

Before running a gapped aligner, scanning exact k-mer words with `find_kmer_matches()` and plotting them via `geom_dotplot_point()` exposes contiguous diagonals, tandem repeats, and fine-scale divergence. Below, exact 5-letter forward matches between two bundled *Opuntia* chloroplast sequences (`AF191659.1` and `AF191658.1`, gaps removed from the [Biopython teaching alignment](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)) form a sharp main diagonal surrounded by background word hits, just like classical dot-matrix tools such as [Dotter](https://pubmed.ncbi.nlm.nih.gov/8566757/).

{{example:dotplot-word-matches}}

Next: separate biological inversions from flipped display axes and learn `x_gap` vs. `x_group_gap` units in [Axis direction, ordering and gaps](dotplot-axes.md).

## Flagship figures {#flagships}

Examine a four-sequence all-vs-all matrix uniting binned exact k-mer clouds with BLASTN HSP segments. For importing BLAST/PAF tables and filtering alignments, see [Read alignments and relationships](import-relations.md) and [Evidence operations](evidence-operations.md).

{{flagships:dotplot}}
