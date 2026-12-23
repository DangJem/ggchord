To read a dot plot, pick one position on each of two rulers. The horizontal ruler describes the query sequence A; the vertical one describes the subject B. Their intersection marks a pair of positions. A local alignment, commonly called an HSP, supplies a pair at each end of the match. Joining those two points makes a segment whose location and direction you can read on both rulers.

## Read a single segment from four coordinates {#draw}

The input links A at 20–40 bp to B at 30–50 bp. With both strands positive and both axes increasing, the segment rises from (20, 30) to (40, 50).

{{example:first-dotplot}}

The plot uses ordered bounds on each reference; strand evidence determines the pairing of the segment ends. When importing an HSP, retain its source fields so the ordering and strand assignments can be checked later.

## Read additional segments {#adapt}

Add two more illustrative rows. The six-base match at A 70–75 bp and B 10–15 bp is short and rises to the right. The match at A 45–56 bp and B 60–71 bp has a negative subject strand and falls to the right.

{{example:dotplot-pair}}

Keep the smaller subject coordinate in `start2` even on the minus strand. In the falling example, the query starts at 45 and pairs with subject position 71. The other end pairs 56 with 60. This distinguishes a reversal in the alignment from changing the direction of a display axis.

To explain a falling segment, compare [source strand and displayed axis direction](dotplot-axes.md).

## Read a ribbon and its matching segment {#patterns}

The top of each column shows query Q above subject S. Each letter stands for an invented 20-position block. A ribbon connects two copies of the same block. Below it, the same two intervals become a segment with Q on the horizontal axis and S on the vertical axis. Both axes increase. Follow the rust-coloured B through all five columns.

{{example:dotplot-block-patterns}}

| Column | What to look for |
| --- | --- |
| Baseline | A, B, C and D occur once in the same order and direction. Their four segments follow one rising diagonal. |
| Inversion | B points left on S. Its ribbon crosses in the middle and its segment falls from (21, 40) to (40, 21). |
| Insertion / deletion | Only S contains the grey X at 41–60. No ribbon ends there. C and D resume 20 positions higher on the subject axis. The two sequences alone leave open whether S gained the block or Q lost it. |
| Relocation | B moves past D on S. Its segment still rises across Q positions 21–40, now at S positions 61–80. |
| Duplication | One B on Q connects to two copies on S. Two parallel segments span the same Q interval at different S positions. |

These are geometric examples of possible sequence differences. With observed data, use the underlying matches and independent sequence evidence to test an evolutionary explanation.

## Put a dot at each matching pair {#words}

Slide a window five letters wide along each of two cactus DNA fragments. Wherever the two windows spell the same word, plot their starting positions with `geom_dotplot_point()`. A word that occurs twice in each fragment contributes four dots. Neighbouring matches form a diagonal, while repeats and chance matches scatter dots away from it. A longer word makes an exact match more selective. Dotter takes a related approach by scoring a window around each position pair. [Dotter paper](https://pubmed.ncbi.nlm.nih.gov/8566757/)

The two Opuntia fragments AF191659.1 and AF191658.1 come from the bundled Biopython teaching alignment. Removing alignment gaps restores the position on each original sequence. This example compares the recorded forward strands and finds 3,572 pairs of identical five-letter words. The point colour and its legend identify the first letter of the matching word. [Source alignment](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)

{{example:dotplot-word-matches}}

## Flagship figures {#flagships}

Read one cell in the four-sequence matrix as a two-axis plot. Then find the same two sequence names with their positions swapped and compare the directions of the matching segments. For importing BLAST/PAF tables, filtering evidence, and inspecting exported coordinates, see [Read alignments and relationships](import-relations.md) and [Evidence operations](evidence-operations.md) in **Data and operations**.

{{flagships:dotplot}}
