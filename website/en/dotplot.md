To read a dot plot, pick one position on each of two rulers. The horizontal ruler describes the query sequence A; the vertical one describes the subject B. Their intersection marks a pair of positions. A local alignment, commonly called an HSP, supplies a pair at each end of the match. Joining those two points makes a segment whose location and direction you can read on both rulers.

## Read a single segment from four coordinates {#draw}

The input links A at 20–40 bp to B at 30–50 bp. With both strands positive and both axes increasing, the segment rises from (20, 30) to (40, 50).

{{example:first-dotplot}}

The plot uses ordered bounds on each reference; strand evidence determines the pairing of the segment ends. When importing an HSP, retain its source fields so the ordering and strand assignments can be checked later.

## Read additional segments {#adapt}

Add two more illustrative rows. The six-base match at A 70–75 bp and B 10–15 bp is short and rises to the right. The match at A 45–56 bp and B 60–71 bp has a negative subject strand and falls to the right.

{{example:dotplot-pair}}

Keep the smaller subject coordinate in `sstart` even on the minus strand. In the falling example, the query starts at 45 and pairs with subject position 71. The other end pairs 56 with 60. This distinguishes a reversal in the alignment from changing the direction of a display axis.

To explain a falling segment, compare [source strand and displayed axis direction](dotplot-axes.md).

## Put a dot at each matching pair {#words}

Slide a window five letters wide along each of two cactus DNA fragments. Wherever the two windows spell the same word, plot their starting positions with `geom_dotplot_point()`. A word that occurs twice in each fragment contributes four dots. Neighbouring matches form a diagonal, while repeats and chance matches scatter dots away from it. A longer word makes an exact match more selective. Dotter takes a related approach by scoring a window around each position pair. [Dotter paper](https://pubmed.ncbi.nlm.nih.gov/8566757/)

The two Opuntia fragments AF191659.1 and AF191658.1 come from the bundled Biopython teaching alignment. Removing alignment gaps restores the position on each original sequence. This example compares the recorded forward strands and finds 3,572 pairs of identical five-letter words. The point colour and its legend identify the first letter of the matching word. [Source alignment](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)

{{example:dotplot-word-matches}}

## Flagship figures {#flagships}

Read one cell in the four-sequence matrix as a two-axis plot. Then find the same two sequence names with their positions swapped and compare the directions of the matching segments.

{{flagships:dotplot}}
