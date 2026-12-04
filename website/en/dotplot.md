A dot plot draws one segment per alignment (HSP). A supplies x, B supplies y, and the two full reference lengths set the axes. Start with one illustrative alignment.

## Read a single segment from four coordinates {#draw}

The input links A at 20–40 bp to B at 30–50 bp. With both strands positive and both axes increasing, the segment rises from (20, 30) to (40, 50).

{{example:first-dotplot}}

The plot uses ordered bounds on each reference; strand evidence determines the pairing of the segment ends. When importing an HSP, retain its source fields so the ordering and strand assignments can be checked later.

## Read additional segments {#adapt}

Add two more illustrative rows. The six-base match at A 70–75 bp and B 10–15 bp is short and rises to the right. The match at A 45–56 bp and B 60–71 bp has a negative subject strand and falls to the right.

{{example:dotplot-pair}}

Keep the smaller subject coordinate in `sstart` even on the minus strand. In the falling example, the query starts at 45 and pairs with subject position 71. The other end pairs 56 with 60. This distinguishes a reversal in the alignment from changing the direction of a display axis.

To explain a falling segment, compare [source strand and displayed axis direction](dotplot-axes.md).
