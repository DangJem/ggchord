When comparing four complete bacteriophage genomes all-vs-all (`16` ordered cells total), exact word matches and local alignments tell two complementary stories at once. Look directly at the finished matrix first, then step through how its `952,368` forward `9`-mer starts and `78` archived BLASTN HSPs layer cleanly onto one canvas.

{{figure:case-dotplot}}

**Quick reading route:** Pick one phage along the horizontal query axis and one along the vertical subject axis. Blue-green shaded dots summarize binned `9`-mer word-start density inside `1 kb × 1 kb` squares, while crisp coloured line segments trace reported BLASTN HSPs shaded by stepped identity (`0, 50, 80, 90, 95, 100%`). Exact corner numbers print the raw unbinned word-start count inside every rectangle before aggregation.

## Two observations with distinct biological meanings {#inputs}

`find_kmer_matches()` scans the four complete FASTA records for all `952,368` pairs of forward `9`-letter word starts. Rather than overplotting nearly one million raw dots directly, this flagship aggregates hits into `1 kb × 1 kb` bins and draws the density grid via `geom_point()`—whereas routine comparisons on shorter molecules or larger `k` can pass `find_kmer_matches()` straight into `geom_dotplot_point()`. Alongside it, `flagship_dotplot_example$links` contributes the `78` reported BLASTN HSPs (longest cross-genome HSP: `24,856 bp`; `27` of `65` cross-genome HSPs span under `1,000 bp`).

{{snippet:case-dotplot:inputs}}

## Layering density bins beneath stepped-identity HSPs {#drawing}

Visual hierarchy keeps both layers readable at once: translucent `1 kb` density circles sit in the background, `geom_dotplot_segment()` draws HSPs on top using stepped `Identity (%)` bands and length-scaled linewidths, and alternating white and pale green rectangles frame every ordered phage pair cleanly—contrasting sharply with segment-only plots such as the [MUMmer tutorial](https://mummer4.github.io/tutorial/tutorial.html).

{{snippet:case-dotplot:drawing}}

## Reading cumulative axes and real aligner asymmetry {#axes}

Both axes preserve true reference lengths separated by `4,000 bp` source-unit gaps (`x_gap`, `y_gap`). Each cell corner reports the pre-binned exact word-start count.

{{snippet:case-dotplot:axes}}

Notice a textbook demonstration of exact vs. heuristic comparison on the first pair: swapping axes returns the exact same **`53,778` matching `9`-mer word starts** in both orders, yet independent BLASTN runs reported `7` HSPs in one direction and `8` HSPs in the reverse direction!

{{step:case-dotplot:pair-count}}

## Adapting this template and complete reproducible script {#map}

To adapt this matrix to your own viral or plasmid cohort, swap `genome_comparison_example$sequences` and `flagship_dotplot_example$links` for your own `read_fasta_lengths()` and `read_blast()` tables, tune `bin_width` so each axis spans `30–80` bins, and export at `13 × 12 in` (or adjust `x_gap` proportionally to sequence length). Complete runnable code follows below:

{{example:case-dotplot}}
