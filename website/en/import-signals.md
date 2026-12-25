Two tracks can look much alike on a finished figure yet come from very different observations. A file might already tell you that a window is 60% GC. A list of matching regions only tells you which bases they span; to report the fraction covered, you must also count bases and choose a denominator. First read a measured value from a file. Then use a 15-base example small enough to count the covered bases by hand.

## Read the boundaries of a measured window {#coordinates}

The track header identifies the measurement as GC percentage. Compare the first data line with the reader output. The file counts from 0 and excludes the end, so the interval covers bases 1–100 inclusive, with a value of 60%.

```text
track type=bedGraph name="pUC19 GC (%)"
pUC19	0	100	60
```

{{example:installed-signal}}

## Draw a measured signal {#display}

For interval bars, map the midpoint to `pos`, the inclusive length to `width`, and the measurement to `y`. For a continuous colour strip map the measurement to `fill`. Label the value axis or colour key with its units. A [shared track](tracks.md) places a line and bars on the same scale. BigWig supplies the same core fields through [the optional rtracklayer reader](../../man/read_bigwig.Rd). A gap in a BigWig can mean a value was never supplied.

## Calculate coverage from the observed spans {#coverage}

On a 15 bp reference A, intervals 2–6 and 5–9 together cover bases 2 through 9. The 1–10 window has eight distinct covered bases, so its fraction is 8/10. The interval 12–14 covers three bases in the shortened 11–15 window, giving 3/5.

{{example:coverage-pair}}

Compare this fraction with the raw GC percentage above. GC was supplied as a measured value for pUC19. Here the input supplies only interval endpoints on A, and the statistic computes a fraction of distinct covered positions. Counting the overlap twice would yield ten hits on eight distinct bases in the first window.

## Compare subjects on a common scale {#domains}

Label the three intervals above as matches to B. Add a single interval, 1–3, for subject C, then split the plot by subject. On the shared 0–1 scale, B covers 0.8 and 0.6 of the two windows, while C covers 0.3 and 0.

{{example:coverage-facets}}

## Inspect the denominator and contributing records {#members}

Inspect `covered`, `denominator` and `source_rows` in the statistic for the named layer. Rows 1 and 2 contribute to 8/10 in the first window. Row 3 contributes to 3/5 in the last. Mean depth counts repeated coverage and answers a different question.

{{example:window-members}}

## Read BED, BEDPE, BigWig and VCF inputs together {#bed-vcf-bigwig}

The remaining tabular and binary genomic readers convert half-open 0-based coordinates (`read_bed()`, `read_bedpe()`, `read_bigwig()`) and variant records (`read_vcf()`) into ascending one-based closed intervals ready for feature, link, or track layers.

{{example:import-bed-vcf-signals}}

[Trace all five stages](diagnostics.md) · [Choose a physical output size](output.md)
