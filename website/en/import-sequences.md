A reference length answers how far an axis should run. An annotation file answers where particular features lie. Select the input that records the quantity you need.

## Identify the reference behind an annotation {#gff3}

Read the installed GFF3 and inspect its CDS rows. The sequence ID is MT108731.1. A CDS at 13,064–14,554 bp carries the GFF3 identifier cds-QIQ63803.1 and a plus strand. Keep identifiers, phase and segment membership when working with a split CDS.

{{example:installed-gff}}

## Read the complete sequence {#reference}

`read_fasta_lengths()` reads the sequence name and the length of its characters from FASTA. Add `keep_sequence = TRUE` when a later view needs actual letters. The pUC19 FASTA has 2,686 bases. Check its header as well as the length before joining it to another file under a different name.

```{.r}
library(ggchord)
file <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
read_fasta_lengths(file)
```

## Choose the reader that preserves the source record {#formats}

| Source | What to retrieve | Detail to check |
| --- | --- | --- |
| GFF3 | [Feature rows](../../man/read_gff3.Rd) | Parent IDs, strand and phase. An unknown strand stays unknown. |
| GenBank | [Sequence dictionary and annotations](../../man/read_genbank.Rd) | The optional Biopython decoder supplies `sequences` and `features$annotation`. Inspect joined locations. |
| BED | [Feature intervals](../../man/read_bed.Rd) | A half-open file interval becomes a one-based closed interval. BED12 block membership is retained. |
| VCF | [Variants and source dictionary](../../man/read_vcf.Rd) | The optional VariantAnnotation reader keeps reference spans and alternative alleles. Inspect missing dictionary lengths and unplaced records. |

Compare IDs with the [reference table](data.md#fields), then choose [a local coding window](projection.md) or [a complete circular map](circular.md).
