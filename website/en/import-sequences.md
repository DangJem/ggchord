A reference length answers how far an axis should run. An annotation file answers where particular features lie. Select the input that records the quantity you need.

## Identify the reference behind an annotation {#gff3}

Line 7 of the installed GFF3 is its first CDS. Compare the identifier in the ninth field with the returned feature ID. The ordered bounds, plus strand and phase 0 appear in both records.

```text
MT108731.1	Genbank	CDS	13064	14554	.	+	0	ID=cds-QIQ63803.1;Dbxref=NCBI_GP:QIQ63803.1;Name=QIQ63803.1;Note=ORF46;gbkey=CDS;product=hypothetical protein;protein_id=QIQ63803.1;transl_table=11
```

{{example:installed-gff}}

Read this row as a sentence. The CDS has a protein identifier, and its genomic address is on MT108731.1. Other CDS rows can name different proteins while using that same reference. If you want an axis that extends beyond the last CDS, look for the total sequence length in a reference record. The FASTA example below illustrates that separate job with a short plasmid.

## Read the complete sequence {#reference}

The header and first 16 bases of the installed pUC19 FASTA are shown below. `read_fasta_lengths()` reads the whole file and returns the ID pUC19.dna and length 2,686 bp when the unit is declared as bp. Use `keep_sequence = TRUE` when the next step needs the letters. Check the header ID before joining this sequence to another file.

```text
>pUC19.dna  (2686 bp)
TCGCGCGTTTCGGTGA
```

```{.r}
library(ggchord)
file <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
read_fasta_lengths(file, sequence_unit = "bp")
```

## Choose the reader that preserves the source record {#formats}

| Source | What to retrieve | Detail to check |
| --- | --- | --- |
| GFF3 | [Feature rows](../../man/read_gff3.Rd) | Parent IDs, strand and phase. An unknown strand stays unknown. |
| GenBank | [Sequence dictionary and annotations](../../man/read_genbank.Rd) | The optional Biopython decoder supplies `sequences` and `features$annotation`. Inspect joined locations. |
| BED | [Feature intervals](../../man/read_bed.Rd) | A half-open file interval becomes a one-based closed interval. BED12 block membership is retained. |
| VCF | [Variants and source dictionary](../../man/read_vcf.Rd) | The optional VariantAnnotation reader keeps reference spans and alternative alleles. Inspect missing dictionary lengths and unplaced records. |

Compare IDs with the [reference table](data.md#fields), then choose [a local coding window](projection.md) or [a complete circular map](circular.md).
