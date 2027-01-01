A reference length answers how far an axis should run. An annotation file answers where particular features lie. Select the input that records the quantity you need.

## Identify the reference behind an annotation {#gff3}

GFF3 is a tabular annotation format. A coding sequence (CDS) is the part of a gene that encodes protein. Line 7 of the installed example is its first CDS. Compare the identifier in the ninth field with the returned feature ID. The ordered bounds, plus strand and phase 0 appear in both records.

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
read_fasta_lengths(file, alphabet = "DNA")
```

## Draw the annotations on their own reference {#file-to-plot}

The two files above describe different molecules. The FASTA belongs to pUC19, so its 2,686 bp length cannot be used for the features on MT108731.1. The GFF3 supplies its own full-length record in the header: `##sequence-region MT108731.1 1 64323`. Use that name and length for the ruler. The reader can select just the CDS rows and pass them directly to the gene layer.

{{example:gff-to-plot}}

Find the arrow near 13,000 bp. It starts at 13,064 and ends at 14,554, just as in the printed row above. All eight CDS records in this example file use the same reference. With your own GFF3, replace `file` with its path and read the actual reference names and full lengths from its declarations or the matching FASTA. If the IDs disagree, check which reference and version each file describes before combining them.

## Read FASTA lengths, GenBank bundles and protein signatures {#genbank-signatures}

Beyond GFF3, three common sequence-and-annotation readers return canonical `ggchord` tables directly from bundled tutorial files: **`read_fasta_lengths()`** (optionally declare `alphabet = "DNA"` or `"AA"`), **`read_genbank()`** (returning a `ggchord_import` bundle containing both `$sequences` and `$features`), and **`read_signature_matches()`** (for InterProScan / Pfam protein domain hits).

{{example:import-genbank-fasta}}

## Choose the reader that preserves the source record {#formats}

| Source | What to retrieve | Detail to check |
| --- | --- | --- |
| GFF3 | [Feature rows](../../man/read_gff3.Rd) | Parent IDs, strand, phase, and `transl_table`. Unsupported `transl_except` or frameshift entries error explicitly instead of translating with the standard code. |
| GenBank | [Sequence dictionary and annotations](../../man/read_genbank.Rd) | The optional Biopython decoder supplies `sequences` and `features$annotation`. Inspect joined locations. |
| BED | [Feature intervals](../../man/read_bed.Rd) | A half-open file interval becomes a one-based closed interval. BED12 block membership is retained. |
| VCF | [Variants and source dictionary](../../man/read_vcf.Rd) | The optional VariantAnnotation reader keeps reference spans and alternative alleles. Inspect missing dictionary lengths and unplaced records. |

Compare IDs with the [reference table](data.md#fields), then choose [a local coding window](projection.md) or [a complete circular map](circular.md).
