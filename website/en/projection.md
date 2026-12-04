Suppose you have found a coding sequence (CDS) and want to answer two questions. Where does it sit in a small window around the gene? Which genomic bases encode its second and third amino acids? The first question only changes the origin of a ruler. The second needs the direction and reading frame of the coding sequence. Use one short minus-strand CDS for both so the two calculations are easy to compare.

## Locate a named coding region and keep its flanks {#window}

Pass the feature ID g1 to `find_ggchord_loci()` with five flanking bases on each side. On the 100 bp reference the resulting window runs from 26 to 53. Focus the collection on that window and inspect the feature row.

Inspect the selected window before cropping. The 5 bp on either side extend beyond the two gene ends. The final table lets you compare the original interval and its position inside that window.

{{step:focus-annotation:flanks}}

Focus the data collection on this window. Read the two original columns and the two local columns in the resulting feature row.

{{example:focus-annotation}}

Source base 26 becomes local position 1. Subtracting 25 from each endpoint turns 31–48 into 6–23. The output keeps the original endpoints, feature ID and minus strand.

## Project a protein interval through the CDS {#cds}

With phase zero, the first codon on the minus strand runs from base 48 down to 46. Amino acid 2 occupies bases 43–45 and amino acid 3 occupies 40–42. Projecting the interval 2–3 therefore returns A 40–45 on the minus strand.

Read the input in amino acids first. Residues 2–3 are counted along the parent translation. On this reverse-strand CDS, moving along the protein means walking toward smaller DNA positions. Compare those units with the projected endpoints below.

{{step:project-residues:protein}}

Build the coding model and project that interval. Read the DNA limits together with the strand in the final row.

{{example:project-residues}}

## Preserve segments and read the evidence for a translation {#segments}

For a split CDS, keep every annotated segment, its strand and phase in transcript order. Projection across a junction can yield several genomic pieces. `translate_ggchord_cds()` also needs the actual nucleotide sequence to recover the amino acids; record the genetic code used. A gapped protein HSP may establish outer spans without identifying an exact nucleotide for each aligned column. Use [a character alignment](residue-positions.md) when exact column correspondence matters.
