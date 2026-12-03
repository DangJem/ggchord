A smaller view and a change of biological coordinate system solve different problems. A window gives an interval a local origin. A CDS model links amino-acid positions to their parent nucleotides. The same pUC19 coding feature illustrates both operations.

## Locate a named coding region and keep its flanks {#window}

Select lacZα by its recorded type and name, then pass its actual feature ID to `find_ggchord_loci()`. Request 10 bp upstream and downstream, and use the resulting window to focus the collection. The selected annotation retains the minus strand.

{{example:focus-annotation}}

Compare source bases 146–469 with local positions 11–334. Other overlapping features may also enter the window. The window supplies a shared local coordinate frame; feature identity and source coordinates remain available for joins and labels.

## Project a protein interval through the CDS {#cds}

For this complete reverse-strand CDS, phase is zero and the genetic code is 11. Build the model from the annotation, then request the illustrative amino-acid interval 2–5. Four residues project to twelve bases at 455–466 on pUC19. The increasing genomic bounds and the minus biological strand are both needed to interpret the result.

{{example:project-residues}}

## Preserve segments and read the evidence for a translation {#segments}

For a split CDS, keep every annotated segment, its strand and phase in transcript order. Projection across a junction can yield several genomic pieces. `translate_ggchord_cds()` also needs the actual nucleotide sequence to recover the amino acids; record the genetic code used. A gapped protein HSP may establish outer spans without identifying an exact nucleotide for each aligned column. Use [a character alignment](residue-positions.md) when exact column correspondence matters.
