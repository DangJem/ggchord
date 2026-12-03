A local alignment segment specifies the two spans covered by a match. To identify the character at a particular column, read an actual aligned string or an explicitly registered sequence. Two examples below use different evidence: gapped Opuntia fragments and a mapped coding sequence from the Fusion figure.

## Find the first gap in an aligned FASTA {#gap}

Read the installed Opuntia alignment with the DNA alphabet. In the first row, alignment column 343 is a gap. Keep that column when comparing rows. Its source position is missing, and the next character, T, occupies column 344 but position 343 in this fragment.

{{example:alignment-gaps}}

The file supplies fragment strings. Without a genomic start and strand, the reader reports `source_scope = "fragment"`. For coordinates on a complete genome, provide the known source identity, first nongap position and strand; a complete forward sequence can also be supplied for verification. See [the aligned FASTA reader](../../man/read_aligned_fasta.Rd).

## Query a position on a wrapped display {#query}

The Fusion example includes 60 real bases with a source accession and position for every cell. Display them in lines of 20 columns, register the plot and measure it once. Query the source coordinate of alignment column 22, then pass the returned instance ID back into the same measured layout.

{{example:wrapped-position-query}}

On OQ646790.1, source base 11,027 appears in the displayed instance for columns 21–40. Use the returned ID when several copies of a source can match. For a pure source-to-column lookup without a drawing, [query the alignment table](../../man/map_alignment_position.Rd). [Explore the six-panel figure](case-fusion.md).
