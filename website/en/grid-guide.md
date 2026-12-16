## Similar lengths do not establish an alignment {#ordinary}

A grid arranges characters. Ordinary rows start at local column one and retain their own lengths. Choose `DNA`, `RNA` or `AA` explicitly. No missing cells are invented. With `coord_grid()`, the table passed to `ggchord(data = ...)` defines the rows and columns. Layers can draw a subset of those cells in any order.

```{.r}
library(ggchord)
plain <- as_ggchord_grid(c(A = "ACG", B = "ACTG"), alphabet = "DNA")
head(plain)
ggchord(data = plain) +
  geom_grid() +
  coord_grid()
```

## A gap occupies a column, not a source position {#alignment}

These teaching strings are already aligned. `alignment_id` belongs to the table itself. In row A, column 3 is a gap with `pos = NA`; column 4 contains the third base. Use the prepared cells for drawing. Select the alignment before computing statistics to change the analysis set; selecting visible rows with `layout_grid()` does not change the denominator.

```{.r}
a <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), "DNA", alignment_id = "lesson")
cells <- alignment_cells(a)
head(cells)
alignment_statistics(cells)[c("column", "n_total", "n_gap", "consensus")]
ggchord(data = cells) +
  geom_grid() +
  geom_consensus() +
  geom_logo() +
  coord_grid()
```

Column 3 has two observations and one gap; T wins the nongap vote. Ties use `+`, all-gap columns use `-`. Logo frequencies use canonical letters only. A link cannot bridge wrap blocks. For an installed FASTA and a source query across a wrap, see [residue positions](residue-positions.md#gap).
