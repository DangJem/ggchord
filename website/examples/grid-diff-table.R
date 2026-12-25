library(ggchord)

aln <- as_ggchord_alignment(
  c(
    Ref  = "MVTVEEVRKAQ",
    Seq2 = "MVTVEEIRKAQ",
    Seq3 = "M-TVEEVRKTQ"
  ),
  alphabet = "AA", alignment_id = "diff"
)

diffs <- alignment_differences(aln, reference = "Ref")
print(diffs)
