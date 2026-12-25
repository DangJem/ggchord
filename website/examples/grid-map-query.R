library(ggchord)

aln <- as_ggchord_alignment(
  c(Ref = "GGAATTCCATGCTAG", Mut = "GGAA--CCATGCTAG"),
  alphabet = "DNA", alignment_id = "lookup"
)

pts <- data.frame(seq_id = c("Ref", "Mut", "Mut", "Mut"), pos = c(5, 4, 5, 6))
res <- map_alignment_position(aln, pts, from = "source", to = "alignment")
print(res)
