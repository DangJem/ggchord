library(ggchord)

# Read BED intervals, BEDPE paired links, BigWig signal tracks, and VCF variants
bed_file <- tempfile(fileext = ".bed")
writeLines(c(
  "chr1\t99\t250\tpromoter_A\t85\t+",
  "chr1\t400\t720\texon_1\t95\t-"
), bed_file)

bedpe_file <- tempfile(fileext = ".bedpe")
writeLines(c(
  "chr1\t100\t220\tchr2\t300\t420\tlink_1\t92\t+\t-"
), bedpe_file)

vcf_file <- tempfile(fileext = ".vcf")
writeLines(c(
  "##fileformat=VCFv4.2",
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
  "chr1\t150\trs1\tA\tG\t99\tPASS\t.",
  "chr1\t420\trs2\tATG\tA\t80\tPASS\t."
), vcf_file)

bw_file <- system.file("extdata", "pUC19-gc-100.bw", package = "ggchord")

bed_tbl <- read_bed(bed_file)
bedpe_tbl <- read_bedpe(bedpe_file)
vcf_import <- read_vcf(vcf_file)
bw_tbl <- read_bigwig(bw_file)

vcf_df <- if (is.data.frame(vcf_import)) vcf_import else vcf_import$features[[1]]

list(
  bed = bed_tbl[, intersect(names(bed_tbl), c("seq_id", "start", "end", "label", "strand"))],
  bedpe = bedpe_tbl[, intersect(names(bedpe_tbl), c("seq_id", "start", "end", "seq_id2", "start2", "end2"))],
  vcf = vcf_df[, intersect(names(vcf_df), c("seq_id", "pos", "start", "end", "ref", "alt", "label"))],
  bigwig_preview = head(bw_tbl[, intersect(names(bw_tbl), c("seq_id", "start", "end", "score", "value"))], 4)
)
