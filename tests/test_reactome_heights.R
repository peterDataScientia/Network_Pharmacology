# Run from the repository root with Rscript tests/test_reactome_heights.R.
# Load only the reducer, without starting the Bioconductor pipeline.
for (expr in parse("r/enrichment_publication.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("reduce_reactome"))) eval(expr)
}
analysis_settings <- list(reduce_reactome = TRUE, reactome_jaccard_cutoff = 0.70)
pathways <- function(ids) {
  data.frame(ID = seq_along(ids), geneID = ids,
             p.adjust = seq_along(ids) / 1000, Count = lengths(strsplit(ids, "/")))
}
# Equal pairwise Jaccard distances can yield tiny inversions in average linkage.
tied <- pathways(paste("1", 101:135, sep = "/"))
stopifnot(nrow(reduce_reactome(tied)) == 35L)
analysis_settings$reactome_jaccard_cutoff <- 0.30
stopifnot(identical(reduce_reactome(tied)$ID, 1L))
analysis_settings$reactome_jaccard_cutoff <- 0.70
boundary <- pathways(c("1/2/3/4/5/6/7", "1/2/3/4/5/6/7/8/9/10"))
stopifnot(nrow(reduce_reactome(boundary)) == 2L)
# A substantive inversion must still be rejected.
hclust <- function(...) {
  tree <- stats::hclust(...)
  tree$height <- c(0.4, 0.2)
  tree
}
err <- tryCatch(reduce_reactome(pathways(c("1","2","3"))), error = identity)
stopifnot(inherits(err, "error"), grepl("decreased", conditionMessage(err)))
