# The dispersions of one batch with little variation, estimated as ComBat_seq does.
# Usage: Rscript --vanilla reference/edger_dispersions.R, once with edgeR 4.10.7 and once with 5.0.1.
# Prints the values that tests/test_combat_seq.py holds; docs/corrections-protocol.md has the limits.
suppressPackageStartupMessages(library(edgeR))
counts <- rbind(
    c(9293, 22459, 10097, 58615, 6653, 56878, 7292, 26362),
    c(163926, 6806, 169318, 10040, 143596, 10056, 148274, 7061),
    c(21877, 28137, 21675, 27562, 22133, 27557, 21886, 29105),
    c(47713, 636, 59745, 14934, 15019, 13103, 21407, 1083))
counts <- rbind(counts, 1e7 - colSums(counts))  # Every sample has ten million counts.
design <- cbind(1, rep(0:1, 4), c(-0.6, 2.4, -0.8, -0.4, 0.4, -0.3, 0.1, 1.9))
common <- estimateGLMCommonDisp(counts, design = design, subset = nrow(counts))
genewise <- estimateGLMTagwiseDisp(counts, design = design, dispersion = common, prior.df = 0)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
cat(sprintf("%.12g", c(common, genewise)), sep = ", ")
cat("\n")
