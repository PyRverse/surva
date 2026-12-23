# The gene of docs/bioc-3.24.md for which a constant in edgeR matters most.
# Usage: Rscript --vanilla reference/edger_constant.R, once with edgeR 4.10.7 and once with 5.0.1.
# Prints the coefficients that tests/test_combat_seq.py holds. The limit there is 1e-6.
suppressPackageStartupMessages(library(edgeR))
counts <- matrix(c(2158, 3037, 3834, 2596, 3152, 213, 571, 217, 359, 155), 1)
library_size <- c(438047, 652006, 928481, 623441, 764979, 367903, 1181282, 392792, 757535, 277816)
batch <- rep(1:2, each = 5)
design <- cbind(batch == 1, batch == 2, c(0, 0, 1, 1, 1, 0, 1, 0, 1, 0))
dispersion <- matrix(c(8.5e-5, 3.6e-12)[batch], 1)
fit <- glmFit(counts, design, dispersion = dispersion, offset = log(library_size),
              prior.count = 1e-4)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
cat(sprintf("%.10f", fit$coefficients), "\n")
