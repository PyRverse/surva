# Frozen SVA of sva 3.60.0 on a split of bladderbatch 1.50.0.
# Usage: Rscript --vanilla reference/fsva_bladder.R <bladderbatch_1.50.0.tar.gz> <directory>
# The outputs contain expression values. Write them to a temporary directory only.
suppressPackageStartupMessages({library(Biobase); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
args <- commandArgs(TRUE)
digest <- system2("sha256sum", shQuote(args[1]), stdout = TRUE)
stopifnot(substr(digest, 1, 64) ==
    "431b6c2e2b751f706a897a2d6162e6735617975d8f3d783775418a35c6e9de74")
member <- "bladderbatch/data/bladderdata.rda"
untar(args[1], files = member, exdir = tempdir())
load(file.path(tempdir(), member))
x <- unname(exprs(bladderEset))
cancer <- factor(pData(bladderEset)$cancer, levels = c("Normal", "Biopsy", "Cancer"))
stopifnot(identical(dim(x), c(22283L, 57L)), !anyNA(cancer))
put <- function(value, ...) writeBin(as.double(value), file.path(args[2], paste0(..., ".bin")),
                                     size = 8, endian = "little")
odd <- seq(1, 57, by = 2)
model <- model.matrix(~cancer)[odd, ]
put(x, "x")
put(model, "model")
for (k in 1:3) {
    capture.output(fit <- sva(x[, odd], model, model[, 1, drop = FALSE], n.sv = k, B = 5))
    put(fit$sv, "sv", k)
    put(fit$pprob.gam, "gam", k)
    put(fit$pprob.b, "b", k)
    for (method in c("fast", "exact")) {
        result <- fsva(x[, odd], model, fit, x[, -odd], method = method)
        put(result$db, "corrected", k, method)
        put(result$new, "new", k, method)
        put(result$newsv, "new_sv", k, method)
    }
}
