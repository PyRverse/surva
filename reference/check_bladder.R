# Optional public input check. Does not fit surrogate variables.
suppressPackageStartupMessages(library(Biobase))

check_input <- function(x, p) {
    stopifnot(!anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)),
              identical(colnames(x), rownames(p)), all(is.finite(x)),
              all(apply(x, 1, function(row) diff(range(row)) > 0)),
              !anyNA(p[c("cancer", "batch")]))
    cancer <- factor(p$cancer, levels = c("Normal", "Biopsy", "Cancer"))
    batch <- factor(p$batch, levels = 1:5)
    stopifnot(!anyNA(cancer), !anyNA(batch))
    full <- model.matrix(~ cancer)
    null <- full[, 1, drop = FALSE]
    combined <- model.matrix(~ cancer + batch)
    stopifnot(qr(full)$rank == 3L, qr(combined)$rank == 7L,
              qr(cbind(full, null))$rank == 3L)
    rownames(full) <- rownames(null) <- rownames(p)
    list(expression = x, full = full, null = null, batch = batch)
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
archive <- normalizePath(args[1], mustWork = TRUE)
digest <- system2("sha256sum", shQuote(archive), stdout = TRUE)
stopifnot(substr(digest, 1, 64) ==
    "431b6c2e2b751f706a897a2d6162e6735617975d8f3d783775418a35c6e9de74")
member <- "bladderbatch/data/bladderdata.rda"
untar(archive, files = member, exdir = tempdir())
load(file.path(tempdir(), member))
x <- exprs(bladderEset)
p <- pData(bladderEset)
stopifnot(identical(unname(dim(x)), c(22283L, 57L)),
          identical(colnames(x), paste0("GSM", setdiff(71019:71077, c(71027, 71057)), ".CEL")))
inputs <- check_input(x, p)
# A row shift must fail even when dimensions agree.
stopifnot(inherits(try(check_input(x, p[c(2:57, 1), ]), silent = TRUE), "try-error"))
print(table(p$cancer, inputs$batch))
print(dim(inputs$expression))
