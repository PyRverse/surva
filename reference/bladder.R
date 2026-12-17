# Fit sva 3.60.0 on the bladderbatch protocol cohort and write raw outputs.
# Usage: Rscript --vanilla reference/bladder.R <bladderbatch_1.50.0.tar.gz> <new-directory>
# The outputs include sample labels. Write them to a temporary directory only.
suppressPackageStartupMessages({library(Biobase); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("Biobase") == "2.72.0", packageVersion("jsonlite") == "2.0.0")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
archive <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE)
# Reuse the input rules of check_bladder.R without running its top-level code.
script <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
                    "check_bladder.R")
for (e in parse(script))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("function"))) eval(e)
digest <- substr(system2("sha256sum", shQuote(archive), stdout = TRUE), 1, 64)
stopifnot(digest == "431b6c2e2b751f706a897a2d6162e6735617975d8f3d783775418a35c6e9de74")
member <- "bladderbatch/data/bladderdata.rda"
untar(archive, files = member, exdir = tempdir())
load(file.path(tempdir(), member))
x <- exprs(bladderEset)
p <- pData(bladderEset)
stopifnot(identical(unname(dim(x)), c(22283L, 57L)),
          identical(colnames(x), paste0("GSM", setdiff(71019:71077, c(71027, 71057)), ".CEL")))
inputs <- check_input(x, p)
full <- inputs$full
null <- inputs$null
dimnames(x) <- NULL
put <- function(value, name) writeBin(as.double(value), file.path(out, paste0(name, ".bin")),
                                      size = 8, endian = "little")
put(x, "x")
fits <- list()
for (n in 1:3) {
    notes <- character()
    started <- proc.time()[["elapsed"]]
    printed <- capture.output(fit <- withCallingHandlers(
        sva(x, full, null, n.sv = n, B = 5),
        warning = function(w) {
            notes <<- c(notes, conditionMessage(w))
            invokeRestart("muffleWarning")
        }))
    seconds <- proc.time()[["elapsed"]] - started
    sv <- fit$sv
    stopifnot(identical(dim(sv), c(57L, n)))
    after <- f.pvalue(x, cbind(full, sv), cbind(null, sv))
    # First group test of irwsva.build, reconstructed as in reference/stress.R.
    residual <- x %*% (diag(57) - full %*% solve(crossprod(full)) %*% t(full))
    initial <- eigen(t(residual) %*% residual)$vectors[, 1:n, drop = FALSE]
    first <- f.pvalue(x, cbind(full, initial), cbind(null, initial))
    put(sv, paste0("sv", n))
    put(fit$pprob.gam, paste0("gam", n))
    put(fit$pprob.b, paste0("b", n))
    put(after, paste0("after", n))
    put(p.adjust(after, "BH"), paste0("bh", n))
    put(first, paste0("first", n))
    fits[[n]] <- list(n_sv = n, warnings = as.list(notes), seconds = seconds,
                      printed = paste(trimws(printed), collapse = " "))
}
before <- f.pvalue(x, full, null)
put(before, "before")
put(p.adjust(before, "BH"), "bh0")
versions <- sapply(c("sva", "Biobase", "jsonlite", "limma", "genefilter", "mgcv", "BiocParallel"),
                   function(name) as.character(packageVersion(name)))
jsonlite::write_json(list(
    R = as.character(getRversion()), packages = as.list(versions),
    blas = basename(La_library()), lapack = La_version(), archive_sha256 = digest,
    features = rownames(exprs(bladderEset)), samples = colnames(exprs(bladderEset)),
    labels = list(names = rownames(p), sample = as.integer(p$sample),
                  outcome = as.character(p$outcome), cancer = as.character(p$cancer),
                  batch = as.character(p$batch)),
    fits = fits), file.path(out, "meta.json"), auto_unbox = TRUE, digits = NA, null = "null")
