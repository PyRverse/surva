# Analyse the data written by negative_density.py with sva 3.60.0.
# Usage: called by reference/negative_density.py with its temporary directory and a list of tasks.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
arguments <- commandArgs(TRUE)
folder <- arguments[1]
tasks <- read.table(file.path(folder, arguments[2]), col.names = c("number", "features", "samples"))
for (row in seq_len(nrow(tasks))) {
    task <- tasks[row, ]
    read <- function(extension, count) readBin(
        file.path(folder, paste0(task$number, extension)), "double", count)
    if (task$samples == 0) {  # Only p-values.
        found <- sva:::edge.lfdr(read(".p", task$features))
    } else {
        x <- matrix(read(".bin", task$features * task$samples), task$features)
        clean <- x - matrix(read(".effect", task$features * task$samples), task$features)
        full <- cbind(1, rep(0:1, each = task$samples / 2))
        null <- full[, 1, drop = FALSE]
        fit <- function(data, B) tryCatch({
            capture.output(fitted <- suppressWarnings(sva(data, full, null, n.sv = 2, B = B)))
            c(f.pvalue(x, cbind(full, fitted$sv), cbind(null, fitted$sv)),
              fitted$pprob.gam, fitted$pprob.b)
        }, error = function(e) rep(NaN, 3 * task$features))
        found <- c(fit(x, 5), fit(x, 50), fit(clean, 5))
    }
    writeBin(as.double(found), file.path(folder, paste0(task$number, ".out")))
}
