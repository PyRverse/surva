# Analyse the data written by zero_weights.py with sva 3.60.0.
# Usage: called by reference/zero_weights.py with its temporary directory.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
folder <- commandArgs(TRUE)[1]
tasks <- read.table(file.path(folder, "tasks.txt"), col.names = c("number", "features", "samples"))
for (row in seq_len(nrow(tasks))) {
    task <- tasks[row, ]
    file <- file.path(folder, paste0(task$number, ".bin"))
    x <- matrix(readBin(file, "double", task$features * task$samples), task$features)
    full <- cbind(1, rep(0:1, each = task$samples / 2))
    null <- full[, 1, drop = FALSE]
    p <- tryCatch({
        capture.output(fit <- suppressWarnings(sva(x, full, null, n.sv = 1, B = 5)))
        f.pvalue(x, cbind(full, fit$sv), cbind(null, fit$sv))
    }, error = function(e) rep(NaN, task$features))
    writeBin(as.double(p), file.path(folder, paste0(task$number, ".out")))
}
