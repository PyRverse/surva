# Analyse the data written by real_effects.py with sva 3.60.0.
# Usage: called by reference/real_effects.py with its temporary directory.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
folder <- commandArgs(TRUE)[1]
tasks <- read.table(file.path(folder, "tasks.txt"), col.names = c("number", "features", "samples"))
for (row in seq_len(nrow(tasks))) {
    task <- tasks[row, ]
    read <- function(extension) matrix(
        readBin(file.path(folder, paste0(task$number, extension)), "double",
                task$features * task$samples), task$features)
    x <- read(".bin")
    clean <- read(".clean")
    full <- cbind(1, rep(0:1, each = task$samples / 2))
    null <- full[, 1, drop = FALSE]
    controls <- rep(1, task$features)
    controls[seq_len(task$features / 5)] <- 0
    adjusted <- function(data, B = 5, controls = NULL) tryCatch({
        capture.output(fit <- suppressWarnings(
            sva(data, full, null, n.sv = 2, B = B, controls = controls)))
        f.pvalue(x, cbind(full, fit$sv), cbind(null, fit$sv))
    }, error = function(e) rep(NaN, task$features))
    p <- c(f.pvalue(x, full, null), adjusted(x), adjusted(x, B = 50), adjusted(clean),
           adjusted(x, controls = controls))
    writeBin(as.double(p), file.path(folder, paste0(task$number, ".out")))
}
