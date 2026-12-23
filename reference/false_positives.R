# Analyse the null data written by false_positives.py with sva 3.60.0.
# Usage: called by reference/false_positives.py with its temporary directory.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
folder <- commandArgs(TRUE)[1]
tasks <- read.table(file.path(folder, "tasks.txt"), col.names = c("number", "samples", "n_sv"))
features <- 1000
chosen <- integer(nrow(tasks))
for (row in seq_len(nrow(tasks))) {
    task <- tasks[row, ]
    x <- matrix(readBin(file.path(folder, paste0(task$number, ".bin")), "double",
                        features * task$samples), features)
    full <- cbind(1, rep(0:1, each = task$samples / 2))
    null <- full[, 1, drop = FALSE]
    adjusted <- function(k) tryCatch({
        if (k < 0) stop("no number")
        if (k == 0) {
            f.pvalue(x, full, null)
        } else {
            capture.output(fit <- suppressWarnings(sva(x, full, null, n.sv = k, B = 5)))
            f.pvalue(x, cbind(full, fit$sv), cbind(null, fit$sv))
        }
    }, error = function(e) rep(NaN, features))
    own <- tryCatch(num.sv(x, full, method = "be", B = 20, seed = 1), error = function(e) -1)
    chosen[row] <- own
    p <- c(f.pvalue(x, full, null), adjusted(task$n_sv), adjusted(1), adjusted(own))
    writeBin(as.double(p), file.path(folder, paste0(task$number, ".out")))
}
writeLines(as.character(chosen), file.path(folder, "chosen.txt"))
