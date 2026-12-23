# Fit one surrogate with sva 3.60.0 to the same data in several sample orders.
# Usage: called by reference/false_positives_orders.py with its temporary directory.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0")
folder <- commandArgs(TRUE)[1]
tasks <- read.table(file.path(folder, "tasks.txt"), col.names = c("number", "samples", "orders"))
for (row in seq_len(nrow(tasks))) {
    task <- tasks[row, ]
    x <- matrix(readBin(file.path(folder, paste0(task$number, ".bin")), "double",
                        1000 * task$samples), 1000)
    orders <- matrix(readBin(file.path(folder, paste0(task$number, ".orders")), "integer",
                             task$samples * task$orders, size = 4), task$samples) + 1L
    full <- cbind(1, rep(0:1, each = task$samples / 2))
    p <- apply(orders, 2, function(order) {
        data <- x[, order]
        model <- full[order, ]
        null <- model[, 1, drop = FALSE]
        capture.output(fit <- suppressWarnings(sva(data, model, null, n.sv = 1, B = 5)))
        f.pvalue(data, cbind(model, fit$sv), cbind(null, fit$sv))
    })
    writeBin(as.double(p), file.path(folder, paste0(task$number, ".out")))
}
