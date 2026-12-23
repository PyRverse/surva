# Frozen SVA of sva 3.60.0 on simulated data, for tests/fixtures/fsva.json.
# Usage: Rscript --vanilla reference/fsva.R tests/fixtures/fsva.json
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")
out <- commandArgs(TRUE)[1]
set.seed(310841)
features <- 300
n <- 34
group <- rep(0:1, length.out = n)
hidden <- matrix(rnorm(3 * n), n)
loading <- matrix(rnorm(3 * features), features) * (matrix(runif(3 * features), features) < 0.5)
x <- 7 + matrix(rnorm(features * n, sd = 0.7), features) + loading %*% t(hidden) +
    outer(rnorm(features) * (seq_len(features) <= 60), group)
# Three significant digits after the point keep the file small.
x <- round(x, 3)
train <- x[, 1:24]
new <- x[, 25:34]
full <- cbind(1, group[1:24])
null <- full[, 1, drop = FALSE]
cases <- list()
for (k in 1:3) {
    capture.output(fit <- sva(train, full, null, n.sv = k, B = 5))
    for (method in c("fast", "exact")) {
        result <- fsva(train, full, fit, new, method = method)
        # Every tenth feature is enough and keeps the file small.
        rows <- seq(1, features, by = 10)
        cases[[length(cases) + 1]] <- list(
            n_sv = k, method = method, sv = fit$sv, pprob_gam = fit$pprob.gam,
            pprob_b = fit$pprob.b, rows = rows - 1, corrected = result$db[rows, ],
            new = result$new[rows, ], new_sv = result$newsv)
    }
}
one <- fsva(train, full, fit, new[, 1, drop = FALSE], method = "fast")
stopifnot(all(is.na(one$new)))
jsonlite::write_json(list(R = as.character(getRversion()),
                          sva = as.character(packageVersion("sva")), seed = 310841,
                          train = train, new = new, model = full, cases = cases),
                     out, digits = 17, auto_unbox = TRUE, matrix = "rowmajor")
