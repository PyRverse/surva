# Record a small case in which the non-parametric ComBat of sva 3.60.0 returns NaN.
# Run from the repository root. No public data is used. The limits for the values that R
# does return are those of docs/combat-protocol.md.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")
set.seed(310837)
batch <- rep(c("a", "b"), c(9, 6))
x <- matrix(rnorm(20 * 15, 8, .5), 20)
# Feature 1 has little noise and a batch effect far larger than that noise.
x[1, ] <- 8 + rnorm(15, 0, .05) + 3 * (batch == "b")
x <- round(x, 4)
utils::capture.output(corrected <- suppressMessages(ComBat(x, batch, par.prior = FALSE)))
stopifnot(is.nan(corrected[1, ]), !is.nan(corrected[-1, ]))
jsonlite::write_json(list(
    R = as.character(getRversion()), sva = as.character(packageVersion("sva")),
    data = x, batch = batch, corrected = corrected),
    "tests/fixtures/combat_underflow.json", digits = 17, auto_unbox = TRUE, na = "null",
    matrix = "rowmajor")
cat(sum(is.nan(corrected)), "values are NaN\n")
