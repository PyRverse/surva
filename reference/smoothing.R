# Local false discovery rates and smoothing parameters of sva 3.60.0 for ten p-value vectors.
# Usage: Rscript --vanilla reference/smoothing.R tests/fixtures/smoothing.json
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")
out <- commandArgs(TRUE)[1]
set.seed(310840)
mix <- function(m, share, a) {
    k <- round(m * share)
    c(rbeta(k, a, 1), runif(m - k))
}
vectors <- list(
    uniform_1000 = runif(1000),
    uniform_100 = runif(100),
    few_small = mix(1000, 0.1, 0.2),
    many_small = mix(1000, 0.6, 0.1),
    mostly_tiny = mix(1000, 0.9, 0.02),
    small_set = mix(150, 0.3, 0.1),
    large_set = mix(3000, 0.3, 0.2),
    near_one = c(rbeta(300, 1, 0.1), runif(700)),
    discrete = sample(seq_len(40) / 40, 1000, replace = TRUE),
    end_points = c(rep(0, 20), rep(1, 20), runif(960)))
cases <- lapply(names(vectors), function(name) {
    # Seventeen digits in the file give back the same number.
    p <- vectors[[name]]
    x <- qnorm(pmin(pmax(p, 1e-8), 1 - 1e-8))
    curve <- density(x, adjust = 1.5)
    fit <- smooth.spline(curve$x, curve$y)
    list(name = name, pvalues = p, spar = fit$spar, lfdr = sva:::edge.lfdr(p))
})
jsonlite::write_json(list(R = as.character(getRversion()),
                          sva = as.character(packageVersion("sva")), seed = 310840,
                          cases = cases), out, digits = 17, auto_unbox = TRUE)
