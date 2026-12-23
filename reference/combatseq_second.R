# Second set of ComBat_seq references. The plan is docs/combatseq-protocol-2.md.
# Usage, from the repository root:
#   Rscript --vanilla reference/combatseq_second.R                  the test fixture
#   Rscript --vanilla reference/combatseq_second.R <new-directory>  the large runs
arguments <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages({library(edgeR); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("edgeR") == "4.10.7", packageVersion("jsonlite") == "2.0.0")
source("reference/combatseq_record.R")
fixture <- length(arguments) == 0L
if (!fixture) stopifnot(dir.create(arguments[1]))

# The same model as in combatseq.R.
simulate <- function(genes, batch, group, level = 3, spread = 2, dispersion = c(.02, .8)) {
    n <- length(batch)
    shift <- matrix(rnorm(genes * max(batch), 0, .6), genes)
    effect <- ifelse(runif(genes) < .2, rnorm(genes), 0)
    mean <- exp(rnorm(genes, level, spread) + shift[, batch] + outer(effect, group)) *
        rep(exp(rnorm(n, 0, .4)), each = genes)
    phi <- matrix(runif(genes * max(batch), dispersion[1], dispersion[2]), genes)
    matrix(as.integer(rnbinom(genes * n, mu = mean, size = 1 / phi[, batch])), genes)
}

set.seed(310843)
b3 <- rep(1:3, each = 6)
b2 <- rep(1:2, each = 8)
height <- data.frame(height = round(rnorm(18, 170, 8), 1))
designs <- list(
    age = list(batch = b3, group = rep(0:1, 9),
               covariates = data.frame(age = round(rnorm(18, 50, 9), 1))),
    height = list(batch = b3, group = rep(0:1, 9), covariates = height),
    year = list(batch = b3, group = rep(0:1, 9),
                covariates = data.frame(year = sample(rep(2015:2019, length.out = 18)))),
    several = list(batch = b3, covariates = data.frame(sex = rep(c(0, 0, 1), 6),
        site = rep(c("north", "east", "west", "west", "north", "east"), 3), height)),
    high_counts = list(batch = b2, group = rep(0:1, 8), level = 10, spread = 1.5,
                       dispersion = c(.02, .4)),
    high_counts_dispersed = list(batch = b2, group = rep(0:1, 8), level = 10, spread = 1.5,
                                 dispersion = c(.05, 1)))
runs <- c(lapply(names(designs), function(name) list(data = name)), list(
    list(data = "height", standardize = FALSE),
    list(data = "height", shrink = TRUE)))

genes <- if (fixture) 120L else 2000L
inputs <- c("batch", "group", "covariates")
datasets <- lapply(designs, function(design) {
    input <- design[intersect(names(design), inputs)]
    group <- if (is.null(input$group)) rep(0, length(input$batch)) else input$group
    counts <- do.call(simulate, c(list(genes, input$batch, group),
                                  design[setdiff(names(design), inputs)]))
    counts[5, input$batch == 1] <- 0L  # Zeros in a batch: returned unchanged.
    counts[9, ] <- 0L
    c(list(counts = counts), input)
})
standardized <- function(table) {
    for (name in names(table)) if (is.numeric(table[[name]]) && !all(table[[name]] %in% 0:1))
        table[[name]] <- as.vector(scale(table[[name]]))
    table
}

results <- list()
for (run in runs) {
    input <- datasets[[run$data]]
    shrink <- isTRUE(run$shrink)
    counts <- if (shrink && !fixture) input$counts[1:600, ] else input$counts
    standardize <- !isFALSE(run$standardize)
    covariates <- input$covariates
    if (standardize && !is.null(covariates)) covariates <- standardized(covariates)
    result <- run_combatseq(counts, input$batch, input$group, covariates, TRUE, shrink, shrink)
    set.seed(310841)
    changed <- reordered_changes(if (shrink) 5L else 20L, result, counts, input$batch,
                                 input$group, covariates, TRUE, shrink, shrink)
    cat(sprintf("%-22s standardize %d shrink %d, %.1f s, largest %.0f, reordering changes %d\n",
                run$data, standardize, shrink, result$seconds, max(result$corrected),
                changed$cells))
    if (fixture) result$seconds <- NULL
    results[[length(results) + 1L]] <- c(
        list(data = run$data, standardize = standardize, full_mod = TRUE, shrink = shrink,
             shrink_disp = shrink), result, list(R_reordered = changed))
}

versions <- lapply(c(sva = "sva", edgeR = "edgeR", limma = "limma", jsonlite = "jsonlite"),
                   function(name) as.character(packageVersion(name)))
for (name in names(datasets)) if (!is.null(datasets[[name]]$covariates))
    datasets[[name]]$covariates <- as.list(datasets[[name]]$covariates)
jsonlite::write_json(list(R = as.character(getRversion()), packages = versions,
                          datasets = datasets, cases = results),
    if (fixture) "tests/fixtures/combatseq_second.json" else
        file.path(arguments[1], "simulated.json"),
    digits = if (fixture) 12 else 17, auto_unbox = TRUE, null = "null", matrix = "rowmajor")
