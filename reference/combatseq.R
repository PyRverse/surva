# Run ComBat_seq of sva 3.60.0 on simulated designs. The plan is docs/combatseq-protocol.md.
# Usage, from the repository root:
#   Rscript --vanilla reference/combatseq.R                            the test fixture
#   Rscript --vanilla reference/combatseq.R <new-directory>            the large runs
#   Rscript --vanilla reference/combatseq.R <new-directory> <library>  the same with the
#                                                     edgeR of another library, not reordered
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) == 2L) .libPaths(c(arguments[2], .libPaths()))
suppressPackageStartupMessages({library(edgeR); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("edgeR") == if (length(arguments) == 2L) "5.0.1" else "4.10.7",
          packageVersion("jsonlite") == "2.0.0")
source("reference/combatseq_record.R")
fixture <- length(arguments) == 0L
if (!fixture) stopifnot(dir.create(arguments[1]))

# Counts with batch effects on mean and dispersion, a group effect in a fifth of the genes
# and library sizes that differ.
simulate <- function(genes, batch, group = rep(0, length(batch)), level = 3, spread = 2,
                     dispersion = c(.02, .8), depth = .4) {
    batch <- as.integer(factor(batch))
    group <- as.integer(factor(group)) - 1
    n <- length(batch)
    shift <- matrix(rnorm(genes * max(batch), 0, .6), genes)
    effect <- ifelse(runif(genes) < .2, rnorm(genes), 0)
    mean <- exp(rnorm(genes, level, spread) + shift[, batch] + outer(effect, group)) *
        rep(exp(rnorm(n, 0, depth)), each = genes)
    phi <- matrix(runif(genes * max(batch), dispersion[1], dispersion[2]), genes)
    matrix(as.integer(rnbinom(genes * n, mu = mean, size = 1 / phi[, batch])), genes)
}

set.seed(310840)
mixed <- c("c", "a", "b", "a", "a", "c", "b", "a", "b", "a", "c", "b", "a", "b")
arm <- c("treated", "control", "control", "treated", "control", "control", "treated", "treated",
         "control", "control", "treated", "treated", "treated", "control")
covariates <- list(
    numeric = data.frame(sex = rep(c(0, 0, 1), 6), age = round(rnorm(18, 50, 9), 1)),
    text = data.frame(site = rep(c("north", "east", "west"), 6), age = round(rnorm(18), 2)))
b3 <- rep(1:3, each = 6)
designs <- list(
    two_batches = list(batch = rep(1:2, each = 4)),
    two_batches_group = list(batch = rep(1:2, each = 4), group = rep(0:1, 4)),
    three_unbalanced_text = list(batch = mixed, group = arm),
    four_batches_of_two = list(batch = rep(1:4, each = 2), group = rep(0:1, 4)),
    four_batches_of_two_no_group = list(batch = rep(1:4, each = 2)),
    four_batches = list(batch = rep(1:4, c(5, 7, 6, 8)), group = rep(0:1, 13)),
    numeric_covariates = list(batch = b3, group = rep(0:1, 9), covariates = "numeric"),
    text_covariates_only = list(batch = b3, covariates = "text"),
    three_groups = list(batch = rep(1:2, each = 9), group = rep(0:2, 6)),
    batch_with_one_group = list(batch = rep(1:3, c(4, 6, 6)),
                                group = c(0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1)),
    three_against_twelve = list(batch = rep(1:2, c(3, 12)),
                                group = c(0, 1, 0, rep(0:1, 6))),
    many_zeros = list(batch = rep(1:2, each = 8), group = rep(0:1, 8), level = -.5),
    nearly_poisson = list(batch = rep(1:2, each = 5), group = c(0, 0, 1, 1, 1, 0, 1, 0, 1, 0),
                          dispersion = c(0, 1e-4)),
    very_dispersed = list(batch = rep(1:2, each = 6), group = rep(0:1, 6),
                          dispersion = c(1, 8)),
    unequal_depth = list(batch = rep(1:2, each = 6), group = rep(0:1, 6), level = 5, depth = 1.5),
    saturated = list(batch = c(1, 1, 2, 2), group = c(0, 1, 0, 1),
                     covariates = matrix(c(0, 1, 1, 1))))
runs <- lapply(names(designs), function(name) list(data = name))
runs <- c(runs, list(
    list(data = "two_batches_group", full_mod = FALSE),
    list(data = "two_batches_group", shrink = TRUE),
    list(data = "two_batches_group", shrink = TRUE, shrink_disp = TRUE),
    list(data = "four_batches_of_two", shrink = TRUE, shrink_disp = TRUE),
    list(data = "numeric_covariates", shrink = TRUE, shrink_disp = TRUE),
    list(data = "many_zeros", shrink = TRUE, shrink_disp = TRUE),
    list(data = "two_batches", shrink = TRUE, shrink_disp = TRUE, all_other_genes = TRUE)))

genes <- if (fixture) 120L else 4000L
datasets <- lapply(designs, function(design) {
    input <- design[intersect(names(design), c("batch", "group", "covariates"))]
    options <- design[setdiff(names(design), c("batch", "group", "covariates"))]
    group <- if (is.null(input$group)) rep(0, length(input$batch)) else input$group
    counts <- do.call(simulate, c(list(genes, input$batch, group), options))
    counts[5, input$batch == input$batch[1]] <- 0L  # Zeros in a batch: returned unchanged.
    counts[9, ] <- 0L
    c(list(counts = counts), input)
})

results <- list()
for (run in runs) {
    input <- datasets[[run$data]]
    shrink <- isTRUE(run$shrink)
    counts <- if (shrink && !fixture) input$counts[1:600, ] else input$counts
    covariate <- input$covariates
    if (is.character(covariate)) covariate <- covariates[[covariate]]
    full_mod <- !isFALSE(run$full_mod)
    subset <- if (isTRUE(run$all_other_genes)) adjusted_genes(counts, input$batch) - 1L
    result <- run_combatseq(counts, input$batch, input$group, covariate, full_mod, shrink,
                            isTRUE(run$shrink_disp), subset)
    changed <- NULL
    if (length(arguments) < 2L) {
        set.seed(310841)
        changed <- reordered_changes(if (shrink) 5L else 20L, result, counts,
            input$batch, input$group, covariate, full_mod, shrink, isTRUE(run$shrink_disp), subset)
    }
    case <- c(list(data = run$data, full_mod = full_mod, shrink = shrink,
                   shrink_disp = isTRUE(run$shrink_disp), gene_subset_n = subset),
              result, list(R_reordered = changed))
    cat(sprintf("%-30s shrink %d %d, %.1f s, reordering changes %s cells, dispersion %s\n",
                run$data, shrink, case$shrink_disp, result$seconds, format(changed$cells),
                format(changed$common_dispersion, digits = 2)))
    if (fixture) case$seconds <- NULL
    results[[length(results) + 1L]] <- case
}

versions <- lapply(c(sva = "sva", edgeR = "edgeR", limma = "limma", jsonlite = "jsonlite"),
                   function(name) as.character(packageVersion(name)))
tables <- lapply(covariates, as.list)
for (name in names(datasets)) if (is.matrix(datasets[[name]]$covariates))
    datasets[[name]]$covariates <- list(x = as.vector(datasets[[name]]$covariates))
jsonlite::write_json(list(R = as.character(getRversion()), packages = versions,
                          covariates = tables, datasets = datasets, cases = results),
    if (fixture) "tests/fixtures/combatseq.json" else file.path(arguments[1], "simulated.json"),
    digits = if (fixture) 12 else 17, auto_unbox = TRUE, null = "null", matrix = "rowmajor")
