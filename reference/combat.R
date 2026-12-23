# Generate the ComBat fixture with sva 3.60.0 on simulated data. No public data is used.
# Run from the repository root. The plan is docs/combat-protocol.md.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")

quiet <- function(expr) {
    utils::capture.output(value <- suppressMessages(expr))
    value
}

# Record the estimates and priors that ComBat hands to its two adjustment functions.
seen <- list()
keep <- function(name, wrapper) {
    original <- getFromNamespace(name, "sva")
    environment(wrapper) <- list2env(list(original = original), parent = globalenv())
    assignInNamespace(name, wrapper, "sva")
}
keep("it.sol", function(sdat, g.hat, d.hat, g.bar, t2, a, b, conv = .0001) {
    out <- original(sdat, g.hat, d.hat, g.bar, t2, a, b, conv)
    seen[[length(seen) + 1L]] <<- list(gamma_hat = g.hat, delta_hat = d.hat, gamma_bar = g.bar,
        t2 = t2, a_prior = a, b_prior = b, gamma_star = out[1, ], delta_star = out[2, ])
    out
})
keep("int.eprior", function(sdat, g.hat, d.hat) {
    out <- original(sdat, g.hat, d.hat)
    seen[[length(seen) + 1L]] <<- list(gamma_hat = g.hat, delta_hat = d.hat,
        gamma_star = out[1, ], delta_star = out[2, ])
    out
})

reorder_change <- function(x, batch, mod, reference, orders, ...) {
    change <- numeric(nrow(x))
    for (order in orders) {
        moved <- quiet(ComBat(x[, order], batch[order], mod = mod[order, , drop = FALSE], ...))
        change <- pmax(change, apply(abs(moved[, order(order)] - reference), 1, max, na.rm = TRUE))
    }
    change
}

set.seed(310829)
batch <- c("b", "a", "a", "c", "b", "a", "b", "a", "c", "b", "a", "b", "a", "c")
group <- rep(c(0, 1), 7)
group[c(4, 9)] <- c(0, 1)
age <- round(runif(14, 25, 75), 1)
covariates <- cbind(intercept = 1, group = group, age = age)
shift <- cbind(a = rnorm(16, .3, .5), b = rnorm(16, -.8, .7), c = rnorm(16, 1.1, .4))
spread <- cbind(a = sqrt(1 / rgamma(16, 6, 5)), b = sqrt(1 / rgamma(16, 4, 5)),
                c = sqrt(1 / rgamma(16, 8, 5)))
complete <- runif(16, 5, 12) + shift[, batch] + outer(rnorm(16, 0, .6), group) +
    outer(rnorm(16, 0, .02), age - 50) + spread[, batch] * matrix(rnorm(16 * 14, 0, .4), 16)
complete <- round(unname(complete), 4)

set.seed(310830)
missing <- complete
missing[cbind(c(1, 1, 4, 6, 9, 9, 13, 16), c(2, 5, 4, 14, 1, 7, 9, 11))] <- NA
constant <- complete
constant[3, batch == "a"] <- 4.1
constant[7, ] <- 0
constant[12, batch == "c"] <- 6.3
# Feature 5 is constant in batch b apart from a missing value. R still adjusts it.
constant_missing <- constant
constant_missing[is.na(missing)] <- NA
constant_missing[5, batch == "b"] <- c(NA, 5.3, 5.3, 5.3, 5.3)
# The only missing value is in a feature that is left alone, so R divides by n.
missing_unadjusted <- constant
missing_unadjusted[3, 1] <- NA
single_batch <- replace(batch, 9, "solo")
single_batch[single_batch == "c"] <- "a"
single_missing <- complete
single_missing[cbind(c(2, 8, 8, 11), c(3, 1, 2, 12))] <- NA

datasets <- list(
    complete = list(data = complete, batch = batch),
    missing = list(data = missing, batch = batch),
    constant = list(data = constant, batch = batch),
    constant_missing = list(data = constant_missing, batch = batch),
    missing_unadjusted = list(data = missing_unadjusted, batch = batch),
    single = list(data = complete, batch = single_batch),
    single_missing = list(data = single_missing, batch = single_batch))

set.seed(310831)
orders <- lapply(1:20, function(i) sample.int(14))
cases <- list()
for (name in names(datasets)) for (parametric in c(TRUE, FALSE)) for (mean_only in c(FALSE, TRUE))
    for (reference in c("none", "a")) for (adjust in c(FALSE, TRUE)) {
        if (mean_only && startsWith(name, "single")) next
        x <- datasets[[name]]$data
        b <- datasets[[name]]$batch
        mod <- if (adjust) covariates
        ref <- if (reference == "none") NULL else reference
        seen <- list()
        corrected <- quiet(ComBat(x, b, mod = mod, par.prior = parametric,
                                  mean.only = mean_only, ref.batch = ref))
        # One set of estimates per method is enough; with a reference batch R estimates noise
        # around zero for that batch and then discards it.
        estimates <- if (name == "constant_missing" && adjust && is.null(ref) && !mean_only) seen
        change <- reorder_change(x, b, mod, corrected, orders, par.prior = parametric,
                                 mean.only = mean_only, ref.batch = ref)
        cases[[length(cases) + 1L]] <- list(dataset = name, par_prior = parametric,
            mean_only = mean_only, ref_batch = ref, covariates = adjust, corrected = corrected,
            estimates = estimates, reorder_change = change)
    }

# Simulated data of the upstream test tests/testthat/test_combat_sim.R (Artistic-2.0).
set.seed(0)
treat <- rbinom(15, 1, c(.5, .5))
upstream_batch <- rep(1:3, each = 5)
set.seed(0)
y <- matrix(rnorm(1500, model.matrix(~ -1 + as.factor(upstream_batch) + treat) %*% 1:4),
            nrow = 100, byrow = TRUE)
set.seed(1)
absent <- which(matrix(rbinom(1500, 1, .9), nrow = 100, byrow = TRUE) == 0, arr.ind = TRUE)
ymis <- y
ymis[absent] <- NA
short <- -c(2:5)
first <- function(...) as.numeric(quiet(ComBat(...))[1, ])
upstream <- list(data = y, batch = upstream_batch, treat = treat, missing = absent - 1L,
    first_feature = list(
        batch_only = first(y, upstream_batch),
        batch_only_nonparametric = first(y, upstream_batch, par.prior = FALSE),
        treat = first(y, upstream_batch, treat),
        treat_nonparametric = first(y, upstream_batch, treat, par.prior = FALSE),
        treat_missing = first(ymis, upstream_batch, treat),
        treat_mean_only = first(y, upstream_batch, treat, mean.only = TRUE),
        treat_mean_only_nonparametric = first(y, upstream_batch, treat, par.prior = FALSE,
                                              mean.only = TRUE),
        treat_single_sample = first(y[, short], upstream_batch[short], treat[short])))

versions <- sapply(c("sva", "matrixStats", "BiocParallel", "jsonlite"),
                   function(name) as.character(packageVersion(name)))
jsonlite::write_json(list(
    R = as.character(getRversion()), packages = as.list(versions),
    covariates = covariates, datasets = datasets, cases = cases, upstream = upstream),
    "tests/fixtures/combat.json", digits = 17, auto_unbox = TRUE, na = "null", null = "null",
    matrix = "rowmajor")
cat(length(cases), "cases\n")
