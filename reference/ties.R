# Trace sva 3.60.0 svaseq on the low-count study and one-count perturbations of its ties.
# Usage: Rscript --vanilla reference/ties.R <new-directory>
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out), dir.create(out))
group <- rep(0:1, each = 12)
full <- cbind(1, group)
null <- full[, 1, drop = FALSE]

# The draws of reference/stress.R up to the low-count matrix.
low_counts <- function(seed) {
    set.seed(seed)
    q <- qr.Q(qr(cbind(full, matrix(rnorm(48), 24))))
    z <- cbind(.6 * scale(group) + .8 * sqrt(23) * q[, 3], sqrt(23) * q[, 4])
    x <- matrix(rnorm(4800), 200) + matrix(rnorm(400), 200) %*% t(z) +
        outer(as.numeric(1:200 <= 40) * 1.5, group)
    matrix(rpois(4800, exp(.3 + .4 * x)), 200)
}
# Equal products of 1 + count mean equal group sums of log(1 + count). The
# products must stay below 2^53 to be exact.
tied_rows <- function(counts) {
    products <- sapply(0:1, function(g) apply(counts[, group == g] + 1, 1, prod))
    stopifnot(products < 2^53)
    which(products[, 1] == products[, 2])
}

# Observe every call without changing it. With exact = TRUE the first group test
# reports p = 1 for the tied rows, its exact value.
original_test <- sva::f.pvalue
original_lfdr <- sva:::edge.lfdr
replace <- function(name, value) assignInNamespace(name, value, ns = "sva")
trace <- function(counts, ties, exact) {
    tests <- list()
    densities <- list()
    replace("f.pvalue", function(dat, mod, mod0) {
        p <- original_test(dat, mod, mod0)
        # The expressions of sva 3.60.0 f.pvalue, repeated to expose the sums.
        id <- diag(ncol(dat))
        rss <- function(m) {
            r <- dat %*% (id - m %*% solve(t(m) %*% m) %*% t(m))
            rowSums(r * r)
        }
        rss1 <- rss(mod)
        rss0 <- rss(mod0)
        df1 <- ncol(mod) - ncol(mod0)
        df2 <- ncol(dat) - ncol(mod)
        stopifnot(identical(p, 1 - pf(((rss0 - rss1) / df1) / (rss1 / df2), df1, df2)))
        if (exact && !length(tests)) p[ties] <- 1
        v <- mod[, ncol(mod) - 1:0]
        tests[[length(tests) + 1]] <<- list(p = p, gain = I(rss0[ties] - rss1[ties]),
                                            rss = I(rss1[ties]), projector = tcrossprod(v))
        p
    })
    replace("edge.lfdr", function(p, ...) {
        value <- original_lfdr(p, ...)
        densities[[length(densities) + 1]] <<- value
        value
    })
    on.exit({replace("f.pvalue", original_test); replace("edge.lfdr", original_lfdr)})
    notes <- character()
    capture.output(fit <- withCallingHandlers(
        svaseq(counts, full, null, n.sv = 2, B = 5),
        warning = function(w) {
            notes <<- c(notes, conditionMessage(w))
            invokeRestart("muffleWarning")
        }))
    stopifnot(length(tests) == 10, length(densities) == 10,
              identical(1 - densities[[10]], fit$pprob.gam))
    list(projector = tcrossprod(fit$sv), warnings = as.list(notes),
         rounds = lapply(1:5, function(i) list(
             group = tests[[2 * i - 1]], lfdr_group = densities[[2 * i - 1]],
             latent_p = tests[[2 * i]]$p, lfdr_latent = densities[[2 * i]])))
}

for (seed in 75101:75120) {
    base <- low_counts(seed)
    ties <- tied_rows(base)
    cases <- list(list(name = "original", row = NULL, counts = base))
    # Fixed before fitting: add one count to the first sample of either group.
    for (row in ties) for (g in 0:1) {
        changed <- base
        column <- which(group == g)[1]
        changed[row, column] <- changed[row, column] + 1
        cases[[length(cases) + 1]] <- list(name = paste0("group", g, "_plus_one"),
                                           row = row, counts = changed)
    }
    for (case in cases) {
        now <- tied_rows(case$counts)
        result <- list(seed = seed, case = case$name, row = case$row, ties = I(now),
                       counts = case$counts, ordinary = trace(case$counts, now, FALSE),
                       exact = trace(case$counts, now, TRUE))
        name <- paste0(paste(c(seed, case$name, case$row), collapse = "-"), ".json")
        jsonlite::write_json(result, file.path(out, name), digits = I(17),
                             auto_unbox = TRUE, null = "null")
    }
}
