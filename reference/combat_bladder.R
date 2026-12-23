# Run ComBat from sva 3.60.0 on bladderbatch and write raw outputs. See docs/combat-protocol.md.
# Usage: Rscript --vanilla reference/combat_bladder.R <bladderbatch_1.50.0.tar.gz> <new-directory>
# The outputs hold expression data and sample labels. Write them to a temporary directory only.
suppressPackageStartupMessages({library(Biobase); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("Biobase") == "2.72.0", packageVersion("jsonlite") == "2.0.0")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
archive <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE)
# Reuse the input rules of check_bladder.R without running its top-level code.
script <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
                    "check_bladder.R")
for (e in parse(script))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("function"))) eval(e)
digest <- substr(system2("sha256sum", shQuote(archive), stdout = TRUE), 1, 64)
stopifnot(digest == "431b6c2e2b751f706a897a2d6162e6735617975d8f3d783775418a35c6e9de74")
member <- "bladderbatch/data/bladderdata.rda"
untar(archive, files = member, exdir = tempdir())
load(file.path(tempdir(), member))
x <- exprs(bladderEset)
stopifnot(identical(unname(dim(x)), c(22283L, 57L)),
          identical(colnames(x), paste0("GSM", setdiff(71019:71077, c(71027, 71057)), ".CEL")))
inputs <- check_input(x, pData(bladderEset))
batch <- as.integer(as.character(inputs$batch))
full <- unname(inputs$full)
null <- unname(inputs$null)
features <- rownames(x)
dimnames(x) <- NULL

put <- function(value, name) writeBin(as.double(value), file.path(out, paste0(name, ".bin")),
                                      size = 8, endian = "little")
quiet <- function(expr) {
    utils::capture.output(value <- suppressMessages(expr))
    value
}

variants <- function(x, seed) {
    set.seed(seed)
    missing <- constant <- x
    missing[sample.int(length(x), round(length(x) / 100))] <- NA
    rows <- sample.int(nrow(x), 10)
    for (i in seq_along(rows))
        constant[rows[i], batch == (i - 1) %% 5 + 1] <- round(x[rows[i], 1], 1)
    single <- batch
    single[which(batch == 1)[-1]] <- 2L
    list(complete = list(data = x, batch = batch), missing = list(data = missing, batch = batch),
         constant = list(data = constant, batch = batch), single = list(data = x, batch = single))
}
set.seed(310832)
subset <- sort(sample.int(nrow(x), 500))
data <- c(subset = variants(x[subset, ], 310834), full = variants(x, 310835))
names(data) <- sub(".", "_", names(data), fixed = TRUE)
# The design needs two or more values per batch for every feature.
for (d in data) if (anyNA(d$data)) for (b in 1:5)
    stopifnot(min(rowSums(!is.na(d$data[, d$batch == b]))) >= 2)
for (name in names(data)) {
    put(data[[name]]$data, name)
    put(data[[name]]$batch, paste0(name, "_batch"))
}
put(full, "covariates")

designs <- list(none = NULL, intercept = null, cancer = full)
case <- function(data, mod = "none", par = TRUE, mean = FALSE, ref = NULL, reorder = TRUE)
    list(data = data, model = mod, par_prior = par, mean_only = mean, ref_batch = ref,
         reorder = reorder)
cases <- list()
for (name in names(data)[1:4]) for (par in c(TRUE, FALSE)) for (mean in c(FALSE, TRUE))
    for (ref in list(NULL, 2L)) for (mod in c("none", "cancer")) {
        if (mean && name == "subset_single") next
        cases[[length(cases) + 1L]] <- case(name, mod, par, mean, ref)
    }
cases <- c(cases, list(
    case("full_complete"), case("full_complete", "intercept"), case("full_complete", "cancer"),
    case("full_complete", mean = TRUE), case("full_complete", "cancer", mean = TRUE),
    case("full_complete", ref = 1L), case("full_complete", "cancer", ref = 2L),
    case("full_complete", "cancer", mean = TRUE, ref = 3L),
    case("full_missing"), case("full_missing", "cancer"), case("full_missing", "cancer", ref = 2L),
    case("full_constant", "cancer"), case("full_single", "cancer"),
    case("full_complete", "cancer", par = FALSE, reorder = FALSE)))

set.seed(310833)
orders <- lapply(1:20, function(i) sample.int(57))
for (i in seq_along(cases)) {
    k <- cases[[i]]
    input <- data[[k$data]]
    mod <- designs[[k$model]]
    fit <- function(order) quiet(ComBat(input$data[, order], input$batch[order],
        mod = if (!is.null(mod)) mod[order, , drop = FALSE], par.prior = k$par_prior,
        mean.only = k$mean_only, ref.batch = k$ref_batch))
    started <- proc.time()[["elapsed"]]
    corrected <- fit(1:57)
    cases[[i]]$seconds <- proc.time()[["elapsed"]] - started
    put(corrected, paste0("case", i))
    # Upstream tests count F test p-values below 0.05 on the corrected matrix.
    cases[[i]]$f_test <- startsWith(k$data, "full") && !anyNA(input$data)
    if (cases[[i]]$f_test) {
        p <- f.pvalue(corrected, full, null)
        put(p, paste0("p", i))
        put(p.adjust(p, "BH"), paste0("bh", i))
    }
    if (k$reorder) {
        change <- numeric(nrow(corrected))
        for (order in orders)
            change <- pmax(change, matrixStats::rowMaxs(
                abs(fit(order)[, order(order)] - corrected), na.rm = TRUE))
        put(change, paste0("reorder", i))
    }
    message(i, "/", length(cases))
}
versions <- sapply(c("sva", "Biobase", "matrixStats", "BiocParallel", "jsonlite"),
                   function(name) as.character(packageVersion(name)))
jsonlite::write_json(list(R = as.character(getRversion()), packages = as.list(versions),
    blas = basename(La_library()), lapack = La_version(), archive_sha256 = digest,
    features = features, cases = cases), file.path(out, "meta.json"),
    auto_unbox = TRUE, digits = NA, null = "null")
