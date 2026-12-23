# Run svaseq, num.sv, ComBat and ComBat_seq on public data. See docs/public-data-protocol.md.
# Usage, from the repository root:
#   Rscript --vanilla reference/public_data.R <downloads> <new-directory>
# <downloads> holds the files named below. With edgeR 5.0.1 (Bioconductor 3.24) nothing is run in
# other sample orders. The outputs hold public expression data. Keep them temporary.
suppressPackageStartupMessages({library(edgeR); library(sva)})
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 2L)
newer <- packageVersion("edgeR") == "5.0.1"
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == if (newer) "3.62.1" else "3.60.0",
          newer || packageVersion("edgeR") == "4.10.7", packageVersion("jsonlite") == "2.0.0")
source("reference/combatseq_record.R")
downloads <- arguments[1]
out <- arguments[2]
stopifnot(dir.create(out))
digests <- c(
    griffith.tsv = "1ae6f42ec78244fdd1e176a4cce212a65f108ac0039635a0fc51752c937aabf4",
    zebrafishRNASeq_1.34.0.tar.gz =
        "f0e8cdf0fe9b1dd78f5226a7a459294f62056c2b45c577f25ed506861cc2acc8",
    airway_1.34.0.tar.gz = "e317068add8ee4e27089712e4c131dbee21452622781700fb08ce2a946e189bd",
    bottomly_count_table.txt = "0a806262af4379fabde0819c80cedc367421b0da18afbdfa0ec0670cb81362e8",
    bottomly_phenodata.txt = "e740f7e06741cc79feb87d68a9d85e435c4ad89ef1ff02112c4f8b70aa9af6ad",
    pasilla_1.42.0.tar.gz = "9bebb3c92cb6c1d0baf23e10c881bfb722b953e110b2d26737bed796427737a0",
    HarmanData_1.42.0.tar.gz = "8aa2e21f31a476a5173ef465c36959756f2605a104de7de569e2ea5c20b06895")
for (name in names(digests)) {
    found <- system2("sha256sum", shQuote(file.path(downloads, name)), stdout = TRUE)
    if (substr(found, 1, 64) != digests[[name]]) stop("unexpected content of ", name)
}
member <- function(archive, path) {
    untar(file.path(downloads, archive), files = path, exdir = tempdir())
    file.path(tempdir(), path)
}
loaded <- function(archive, path) {
    values <- new.env()
    load(member(archive, path), values)
    values
}
put <- function(value, ...) writeBin(as.double(value), file.path(out, paste0(..., ".bin")),
                                     size = 8, endian = "little")

# Count data: a matrix, the group and, for real batches, the batch.
read_counts <- function() {
    griffith <- read.delim(file.path(downloads, "griffith.tsv"), as.is = TRUE)
    zebrafish <- loaded("zebrafishRNASeq_1.34.0.tar.gz", "zebrafishRNASeq/data/zfGenes.rda")
    airway <- loaded("airway_1.34.0.tar.gz", "airway/data/airway.RData")$airway
    bottomly <- read.delim(file.path(downloads, "bottomly_count_table.txt"), row.names = 1)
    mice <- read.table(file.path(downloads, "bottomly_phenodata.txt"), header = TRUE)
    stopifnot(identical(colnames(bottomly), as.character(mice$sample.id)))
    folder <- "pasilla/inst/extdata/pasilla_"
    pasilla <- read.delim(member("pasilla_1.42.0.tar.gz", paste0(folder, "gene_counts.tsv")),
                          row.names = 1)
    flies <- read.csv(member("pasilla_1.42.0.tar.gz", paste0(folder, "sample_annotation.csv")))
    flies <- flies[match(colnames(pasilla), sub("fb$", "", flies$file)), ]
    stopifnot(!anyNA(flies$type))
    list(griffith = list(counts = as.matrix(griffith[, 3:18]), fits = 1:8,
                         group = rep(rep(c("UHR", "HBR"), each = 4), 2)),
         zebrafish = list(counts = as.matrix(zebrafish$zfGenes), fits = 1:3,
                          group = rep(c("control", "treated"), each = 3)),
         airway = list(counts = SummarizedExperiment::assay(airway, "counts"), fits = 1:5,
                       group = as.character(airway$dex)),
         bottomly = list(counts = as.matrix(bottomly), fits = 1:5,
                         group = as.character(mice$strain), batch = mice$experiment.number),
         pasilla = list(counts = as.matrix(pasilla), group = flies$condition, batch = flies$type))
}

# The F test of sva with the difference of the two residuals squared, not two sums subtracted.
residuals_f_test <- function(dat, mod, mod0) {
    residual <- function(design) {
        q <- qr.Q(qr(design))
        dat - tcrossprod(dat %*% q, q)
    }
    full <- residual(mod)
    df1 <- ncol(mod) - ncol(mod0)
    df2 <- ncol(dat) - ncol(mod)
    f <- (rowSums((residual(mod0) - full)^2) / df1) / (rowSums(full^2) / df2)
    1 - pf(f, df1 = df1, df2 = df2)
}
with_f_test <- function(replacement, expr) {
    space <- asNamespace("sva")
    original <- get("f.pvalue", space)
    change <- function(value) {
        unlockBinding("f.pvalue", space)
        assign("f.pvalue", value, space)
    }
    change(replacement)
    on.exit(change(original))
    force(expr)
}

data <- read_counts()
results <- list(svaseq = list(), num_sv = list(), combat = list(), combatseq = list())
for (name in c("griffith", "zebrafish", "airway", "bottomly")) {
    set <- data[[name]]
    counts <- unname(set$counts)
    counts <- counts[rowSums(counts > 5) >= 2 & apply(counts, 1, function(x) any(x != x[1])), ]
    n <- ncol(counts)
    model <- unname(cbind(1, as.integer(factor(set$group)) - 1))
    null <- model[, 1, drop = FALSE]
    logged <- log(counts + 1)
    put(counts, "counts_", name)
    put(model, "model_", name)
    set.seed(310850)
    orders <- if (!newer) lapply(1:20, function(i) sample.int(n))
    for (k in set$fits) {
        fit <- function(order = seq_len(n)) quiet(svaseq(counts[, order],
            model[order, , drop = FALSE], null, n.sv = k, B = 5))
        p_values <- function(sv, order = seq_len(n))
            f.pvalue(logged[, order], cbind(model[order, ], sv), cbind(null, sv))
        seconds <- system.time(result <- fit())[["elapsed"]]
        p <- p_values(result$sv)
        id <- paste0(name, "_", k)
        put(result$sv, "sv_", id)
        put(result$pprob.gam, "gam_", id)
        put(result$pprob.b, "b_", id)
        put(p, "p_", id)
        put(residuals_f_test(logged, cbind(model, result$sv), cbind(null, result$sv)),
            "residuals_same_", id)
        other <- with_f_test(residuals_f_test, fit())
        put(other$sv, "residuals_sv_", id)
        put(other$pprob.gam, "residuals_gam_", id)
        put(other$pprob.b, "residuals_b_", id)
        put(residuals_f_test(logged, cbind(model, other$sv), cbind(null, other$sv)),
            "residuals_p_", id)
        projector <- p_change <- 0
        for (order in orders) {
            moved <- fit(order)$sv
            back <- order(order)
            projector <- max(projector, abs(tcrossprod(moved)[back, back] -
                                                tcrossprod(result$sv)))
            p_change <- max(p_change, abs(p_values(moved, order) - p))
        }
        results$svaseq[[id]] <- list(data = name, n_sv = k, genes = nrow(counts), samples = n,
            seconds = seconds, R_reordered = if (!newer) list(projector = projector,
                                                              p_value = p_change))
        cat(sprintf("svaseq %s: %.1f s\n", id, seconds))
    }
    chosen <- num.sv(logged, model, method = "be", B = 20, seed = 310851)
    set.seed(310851)  # The draws of num.sv: sample() for every row of every round.
    schedule <- vapply(seq_len(20 * nrow(counts)), function(i) sample.int(n), integer(n))
    writeBin(as.integer(schedule - 1L), file.path(out, paste0("schedule_", name, ".bin")),
             size = 4, endian = "little")
    results$num_sv[[name]] <- list(data = name, n_sv = chosen)
}

for (name in c("olf", "imr90")) {
    set.seed(310852)
    source <- loaded("HarmanData_1.42.0.tar.gz",
                     paste0("HarmanData/data/", toupper(name), ".rdata"))
    x <- unname(as.matrix(source[[paste0(name, ".data")]]))
    info <- source[[paste0(name, ".info")]]
    batch <- as.integer(info$Batch)
    n <- ncol(x)
    model <- unname(model.matrix(~factor(info$Treatment)))
    rows <- sort(sample.int(nrow(x), 500))
    put(x, "expression_", name)
    put(model, "groups_", name)
    cases <- expand.grid(option = c("parametric", "mean_only", "ref_batch", "nonparametric"),
                         groups = c(FALSE, TRUE), stringsAsFactors = FALSE)
    for (i in seq_len(nrow(cases))) {
        option <- cases$option[i]
        groups <- cases$groups[i]
        values <- if (option == "nonparametric") x[rows, ] else x
        fit <- function(order) quiet(ComBat(values[, order], batch[order],
            mod = if (groups) model[order, ], par.prior = option != "nonparametric",
            mean.only = option == "mean_only", ref.batch = if (option == "ref_batch") 1L))
        seconds <- system.time(corrected <- fit(seq_len(n)))[["elapsed"]]
        id <- paste(name, option, if (groups) "groups" else "none", sep = "_")
        put(corrected, "combat_", id)
        put(f.pvalue(corrected, model, model[, 1, drop = FALSE]), "combat_p_", id)
        if (!newer) {
            change <- 0
            set.seed(310853)
            for (j in 1:20) {
                order <- sample.int(n)
                change <- pmax(change, matrixStats::rowMaxs(
                    abs(fit(order)[, order(order)] - corrected)))
            }
            put(change, "combat_change_", id)
        }
        results$combat[[id]] <- list(data = name, option = option, groups = groups, batch = batch,
            rows = if (option == "nonparametric") rows - 1L, features = nrow(values),
            seconds = seconds)
    }
    cat("ComBat", name, "\n")
}

set.seed(310852)
rows <- sort(sample.int(nrow(data$bottomly$counts), 500))
for (name in c("bottomly", "pasilla")) {
    set <- data[[name]]
    put(set$counts, "all_counts_", name)
    for (kind in c("no_group", "group", "group_ignored", if (name == "bottomly") "shrink")) {
        shrink <- kind == "shrink"
        counts <- unname(if (shrink) set$counts[rows, ] else set$counts)
        storage.mode(counts) <- "integer"
        group <- if (kind != "no_group") set$group
        full_mod <- kind != "group_ignored"
        result <- run_combatseq(counts, set$batch, group, NULL, full_mod, shrink, shrink)
        id <- paste0(name, "_", kind)
        if (!newer) {
            set.seed(310854)
            result$R_reordered <- reordered_changes(5L, result, counts, set$batch, group, NULL,
                                                    full_mod, shrink, shrink)
        }
        put(result$corrected, "combatseq_", id)
        result$corrected <- NULL
        results$combatseq[[id]] <- c(list(data = name, kind = kind, batch = set$batch,
            group = set$group, full_mod = full_mod, shrink = shrink,
            rows = if (shrink) rows - 1L), result)
        cat(sprintf("ComBat_seq %s: %.1f s\n", id, result$seconds))
    }
}
versions <- lapply(c(sva = "sva", edgeR = "edgeR", limma = "limma", genefilter = "genefilter",
                     mgcv = "mgcv", jsonlite = "jsonlite"),
                   function(name) as.character(packageVersion(name)))
jsonlite::write_json(c(list(R = as.character(getRversion()), packages = versions,
                            input_sha256 = as.list(digests)), results),
    file.path(out, "results.json"), digits = 17, auto_unbox = TRUE, null = "null",
    matrix = "rowmajor")
