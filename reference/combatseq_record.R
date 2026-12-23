# Helpers for the ComBat-seq scripts: call ComBat_seq and keep the estimates inside it.
# ComBat_seq returns only counts, so the edgeR functions that it imports are wrapped.
quiet <- function(expr) {
    utils::capture.output(value <- suppressMessages(expr))
    value
}
seen <- new.env()
wrap <- function(name, wrapper) {
    imports <- parent.env(asNamespace("sva"))
    environment(wrapper) <- list2env(list(original = get(name, imports), seen = seen),
                                     parent = globalenv())
    unlockBinding(name, imports)
    assign(name, wrapper, imports)
}
wrap("estimateGLMCommonDisp", function(...) {
    value <- original(...)
    seen$common <- c(seen$common, value)
    value
})
wrap("glmFit.default", function(...) {  # Called by ComBat_seq for the second fit only.
    value <- original(...)
    seen$fit <- value
    value
})

run_combatseq <- function(counts, batch, group, covariates, full_mod = TRUE, shrink = FALSE,
                          shrink_disp = FALSE, subset = NULL) {
    seen$common <- NULL
    seconds <- system.time(corrected <- quiet(ComBat_seq(counts, batch, group = group,
        covar_mod = covariates, full_mod = full_mod, shrink = shrink, shrink.disp = shrink_disp,
        gene.subset.n = subset)))[["elapsed"]]
    first <- match(levels(factor(batch)), as.character(batch))
    list(corrected = corrected, common_dispersion = seen$common,
         dispersion = unname(seen$fit$dispersion[, first]),
         gamma_hat = unname(seen$fit$coefficients[, seq_along(first)]), seconds = seconds)
}

adjusted_genes <- function(counts, batch)
    sum(Reduce(`&`, lapply(unique(batch), function(b) rowSums(counts[, batch == b]) > 0)))

# Find how much R differs from itself when the samples are in another order: the number of
# corrected cells that change and the largest relative change in a common dispersion.
reordered_changes <- function(orders, result, counts, batch, group, covariates, ...) {
    changed <- matrix(FALSE, nrow(counts), ncol(counts))
    dispersion <- 0
    for (i in seq_len(orders)) {
        order <- sample.int(ncol(counts))
        moved <- run_combatseq(counts[, order], batch[order], group[order],
                               covariates[order, , drop = FALSE], ...)
        changed <- changed | moved$corrected[, order(order)] != result$corrected
        dispersion <- max(dispersion, abs(moved$common_dispersion / result$common_dispersion - 1))
    }
    list(orders = orders, cells = sum(changed), common_dispersion = dispersion)
}
