# Replay the shared schedule in dimension.json. Generate only the additional fits.
suppressPackageStartupMessages(library(sva))
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("jsonlite") == "2.0.0")
path <- "tests/fixtures"
ref <- jsonlite::read_json(file.path(path, "dimension.json"), simplifyVector=TRUE)
model <- ref$model
null <- model[, 1, drop=FALSE]
m <- nrow(ref$data)
n <- ncol(ref$data)
B <- dim(ref$permutations)[1]
set.seed(310828)
for (b in seq_len(B)) for (i in seq_len(m)) {
    stopifnot(all(sample.int(n) - 1L == ref$permutations[b,i,]))
}
# Use an explicit B for num.sv since sva's B controls IRW iterations.
fit_case <- function(x, constant=NULL, controls=NULL) {
    assay <- if (is.null(constant)) x else log(x + constant)
    set.seed(310828)
    k <- num.sv(assay, model, method="be", B=B)
    residual <- function(y) t(qr.resid(qr(model), t(y)))
    proportions <- function(y) {
        d <- svd(residual(y), nu=0, nv=0)$d[seq_len(n - ncol(model))]^2
        d / sum(d)
    }
    obs <- proportions(assay)
    res <- residual(assay)
    simulated <- vapply(seq_len(B), function(b) {
        shuffled <- t(vapply(seq_len(m), function(i) res[i, ref$permutations[b,i,]+1L],
                             numeric(n)))
        proportions(shuffled)
    }, numeric(length(obs)))
    # Store exceedance counts so fractional probabilities need no JSON rounding.
    hits <- cummax(rowSums(simulated >= obs))
    stopifnot(sum(hits/B <= 0.1) == k)
    fit <- if (is.null(constant)) {
        sva(x, model, null, n.sv=k, controls=controls, B=5)
    } else {
        svaseq(x, model, null, n.sv=k, constant=constant, B=5)
    }
    print(c(k, dim(fit$sv)))
    list(n_sv=k, hits=hits, shape=dim(fit$sv), projector=tcrossprod(fit$sv),
         gamma=fit$pprob.gam, biology=fit$pprob.b)
}
zero <- diag(n)[rep(seq_len(n), length.out=m), ]
counts <- round(10 * pmax(ref$data, 0))
cases <- list(irw=fit_case(ref$data), zero=fit_case(zero),
              moderated=fit_case(counts, constant=2.5),
              controls=fit_case(ref$data, controls=rep(c(1,0,.5,0), length.out=m)))
stopifnot(cases$irw$n_sv == ref$n_sv, cases$zero$n_sv == 0L)
jsonlite::write_json(list(R=as.character(getRversion()), sva=as.character(packageVersion("sva")),
    seed=310828, null_model=null, cases=cases), file.path(path, "automatic.json"),
    digits=17, auto_unbox=TRUE, matrix="rowmajor", null="null")
