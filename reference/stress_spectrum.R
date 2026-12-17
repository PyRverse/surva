suppressPackageStartupMessages(library(sva))
stopifnot(getRversion()=="4.6.1", packageVersion("sva")=="3.60.0", packageVersion("jsonlite")=="2.0.0")
out <- commandArgs(TRUE)[1]
group <- rep(0:1, each=12)
full <- cbind(1,group)
null <- full[,1,drop=FALSE]
fit <- function(data, weights, n) {
    notes <- character()
    ans <- tryCatch(withCallingHandlers({
        sv <- sva(data, full, null, controls=weights, n.sv=n)$sv
        list(sv=sv, projector=tcrossprod(sv))
    }, warning=function(w) {
        notes <<- c(notes,conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error=function(e) list(error=conditionMessage(e)))
    c(list(n_sv=n, notes=as.list(notes)), ans)
}
for (seed in 75121:75140) {
    set.seed(seed)
    # Right singular vectors orthogonal to the intercept and group columns.
    basis <- qr.Q(qr(cbind(full, matrix(rnorm(72),24))))[,3:5]
    left <- qr.Q(qr(matrix(rnorm(600),200)))
    a <- rnorm(100)
    b <- matrix(rnorm(200),100)
    # near: singular values 1, 0.5 and 0.5(1-gap) with two surrogates requested.
    for (gap in c(1e-2,1e-6,1e-10)) {
        x <- left %*% diag(c(1,.5,.5*(1-gap))) %*% t(basis)
        fits <- lapply(1:3, function(n) fit(x, rep(1,200), n))
        jsonlite::write_json(list(seed=seed,case="near",parameter=gap,x=x,weights=rep(1,200),
            basis=basis,fits=fits), file.path(out,sprintf("near%d_%g.json",seed,gap)),
            digits=17,auto_unbox=TRUE,null="null")
    }
    # mixed: rank-one block with unit weights, rank-two block with weight w.
    x <- rbind(outer(a,basis[,1]), b %*% diag(c(1,.5)) %*% t(basis[,2:3]))
    for (w in c(1e-4,1e-8,1e-12,1e-13,1e-14,1e-16)) {
        weights <- rep(c(1,w), each=100)
        jsonlite::write_json(list(seed=seed,case="mixed",parameter=w,x=x,weights=weights,
            basis=basis,fits=list(fit(x, weights, 2))),
            file.path(out,sprintf("mixed%d_%g.json",seed,w)),
            digits=17,auto_unbox=TRUE,null="null")
    }
}
