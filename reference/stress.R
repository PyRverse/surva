suppressPackageStartupMessages(library(sva))
stopifnot(getRversion()=="4.6.1", packageVersion("sva")=="3.60.0", packageVersion("jsonlite")=="2.0.0")
out <- commandArgs(TRUE)[1]
group <- rep(0:1, each=12)
full <- cbind(1,group)
null <- full[,1,drop=FALSE]
for (seed in 75101:75120) {
    set.seed(seed)
    q <- qr.Q(qr(cbind(full, matrix(rnorm(48),24))))
    z <- cbind(.6*scale(group)+.8*sqrt(23)*q[,3],sqrt(23)*q[,4])
    x <- matrix(rnorm(4800),200) + matrix(rnorm(400),200)%*%t(z) +
        outer(as.numeric(1:200<=40)*1.5, group)
    low <- matrix(rpois(4800,exp(.3+.4*x)),200)
    tied <- qr.Q(qr(matrix(rnorm(400),200))) %*% diag(c(1,.99999999)) %*% t(q[,3:4])
    for (name in c("partial","low","tiny","tied","deficient")) {
        data <- switch(name, low=low, tied=tied, x)
        weights <- switch(name, tiny=rep(1e-12,200), tied=rep(1,200),
                          deficient=c(1,rep(0,199)), NULL)
        notes <- character()
        ans <- tryCatch(withCallingHandlers({
            fun <- if(name=="low") svaseq else sva
            fit <- fun(data, full, null, controls=weights, n.sv=2, B=5)
            p <- if(is.null(weights)) f.pvalue(if(name=="low") log1p(data) else data,
                    cbind(full,fit$sv), cbind(null,fit$sv)) else NULL
            result <- list(projector=tcrossprod(fit$sv),p=p)
            if (name=="low") {
                # Reconstruct the first group test in sva 3.60.0 irwsva.build.
                logged <- log(data+1)
                residual <- logged %*% (diag(nrow(full)) -
                    full %*% solve(crossprod(full)) %*% t(full))
                initial <- eigen(t(residual) %*% residual)$vectors[,1:2]
                result$first <- f.pvalue(logged, cbind(full,initial), cbind(null,initial))
            }
            result
        }, warning=function(w) {
            notes <<- c(notes,conditionMessage(w))
            invokeRestart("muffleWarning")
        }), error=function(e) list(error=conditionMessage(e)))
        jsonlite::write_json(c(list(seed=seed,case=name,x=data,weights=weights,notes=as.list(notes)),ans),
            file.path(out,paste0(name,seed,".json")), digits=17,auto_unbox=TRUE,null="null")
    }
}
