# Generate synthetic fixtures using the real Bioconductor reference functions.
# No upstream experimental dataset is copied. Original fixture script: GPL-3.0-or-later.
# Run from the repository root, with SURVA_R_LIBS listing extra library paths.
extra <- Sys.getenv("SURVA_R_LIBS")
if (nzchar(extra)) .libPaths(c(strsplit(extra, .Platform$path.sep, fixed=TRUE)[[1]], .libPaths()))
suppressPackageStartupMessages(library(sva))
stopifnot(as.character(packageVersion("sva")) == "3.60.0")
stopifnot(as.character(getRversion()) == "4.6.1")
if (!requireNamespace("jsonlite", quietly=TRUE)) stop("jsonlite is required")
out <- "tests/fixtures"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write_fixture <- function(value, name) {
  jsonlite::write_json(value, file.path(out, name), digits=17, auto_unbox=TRUE,
                       pretty=FALSE, na="null", null="null", matrix="rowmajor")
}
capture_sva <- function(dat, mod, mod0, nsv, seq=FALSE, controls=NULL, B=5) {
  fit <- if (seq) svaseq(dat, mod, mod0, n.sv=nsv, controls=controls, B=B) else
                    sva(dat, mod, mod0, n.sv=nsv, controls=controls, B=B)
  list(data=dat, model=mod, null_model=mod0, n_sv=nsv, n_iter=B,
       controls=controls, seq=seq, sv=fit$sv,
       projector=fit$sv %*% t(fit$sv), pprob_gam=fit$pprob.gam, pprob_b=fit$pprob.b)
}
set.seed(310825)
m <- 500L
n <- 30L
group <- rep(c(0,1), each=n/2)
age <- seq(-1,1,length.out=n)
mod <- model.matrix(~group+age)
mod0 <- model.matrix(~age)
z <- cbind(sin(seq_len(n)), cos(seq_len(n)*.7))
z <- scale(z, center=TRUE, scale=FALSE)
loading <- matrix(rnorm(m*2),m,2)
loading[seq(1,m,4),] <- 0
bio <- rnorm(m) * rep(c(0,0,1,0), length.out=m)
dat <- matrix(rnorm(m*n),m,n) + 1.4 * loading %*% t(z) +
       1.2 * outer(bio,group) + outer(rnorm(m,0,.3),age) + rnorm(m,5,.3)
write_fixture(capture_sva(dat,mod,mod0,2), "irw_two.json")
write_fixture(capture_sva(dat,mod,mod0,1,B=3), "irw_one.json")
controls <- rep(c(1,1,0,0,.5),length.out=m)
write_fixture(capture_sva(dat,mod,mod0,2,controls=controls), "supervised.json")
# A separate moderate-depth count example exercises svaseq's log(x+1) path.
set.seed(310826)
rates <- exp(3 + .6*loading %*% t(z) + .7*outer(bio,group))
counts <- matrix(rpois(m*n, rates),m,n)
write_fixture(capture_sva(counts,mod,mod0,2,seq=TRUE), "svaseq.json")
write_fixture(list(data=dat,model=mod,null_model=mod0,
                   pvalues=f.pvalue(dat,mod,mod0)), "f_test.json")
set.seed(310827)
p <- c(runif(400),rbeta(250,.25,1),rep(.001,10),0,1)
x <- qnorm(pmin(pmax(p,1e-8),1-1e-8))
den <- density(x,adjust=1.5)
sm <- smooth.spline(den$x,den$y)
write_fixture(list(pvalues=p,lfdr=sva:::edge.lfdr(p),density_x=den$x,
                   density_y=den$y,smooth_at_x=predict(sm,x)$y,
                   spar=sm$spar,lambda=sm$lambda,df=sm$df), "local_fdr.json")
# Capture the exact row-wise permutation schedule used by num.sv. Replaying
# R's seed captures its sample() draws; Python intentionally has a different RNG.
selection <- c(1:10,16:25)
small <- dat[seq_len(160),selection]
design <- model.matrix(~group[selection])
B <- 12L
set.seed(310828)
estimated <- num.sv(small,design,method="be",B=B)
set.seed(310828)
schedule <- array(NA_integer_,c(B,nrow(small),ncol(small)))
for (b in seq_len(B)) for (i in seq_len(nrow(small))) {
  schedule[b,i,] <- sample.int(ncol(small),replace=FALSE)-1L
}
H <- design %*% solve(t(design)%*%design) %*% t(design)
res <- small - t(H%*%t(small))
ndf <- min(dim(small))-ceiling(sum(diag(H)))
stat <- svd(res)$d[seq_len(ndf)]^2
stat <- stat/sum(stat)
nullstats <- matrix(NA_real_,B,ndf)
for (b in seq_len(B)) {
  shuffled <- t(vapply(seq_len(nrow(small)), function(i) res[i,schedule[b,i,]+1L],
                        numeric(ncol(small))))
  shuffled <- shuffled - t(H%*%t(shuffled))
  vals <- svd(shuffled)$d[seq_len(ndf)]^2
  nullstats[b,] <- vals/sum(vals)
}
pvals <- cummax(colMeans(sweep(nullstats,2,stat,">=")))
stopifnot(sum(pvals<=.1)==estimated)
write_fixture(list(data=small,model=design,permutations=schedule,n_sv=estimated,
                   pvalues=pvals,observed=stat,permuted=nullstats), "dimension.json")
versions <- vapply(c("sva","mgcv","genefilter","BiocParallel","jsonlite"),
                    function(p) as.character(packageVersion(p)), character(1))
write_fixture(list(R=as.character(getRversion()),packages=as.list(versions),
  upstream_commit="87a4798db8134fd0952a516489dd555545a92d36",
  method="Synthetic data; direct calls to sva, svaseq, f.pvalue, num.sv and edge.lfdr",
  rng="R Mersenne-Twister, Inversion, Rejection; explicit seeds in generate.R"),
  "provenance.json")
