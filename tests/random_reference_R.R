# Called by make_random_reference.py: score random designs with R's own kernels.
suppressPackageStartupMessages({library(Matching); library(jsonlite)})
stopifnot(as.character(packageVersion("Matching")) == "4.10.15")
args <- commandArgs(TRUE)
hidden <- function(name) getFromNamespace(name, "Matching")
stage1 <- hidden("MatchGenoudStage1caliper"); fast <- hidden("FastMatchC"); loop <- hidden("MatchLoopC")
balance <- hidden("GenBalance"); qq <- hidden("GenBalanceQQ")
num <- function(v) if (is.null(v)) NULL else as.numeric(unlist(v))
rows <- function(v) if (is.null(v)) NULL else do.call(rbind, lapply(v, num))
tol <- sqrt(.Machine$double.eps)
summaries <- list(c("mean","mean"), c("mean","max"), c("median","median"),
                  c("median","max"), c("max","mean"), c("max","max"))
out <- list()
for (d in fromJSON(args[1], simplifyVector=FALSE)) {
  X <- rows(d$x); k <- ncol(X); w <- num(d$w); restrict <- rows(d$restrict)
  ow <- if (is.null(d$weights)) rep(1, nrow(X)) else num(d$weights)
  All <- c(ATT=0, ATE=1, ATC=2)[[d$estimand]]
  exact <- if (is.null(d$exact)) NULL else unlist(d$exact)
  if (!d$replace && is.null(restrict)) restrict <- matrix(0, 1, 3)
  s <- stage1(Tr=num(d$tr), X=X, All=All, M=d$m, weights=ow, exact=exact, caliper=num(d$caliper),
              distance.tolerance=1e-5, tolerance=tol)
  W <- diag(w, nrow=k); if (min(w) < tol) W <- W + diag(k)*tol
  run <- function() {
    if (is.null(s$ecaliper) && is.null(restrict))
      return(fast(N=s$N, xvars=k, All=All, M=s$M, cdd=1e-5, ww=chol(W), Tr=s$Tr, Xmod=s$X, weights=ow)[,1:3,drop=FALSE])
    capped <- !is.null(s$ecaliper)
    m <- loop(N=s$N, xvars=k, All=All, M=s$M, cdd=1e-5, caliperflag=as.integer(capped),
              replace=d$replace, ties=d$replace, ww=chol(W), Tr=s$Tr, Xmod=s$X, weights=ow,
              CaliperVec=if (capped) s$ecaliper else 0, Xorig=if (capped) X else 0,
              restrict.trigger=!is.null(restrict), restrict=restrict, DiagWeightMatrixFlag=1)
    if (m[1,1] == 0) matrix(0, 0, 3) else m[,c(4,5,3),drop=FALSE]
  }
  rr <- run()
  # Without replacement R breaks near-ties at random: skip designs where that matters.
  if (!d$replace && !all(replicate(12, identical(run(), rr)))) next
  item <- list(id=d$id, matches=rr)
  if (nrow(rr) > 1 && sum(rr[,3]) > 1) {
    item$scores <- suppressWarnings(balance(rr, X, ks=TRUE))
    item$qq <- sapply(summaries, function(z) qq(rr, X, z[1], z[2])[1])
  }
  out[[length(out)+1]] <- item
}
write(toJSON(out, digits=I(15), auto_unbox=TRUE), args[2])
