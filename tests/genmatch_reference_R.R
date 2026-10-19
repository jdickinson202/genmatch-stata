# GenMatch-only deterministic references from the installed Matching 4.10-15.
# No optimizer search-path equivalence is asserted.
library(Matching)
stopifnot(as.character(packageVersion("Matching")) == "4.10.15")
dir.create("tests/r_fixtures", showWarnings=FALSE)
x <- matrix(c(0,10,1,2,9), ncol=1)
tr <- c(1,1,0,0,0)
for (case in c("att", "atc", "ate", "weighted", "restrict", "caliper", "noreplacement")) {
  est <- if (case == "atc") "ATC" else if (case == "ate") "ATE" else "ATT"
  ow <- if (case == "weighted") c(2,3,.5,1.5,2) else rep(1,5)
  args <- list(Tr=tr, X=x, estimand=est, Weight.matrix=matrix(1))
  if (case == "weighted") args$weights <- ow
  if (case == "restrict") args$restrict <- matrix(c(1,5,0),nrow=1)
  if (case == "caliper") args$caliper <- .5
  if (case == "noreplacement") args$replace <- FALSE
  m <- do.call(Match,args)
  rr <- cbind(m$index.treated,m$index.control,m$weights)
  write.csv(data.frame(treated=rr[,1], control=rr[,2], weight=rr[,3]),
            paste0("tests/r_fixtures/",case,"_pairs.csv"), row.names=FALSE, eol="\n")
  f <- getFromNamespace("GenBalance", "Matching")(rr,x,ks=FALSE)
  write.csv(data.frame(score=sort(f)),paste0("tests/r_fixtures/",case,"_fitness.csv"),row.names=FALSE, eol="\n")
}
# A separate two-column exact-matching fixture exercises R's exact vector
# semantics, rather than merely the port's own analytic exact-match test.
x_exact <- rbind(c(0,0), c(0,10), c(0,1), c(0,9), c(1,0), c(1,10))
tr_exact <- c(1,1,0,0,0,0)
m_exact <- Match(Tr=tr_exact, X=x_exact, Weight.matrix=diag(2), exact=c(TRUE,FALSE))
rr_exact <- cbind(m_exact$index.treated,m_exact$index.control,m_exact$weights)
write.csv(data.frame(treated=rr_exact[,1], control=rr_exact[,2], weight=rr_exact[,3]),
          "tests/r_fixtures/exact_pairs.csv", row.names=FALSE, eol="\n")
f_exact <- getFromNamespace("GenBalance", "Matching")(rr_exact,x_exact,ks=FALSE)
write.csv(data.frame(score=sort(f_exact)), "tests/r_fixtures/exact_fitness.csv", row.names=FALSE, eol="\n")
x2 <- cbind(c(0,10,0,6,10,4), c(0,10,6,0,4,10))
tr2 <- c(1,1,0,0,0,0)
g <- GenMatch(Tr=tr2, X=x2, ks=FALSE, Domains=cbind(c(1,1),c(1,1)),
              starting.values=c(1,1), pop.size=16, max.generations=1,
              wait.generations=1, hard.generation.limit=TRUE, print.level=0)
write.csv(data.frame(score=g$value), "tests/r_fixtures/genmatch_fixed_fitness.csv", row.names=FALSE, eol="\n")
rr <- g$matches[,1:3]
qq <- getFromNamespace("GenBalanceQQ", "Matching")
for (objective in c("qqmean.mean", "qqmean.max", "qqmedian.median", "qqmedian.max", "qqmax.mean", "qqmax.max")) {
  parts <- strsplit(objective,".",fixed=TRUE)[[1]]
  f <- qq(rr,x2,summarystat=sub("qq","",parts[1]),summaryfunc=parts[2])
  write.csv(data.frame(score=as.vector(f)),paste0("tests/r_fixtures/",objective,"_fitness.csv"),row.names=FALSE, eol="\n")
}
cat("GenMatch-only R fixtures generated with Matching",as.character(packageVersion("Matching")),"\n")
