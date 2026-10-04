# Optional reference generator. Run with Rscript after installing Matching.
# Stochastic GenMatch equivalence is deliberately NOT tested.
library(Matching)
X <- matrix(c(0,2,4,.1,2.1,4.1), ncol=1)
Tr <- c(1,1,1,0,0,0)
Y <- c(3,5,7,0,2,4)
for (est in c("ATT","ATC","ATE")) {
  result <- Match(Y=Y,Tr=Tr,X=X,Weight.matrix=matrix(1),estimand=est)
  stopifnot(abs(result$est-3)<1e-12)
  cat("Estimand:",est,"effect:",result$est,"\n")
  print(data.frame(treated=result$index.treated,control=result$index.control,
                   pair_weight=result$weights))
}
X <- matrix(c(0,2,-1,1,3), ncol=1)
Tr <- c(1,1,0,0,0)
result <- Match(Tr=Tr,X=X,Weight.matrix=matrix(1),ties=TRUE,M=1)
print(data.frame(treated=result$index.treated,control=result$index.control,
                 pair_weight=result$weights))
stopifnot(length(result$weights)==4,all(abs(result$weights-.5)<1e-12))

# Verify the exact paired score convention inspected in GenBalance.R.
mt <- getFromNamespace("Mt.test.pvalue","Matching")
t <- c(3,5,8); c <- c(1,2,4); w <- rep(1,3)
d <- t-c
expected <- 2*pt(abs(mean(d)/sqrt(sum((d-mean(d))^2)/9)), df=2,lower.tail=FALSE)
stopifnot(abs(mt(t,c,w)-expected)<1e-12)
cat("Reference paired t score:",expected,"\n")
