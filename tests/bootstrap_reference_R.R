# R's own bootstrap KS p-values for the random designs. Run from the repository
# root; needs Matching and jsonlite. Arguments: part (0, 1, ...), number of parts,
# output file. r_fixtures/bootstrap_ks.csv joins 4 parts, sorted, under a header.
#
# common_p: Matching's unmodified GenBalance, with sample() replaced by a small
#   generator that the Stata and Python tests repeat, so p-values must be equal.
# r_p: the same function with R's own random numbers; equal only on average.
suppressPackageStartupMessages({library(Matching); library(jsonlite)})
stopifnot(as.character(packageVersion("Matching")) == "4.10.15")
COMMON <- 100; OWN <- 1000
original <- getFromNamespace("GenBalance", "Matching")
fast <- getFromNamespace("ks.fast", "Matching")
shared <- original
state <- 1
environment(shared) <- list2env(list(sample = function(x, size, replace) {
  stopifnot(replace, size == length(x))
  out <- numeric(size)
  for (i in seq_len(size)) { state <<- (16807*state) %% 2147483647; out[i] <- floor(state/2147483647*size) + 1 }
  x[out]
}), parent = asNamespace("Matching"))
rows <- function(v) do.call(rbind, lapply(v, function(r) as.numeric(unlist(r))))
args <- commandArgs(TRUE); part <- as.integer(args[1]); parts <- as.integer(args[2])
out <- NULL
for (d in fromJSON(gzfile("tests/r_fixtures/random_designs.json.gz"), simplifyVector = FALSE)) {
  if (d$id %% parts != part || is.null(d$expected$scores)) next
  X <- rows(d$x); rr <- rows(d$expected$matches); k <- ncol(X)
  state <- d$id + 1
  common <- suppressWarnings(shared(rr, X, nboots = COMMON))[k + 1:k]
  set.seed(d$id + 1)
  own <- suppressWarnings(original(rr, X, nboots = OWN))[k + 1:k]
  for (j in 1:k) if (length(unique(X[, j])) > 2)
    out <- rbind(out, c(d$id, j, nrow(rr), fast(X[rr[,1],j], X[rr[,2],j], nrow(rr), nrow(rr), 2*nrow(rr)), common[j], own[j]))
}
write.table(signif(out, 15), args[3], sep = ",", row.names = FALSE, col.names = FALSE)
