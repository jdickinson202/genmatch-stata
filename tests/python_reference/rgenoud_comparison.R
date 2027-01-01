#!/usr/bin/env Rscript
# Run the reference Matching::GenMatch / rgenoud search for the Python benchmark.
# Arguments: input.csv output-prefix seed population generations
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5) stop("expected input.csv output-prefix seed population generations")
suppressPackageStartupMessages(library(Matching))
input <- read.csv(args[1], check.names=FALSE)
x <- as.matrix(input[grep("^x_", names(input))])
b <- as.matrix(input[grep("^b_", names(input))])
seed <- as.integer(args[3])
RNGversion("3.5.3")
set.seed(seed)
fit <- GenMatch(Tr=input$tr, X=x, BalanceMatrix=b,
                pop.size=as.integer(args[4]), max.generations=as.integer(args[5]),
                wait.generations=100, hard.generation.limit=TRUE,
                unif.seed=seed, int.seed=seed + 1, print.level=0)
prefix <- args[2]
write.csv(data.frame(weight=as.numeric(fit$par)), paste0(prefix, "_weights.csv"),
          row.names=FALSE, eol="\n")
write.csv(data.frame(treated=fit$matches[,1], control=fit$matches[,2],
                     weight=fit$matches[,3]), paste0(prefix, "_pairs.csv"),
          row.names=FALSE, eol="\n")
write.csv(data.frame(value=as.numeric(fit$value)), paste0(prefix, "_value.csv"),
          row.names=FALSE, eol="\n")
