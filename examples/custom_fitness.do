* Custom scoring functions for genmatch, written in Mata.
* Run this file once, then use fitfunction(smd_loss) or lossfunction(mean_pvalue).
version 16.0
capture mata: mata drop smd_loss()
capture mata: mata drop mean_pvalue()
mata:
// A custom fitness is minimized, in the order returned.
// matches: treated row, control row, pair weight; balance: one row per person.
// Rows are numbered within the design sample, as in R GenMatch.
real rowvector smd_loss(real matrix matches, real matrix balance)
{
    real rowvector gap, scale

    gap = mean(balance[matches[.,1],.] - balance[matches[.,2],.], matches[.,3])
    scale = sqrt(diagonal(variance(balance)))'
    scale = scale + (scale :== 0)
    return(sort(abs(gap :/ scale)', -1)')
}

// A custom p-value loss is maximized, like R GenMatch's loss function.
real scalar mean_pvalue(real rowvector scores)
    return(mean(scores'))
end
