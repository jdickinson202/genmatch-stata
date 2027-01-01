{smcl}
{* *! version 0.5.0 01jan2027}{...}
{title:gm_match -- Make matches using weights you already have}

{pstd}
Use {cmd:genmatch} first to find distance weights. Save those weights in a
Stata matrix. Then {cmd:gm_match} can make matches with those weights without
running the optimizer again. The weights say how strongly to penalize each
covariate difference; they are not regression coefficients or survey weights.
{p_end}

{title:Syntax}
{p 8 12 2}
{cmd:gm_match} {it:matching_variables} {ifin},
{cmd:treatment(}{it:zero_one_variable}{cmd:)}
{cmd:weights(}{it:matrix_name}{cmd:)} [{it:other_options}]

{pstd}
The treatment variable must be 1 for treated observations and 0 for controls.
Other options are the matching and reporting options in {help genmatch}, such
as {cmd:outcome()}, {cmd:exact()}, {cmd:caliper()}, {cmd:m()}, and {cmd:pairs()}.
Search options do not trigger a search when weights are supplied.
{p_end}

{title:Complete example with Stata's built-in data}

{pstd}
Paste this into a do-file. It uses a new frame so your original dataset stays
in its own frame. The frame names must be unused. This automobile example
teaches the commands; it does not establish a causal effect of foreign manufacture.
{p_end}

{cmd}
    frame create gm_match_example
    frame change gm_match_example
    sysuse auto

    * Search once, then save the weights immediately.
    genmatch weight length mpg, treatment(foreign) ///
        popsize(16) generations(5) seed(42) pairs(first_pairs)
    matrix saved_weights = r(weights)
    matrix list saved_weights

    * Use the same design and weights, without a new search.
    gm_match weight length mpg, treatment(foreign) ///
        weights(saved_weights) seed(42) outcome(price) pairs(second_pairs)
    scalar matched_price_difference = r(effect)
    matrix matched_balance = r(balance)
    display "Matched price difference, dollars: " matched_price_difference
    matrix list matched_balance, format(%9.3f)
    gm_balance weight length mpg, treatment(foreign) pairs(second_pairs)
{txt}

{pstd}
The default effect is ATT for retained treated observations. It is treated
minus control, with no standard error or confidence interval. Adding
{cmd:outcome(price)} does not change the matches.
{p_end}

{title:Rules for reusing weights}

{phang}Keep the same variables in the same order. In this example, weight
 comes first, then length, then mpg.
{p_end}

{phang}Keep the same sample and matching settings, including exact variables,
 calipers, number of neighbors, target group, replacement, ties, observation
 weights, restrictions, and seed, if you want to reproduce the original matches.
{p_end}

{phang}Use a new pair-frame name each time. Existing pair frames are never
 overwritten.
{p_end}

{phang}Weights can be a nonnegative diagonal matrix or a row/column vector,
 with one entry per matching variable and at least one positive entry.
 Arbitrary full distance matrices are not supported.
{p_end}

{pstd}
You can deliberately apply weights to another sample, but the matches and
balance may change. Check them again rather than assuming the first sample's
balance carries over. The command standardizes variables within its design
sample, so changing that sample can also change the meaning of the distance.
{p_end}

{title:Saved results and setup}

{pstd}
Returns the same {cmd:r()} results as {help genmatch}, including
{cmd:r(weights)}, {cmd:r(balance)}, {cmd:r(pairs)}, {cmd:r(N_matched)},
{cmd:r(N_dropped)}, and {cmd:r(effect)} when an outcome is specified.
Save them immediately before another command replaces {cmd:r()}.
Requires only Stata 16+ unless you ask for {cmd:engine(python)}; see {help genmatch}
for setup, the job-training example, and troubleshooting.
{p_end}

{title:Weights learned with genetic programming}

{pstd}
After {cmd:genmatch, optimizer(gp)}, save {cmd:r(covariates)} as well as
{cmd:r(weights)}. The covariate list includes generated GP variables; use that
expanded list with {cmd:gm_match}. Preserve those variables and supply the
original {cmd:balance()} checklist. See {help genmatch##gp:the GP example}
for a complete script and the special rule for reusing calipers.
{p_end}

{title:Also see}
{pstd}{help genmatch}, {help gm_balance}
