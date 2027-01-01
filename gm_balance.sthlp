{smcl}
{* *! version 0.4.0 31dec2026}{...}
{title:gm_balance -- Check whether matched groups look similar}

{pstd}
After matching, use this command to compare treated and control observations
before and after matching. It reads the pair frame created by {help genmatch}
or {help gm_match}. It does not change the matches or estimate a new effect.
{p_end}

{title:Syntax}
{p 8 12 2}
{cmd:gm_balance} {it:variables_to_check},
{cmd:treatment(}{it:zero_one_variable}{cmd:)}
[{cmd:pairs(}{it:pair_frame}{cmd:)} {cmd:noks} {cmd:unpaired}
{cmd:nboots(}{it:#}{cmd:)} {cmd:seed(}{it:#}{cmd:)}
{cmd:ksmethod(auto|exact|asymptotic)}]

{pstd}
Use the same treatment variable and source data as in the matching run.
Specify your pair-frame name; if omitted, the command looks for {cmd:gmpairs}.
All balance variables must be numeric and complete in the original design
sample. You can check additional variables, including constant variables,
that were not in the original distance calculation.
{p_end}

{title:Complete example with data already in Stata}

{pstd}
Run the whole block in a do-file. The frame names must be unused. The example
uses a separate frame and is a demonstration of balance diagnostics, not a
causal study of automobile manufacture.
{p_end}

{cmd}
    frame create gm_balance_example
    frame change gm_balance_example
    sysuse auto
    genmatch weight length mpg, treatment(foreign) ///
        popsize(16) generations(5) seed(42) pairs(balance_pairs)

    * Check matching variables and an additional car characteristic.
    gm_balance weight length mpg displacement, ///
        treatment(foreign) pairs(balance_pairs)
    matrix balance_table = r(balance)
    matrix list balance_table, format(%9.3f)

    * Show only before/after standardized mean differences.
    matrix smd_table = balance_table[1...,3], balance_table[1...,6]
    matrix list smd_table, format(%9.3f)
{txt}

{title:How to read the table}

{pstd}
Each row is a variable. {cmd:mean_t_before} and {cmd:mean_c_before} are the
treated and control means before matching. {cmd:mean_t_after} and
{cmd:mean_c_after} are the corresponding means among the matches.
{p_end}

{pstd}
Start with {cmd:smd_before} and {cmd:smd_after}: these express the mean gap
in standard deviation units, using the same pre-match denominator. Look at
absolute values. Going from .40 to -.04 is a much smaller gap after matching.
A common screening rule is absolute SMD below .10; it is a diagnostic,
not proof that the treatment effect is unbiased.
{p_end}

{pstd}
{cmd:variance_ratio} compares the treated and control variances after
matching. A value close to 1 means similar spread. {cmd:ks_d} compares the
whole distributions; closer to zero is better. KS entries may be missing
for binary or constant variables. Other undefined statistics may also be missing.
{p_end}

{pstd}
{cmd:paired_t_p} and {cmd:ks_p} are balance scores, not p-values for the
treatment effect. Do not read a large score as proof that the groups are
identical. Check mean gaps, spread, distributions, and retained sample sizes.
Read {cmd:r(N_matched)} and {cmd:r(N_dropped)} immediately after matching;
{cmd:gm_balance} itself returns the balance matrix and pair-frame name only.
{p_end}

{title:Keep the data connected to the matches}

{pstd}
Keep the source frame active. Do not sort, drop, or edit its original design
rows after matching, and do not edit the pair frame. The command checks a
stored fingerprint and stops if the design changed. Adding complete new
balance variables is allowed. Pair-frame observation numbers refer to source
row positions, so create a permanent ID before matching if you will export data.
{p_end}

{title:Optional settings (usually leave these alone at first)}

{phang}{cmd:noks}: omit distribution-based KS scores.
{p_end}

{phang}{cmd:unpaired}: use weighted Welch t scores instead of paired t scores.
 The output column remains named {cmd:paired_t_p}.
{p_end}

{phang}{cmd:nboots(100)}: use 100 pooled-null bootstrap draws for KS scores.
 Only values greater than 9 activate bootstrapping. {cmd:seed()} defaults to 12345.
{p_end}

{phang}{cmd:ksmethod(auto)}: default KS probability calculation, using R's rule:
 exact and conditional on ties with fewer than 100 pairs, asymptotic otherwise.
 {cmd:exact} or {cmd:asymptotic} forces one calculation. Use
 {cmd:asymptotic} to reproduce defaults from before version 0.4.0.
{p_end}

{pstd}
Means, variance ratios, and t scores use pair weights. Before-match diagnostics
use the observation weights saved at matching. KS calculations use the
expanded pair rows without fractional weighting; interpret that limitation
when pairs have fractional weights or comparison people are reused.
{p_end}

{title:Saved results}
{pstd}{cmd:r(balance)} is the displayed matrix. {cmd:r(pairs)} is the pair-frame
name. Save the matrix immediately if you need it later. Setup requirements
and a simulated job-training example are in {help genmatch}.

{title:Checking a GP design}

{pstd}
After {cmd:genmatch, optimizer(gp)}, check the same prespecified balance
variables used in that search. You can also check additional complete
pre-treatment variables to look for imbalance the search did not target.
Generated GP variables are part of the saved design: editing them will make
the fingerprint check fail. See {help genmatch##gp:the GP example}.
{p_end}

{title:Also see}
{pstd}{help genmatch}, {help gm_match}
