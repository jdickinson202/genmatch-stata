{smcl}
{* *! version 0.5.0 01jan2027}{...}
{title:genmatch -- Genetic matching with automated balance optimization}

{p 4 4 2}
Independent, unofficial port of Sekhon's GenMatch weight search.
Requires Stata 16+. Runs in Mata; R is not needed. Python, NumPy and SciPy
are needed only for genetic programming and Python callbacks.
{p_end}

{pstd}
{viewerjumpto "First example" "genmatch##first"} |
{viewerjumpto "Read the results" "genmatch##results"} |
{viewerjumpto "Troubleshooting" "genmatch##problems"} |
{viewerjumpto "Firm example" "genmatch##firms"} |
{viewerjumpto "Option reference" "genmatch##options"} |
{viewerjumpto "Genetic programming" "genmatch##gp"}
{p_end}

{title:Start here: what does this command do?}

{pstd}
Suppose you want to compare people who received a program with people who did
not. They may differ in age, education, and earnings before the program.
{cmd:genmatch} searches for a way to find more comparable people in the other
group. It tries different weights on the variables you give it, makes matches,
and keeps weights that improve balance. Balance means that the matched groups
look similar on the observed variables.
{p_end}

{pstd}
Use variables measured {bf:before treatment}. Do not put the outcome after
treatment in the matching-variable list. Giving {cmd:outcome(y)} asks for a
point estimate after matching; it does not help choose the matches.
Matching cannot remove differences in things you did not observe.
{p_end}

{pstd}
There are three commands. {cmd:genmatch} finds distance weights and makes
matches. {cmd:gm_match} makes matches using weights you already have.
{cmd:gm_balance} checks how similar the resulting groups are.
{p_end}

{title:One-time setup}

{pstd}
You need Stata 16 or newer. The examples were checked in Stata/MP 19.
Install the package from its folder (replace the path):
{p_end}

{phang2}{cmd:. net install genmatch, from("C:/path/to/genmatch-stata")}
{p_end}

{pstd}
That is all you need for ordinary use. The rest of this section is only for
{cmd:optimizer(gp)}, {cmd:mapfunction()}, {cmd:module:function} callbacks, and
{cmd:engine(python)}, which need Python with NumPy and SciPy:
{p_end}

{phang2}{cmd:. python query}
{p_end}

{pstd}
If Stata has not selected the right Python, set its actual executable path:
{p_end}

{phang2}{cmd:. python set exec "C:/path/to/python.exe", permanently}
{p_end}

{pstd}
In a terminal, use that same Python executable to install the dependencies:
{p_end}

{phang2}{cmd:"C:/path/to/python.exe" -m pip install numpy scipy}
{p_end}

{pstd}
Back in Stata, check the installation:
{p_end}

{phang2}{cmd:. python: import numpy, scipy; print(numpy.__version__, scipy.__version__)}
{p_end}

{marker first}{...}
{title:Your first example: run it without downloading any data}

{pstd}
Paste this block into a do-file and run the whole block. It creates a toy
job-training dataset in a separate frame, so your current dataset stays in
its own frame. The example frame name must be unused. It has 200 people:
older, more educated people with higher previous earnings are more likely to
receive training. The simulation adds 2 thousand dollars to each participant's
earnings; the estimate will not equal 2 exactly in a finite sample.
{p_end}

{pstd}
Lines beginning with * are comments. The seed makes the generated data
repeatable. {cmd:seed()} separately makes the matching search repeatable.
{p_end}

{cmd}
    frame create gm_example
    frame change gm_example
    set seed 2026
    set obs 200
    generate long id = _n
    generate double age = 20 + 40*runiform()
    generate byte college = runiform() < .4
    generate double earnings_before = 10 + .3*age + 4*college + 3*rnormal()
    generate double p = invlogit(-2 + .025*age + .6*college)
    generate byte training = runiform() < p
    generate double earnings_after = earnings_before + 2*training + 3*rnormal()
    label variable earnings_before "Previous earnings, thousands of dollars"
    label variable earnings_after "Later earnings, thousands of dollars"

    * Compare groups before matching.
    tabulate training
    summarize age college earnings_before

    * Short search for learning the command.
    genmatch age college earnings_before, treatment(training) ///
        outcome(earnings_after) popsize(16) generations(5) ///
        seed(42) pairs(training_pairs)

    * Save results NOW, before another command replaces r().
    matrix W = r(weights)
    matrix B = r(balance)
    scalar training_att = r(effect)
    scalar matched_people = r(N_matched)
    scalar dropped_people = r(N_dropped)

    display "Estimated ATT, thousands of dollars: " training_att
    display "Matched treated people: " matched_people
    display "Dropped treated people: " dropped_people
    matrix list B, format(%9.3f)

    * Check the same matches again.
    gm_balance age college earnings_before, ///
        treatment(training) pairs(training_pairs)

    * View the first ten pairs without changing the active data.
    frame training_pairs: list treated_obs control_obs pair_weight in 1/10
{txt}

{pstd}
The frame {cmd:training_pairs} is a separate table containing the matches.
{cmd:treated_obs} and {cmd:control_obs} are row positions in {cmd:gm_example},
not the values of {cmd:id}. Keep the source rows in the same order.
To return to your original default frame, type {cmd:frame change default}.
To rerun this example, return there and deliberately drop the example frames:
{cmd:frame drop gm_example training_pairs}. This deletes those example frames.
{p_end}

{marker results}{...}
{title:Read the results in plain English}

{pstd}
The default is {bf:ATT}: the average treatment effect for the treated people
retained by matching. In this example it is the matched difference in later
earnings, measured in thousands of dollars. If matching drops treated people,
the estimate describes those retained, not automatically every treated person.
{cmd:outcome()} supplies a point estimate only: there is no standard error,
confidence interval, or significance test for that effect in this package.
{p_end}

{pstd}
Look at each row of {cmd:r(balance)}. A row is one balance variable:
{p_end}

{phang} {cmd:mean_t_before}, {cmd:mean_c_before}: group means before matching.
{p_end}

{phang} {cmd:mean_t_after}, {cmd:mean_c_after}: group means after matching.
{p_end}

{phang} {cmd:smd_before}, {cmd:smd_after}: difference in means in standard
 deviation units. Compare absolute values: -.05 is closer to zero than .25.
 A common screening rule is absolute SMD below .10, but that alone does not
 establish a good causal design.
{p_end}

{phang} {cmd:variance_ratio}: treated variance divided by control variance
 after matching. Values near 1 suggest similar spread; a missing value can
 mean the denominator is zero.
{p_end}

{phang} {cmd:paired_t_p}, {cmd:ks_p}: scores used to judge balance; higher
 scores indicate less detected imbalance. They are not treatment-effect
 p-values. {cmd:ks_d} measures a distribution gap; smaller is better.
 KS columns can be missing for binary or constant variables.
{p_end}

{pstd}
Inspect balance and the number of people retained together. A small imbalance
in a tiny selected sample need not answer your original question.
Distance weights in {cmd:W} tell the matching algorithm which differences to
penalize. They are {bf:not regression coefficients or person-level weights}.
{p_end}

{title:Example 2: use a dataset that ships with Stata}

{pstd}
This is a mechanics demonstration, not a credible causal estimate of foreign
manufacture. The treatment is foreign manufacture (1) versus domestic (0).
It uses Stata's built-in automobile dataset, with no download required.
Keep this example separate from the job-training example:
{p_end}

{cmd}
    frame create gm_auto
    frame change gm_auto
    sysuse auto
    genmatch weight length mpg, treatment(foreign) outcome(price) ///
        popsize(16) generations(5) seed(42) pairs(auto_pairs)
    scalar auto_difference = r(effect)
    matrix auto_balance = r(balance)
    display "Matched price difference, dollars: " auto_difference
    matrix list auto_balance, format(%9.3f)
{txt}

{title:Example 3: match on age, but also balance age squared}

{pstd}
Run the following while the job-training dataset is active. The variables
before the comma control distances. {cmd:balance()} lists what the search
should try to balance. You can include nonlinear terms there without giving
them separate distance weights. Every variable must be numeric. Create dummy
variables yourself; do not type factor-variable notation such as {cmd:i.region}.
{p_end}

{cmd}
    frame change gm_example
    generate double age_squared = age^2
    genmatch age college earnings_before, treatment(training) ///
        balance(age college earnings_before age_squared) ///
        objective(smd) popsize(16) generations(5) seed(42) pairs(smd_pairs)
    matrix smd_balance = r(balance)
    matrix list smd_balance, format(%9.3f)
{txt}

{pstd}
{cmd:objective(smd)} searches for small standardized mean differences.
The default {cmd:objective(pvals)} instead searches for larger balance
p-scores, starting with the worst score. Neither uses later earnings.
{p_end}

{title:Example 4: exact matching and maximum permitted differences}

{pstd}
To require the same college status, add {cmd:exact(college)}. The exact
variable must also appear in the matching-variable list. {cmd:caliper(.5)}
allows a difference of at most half a full-sample population standard deviation
on each variable, except that the exact constraint takes precedence for college.
Tighter constraints may leave some treated people without matches.
{p_end}

{cmd}
    genmatch age college earnings_before, treatment(training) ///
        exact(college) caliper(.5) popsize(16) generations(5) ///
        seed(42) pairs(close_pairs)
    scalar close_matched = r(N_matched)
    scalar close_dropped = r(N_dropped)
    display "Matched: " close_matched "   Dropped: " close_dropped
{txt}

{pstd}
By default a comparison person can be used more than once. {cmd:noreplacement}
prevents reuse within a matching direction, but is greedy and depends on row
order. {cmd:m(2)} requests two neighbors instead of one. Equal-distance ties
can produce more than two rows unless you specify {cmd:noties}. With
observation weights, {cmd:m()} refers to comparison weight mass instead of
an ordinary neighbor count. See the option reference below.
{p_end}

{title:Example 5: choose the target group or a different optimizer}

{pstd}
ATT (default) matches treated people to controls. ATC matches controls to
treated people. ATE matches in both directions. Effect estimates always use
treated outcome minus control outcome; ATC does not reverse the sign.
{p_end}

{cmd}
    genmatch age college earnings_before, treatment(training) ///
        outcome(earnings_after) estimand(ATE) popsize(16) generations(5) ///
        seed(42) pairs(ate_pairs)
    scalar example_ate = r(effect)

    genmatch age college earnings_before, treatment(training) ///
        optimizer(de) objective(smd) popsize(16) generations(5) ///
        seed(42) pairs(de_pairs)
{txt}

{pstd}
{cmd:optimizer(de)} uses differential evolution. {cmd:optimizer(genetic)} is
the default; {cmd:optimizer(random)} is a comparison baseline. Changing the
optimizer changes how weights are searched, not the causal question.
The small search settings in these examples keep them quick. For your own
analysis, allow a larger search and compare balance across seeds; there is
no guarantee a particular budget finds the best weights.
{p_end}

{title:Example 6: reuse weights without searching again}

{pstd}
{cmd:W} was saved from the first example. Keep its original variable order,
sample, seed, and matching settings. Other examples did not change the
job-training rows, so we can reuse it here:
{p_end}

{cmd}
    gm_match age college earnings_before, treatment(training) weights(W) ///
        outcome(earnings_after) seed(42) pairs(reused_pairs)
    scalar reused_att = r(effect)
    gm_balance age college earnings_before, treatment(training) pairs(reused_pairs)
{txt}

{title:Example 7: two neighbors and no reuse}

{pstd}
Run this in {cmd:gm_example}. For each treated person, request two different
controls and prevent controls from being reused for other treated people.
If there are not enough controls, some treated people will be dropped.
{p_end}

{cmd}
    genmatch age college earnings_before, treatment(training) ///
        m(2) noreplacement popsize(16) generations(5) ///
        seed(42) pairs(two_control_pairs)
    scalar two_control_dropped = r(N_dropped)
    display "Treated people without two available controls: " two_control_dropped
{txt}

{title:Example 8: observation weights and bounds on distance weights}

{pstd}
These two types of weights do different jobs. {cmd:obsweights()} gives a
person more weight in matching and diagnostics. {cmd:domains()} limits the
distance weight the optimizer can assign to a variable. The artificial input
weights below are only for teaching; this is not complex-survey inference.
{p_end}

{cmd}
    generate double input_weight = 1 + college
    genmatch age college earnings_before, treatment(training) ///
        obsweights(input_weight) popsize(16) generations(5) ///
        seed(42) pairs(input_weight_pairs)

    * One row per variable, in the order age, college, earnings_before.
    * Each row contains its lower and upper permitted distance weight.
    matrix bounds = (0,10 \ 1,1 \ 0,10)
    genmatch age college earnings_before, treatment(training) domains(bounds) ///
        popsize(16) generations(5) seed(42) pairs(bounded_pairs)
    matrix bounded_weights = r(weights)
    matrix list bounded_weights
{txt}

{marker problems}{...}
{title:Common problems and the quick fix}

{phang}{bf:Python cannot import numpy or scipy.} This affects only the optional
 Python features. Run {cmd:python query}.
 Install the libraries into the executable Stata actually uses, not another
 Python installation on your computer.
{p_end}

{phang}{bf:Frame already exists.} Give the next run a new name, such as
 {cmd:pairs(run2_pairs)}. Only drop an old frame if you no longer need it.
{p_end}

{phang}{bf:Treatment must contain only 0 and 1.} Check
 {cmd:tabulate training, missing}. Code your treated group as 1 and controls
 as 0. The command does not accept a multi-category treatment.
{p_end}

{phang}{bf:Missing data.} Rows missing matching, balance, treatment, or
 observation-weight variables are excluded. Missing outcomes in the remaining
 design sample produce an error. Define and document your analysis sample first.
{p_end}

{phang}{bf:No eligible matches.} Review exact constraints, calipers, and
 {cmd:m()}; check both groups remain in the sample. A constant matching
 variable should be removed from the distance-variable list.
{p_end}

{phang}{bf:gm_balance reports changed data.} Use the original design data
 in its original row order. Do not sort, drop, or edit source rows after matching.
{p_end}

{phang}{bf:My saved results disappeared.} Stata replaces {cmd:r()} results
 when another r-class command runs. Save matrices and scalars immediately.
{p_end}

{title:More runnable examples and example data}

{pstd}
The downloadable package includes {cmd:genmatch_tutorial.do} and
{cmd:genmatch_training.dta}. To locate and run the tutorial:
{p_end}

{phang2}{cmd:. findfile genmatch_tutorial.do}
{p_end}

{phang2}{cmd:. do "`r(fn)'"}
{p_end}

{pstd}
The tutorial creates its own frames and walks through the examples above,
plus observation weights and custom weight bounds. The saved simulated data
are labeled and can be opened in a separate frame:
{p_end}

{cmd}
    findfile genmatch_training.dta
    local training_data "`r(fn)'"
    frame create gm_saved_example
    frame gm_saved_example: use "`training_data'"
    frame change gm_saved_example
    describe
{txt}

{marker firms}{...}
{title:Another economic example: firms receiving a subsidy}

{pstd}
A second tutorial uses 180 simulated firms in three regions. It shows explicit
region dummies, exact matching within region, and a subgroup analysis using
{cmd:if}. It creates a separate frame, so your existing data stay in theirs.
The simulated subsidy adds 5 thousand dollars to profit. Run:
{p_end}

{phang2}{cmd:. findfile genmatch_firms.do}
{p_end}

{phang2}{cmd:. do "`r(fn)'"}
{p_end}

{pstd}
The labeled data are also included as {cmd:genmatch_firms.dta}; locate them
with {cmd:findfile genmatch_firms.dta}, just as in the saved-data example.
For a categorical variable with values 1, 2, and 3, create indicator variables
for balance rather than treating its mean as meaningful. The firm tutorial
shows exactly how. Only use categories and other characteristics measured
before treatment.
{p_end}

{marker gp}{...}
{title:Genetic programming: let the search invent matching features}

{pstd}
{bf:Experimental extension.} Standard genetic matching searches numeric weights
on variables you supply. {cmd:optimizer(gp)} also searches expressions built
from those variables, for example a square or an interaction. It uses real
expression trees, subtree crossover, and subtree mutation. This is an extension
of this Stata implementation, not a feature replicated from R GenMatch.
{p_end}

{pstd}
GP still makes treatment-control matches and checks balance. It does not use
your outcome to choose expressions or weights. It does not implement MALTS,
synthetic control, or an outcome-prediction model. It has not been established
to give better treatment-effect estimates than ordinary genetic matching.
{p_end}

{pstd}
Run the complete example with the included job-training data:
{p_end}

{phang2}{cmd:. findfile genmatch_gp.do}
{p_end}

{phang2}{cmd:. do "`r(fn)'"}
{p_end}

{pstd}
The key command in that tutorial is:
{p_end}

{cmd}
    genmatch age college earnings_before, treatment(training) ///
        balance(age college earnings_before age_squared age_earnings) ///
        outcome(earnings_after) optimizer(gp) objective(smd) ///
        gpfeatures(2) gpdepth(3) gppenalty(.001) gpprefix(learn_) ///
        popsize(16) generations(5) seed(42) pairs(gp_pairs)
{txt}

{pstd}
The tutorial loads the data and creates {cmd:age_squared} and
{cmd:age_earnings} before that command. Those are part of a fixed checklist
for balance. GP cannot improve its score by removing a checklist variable.
Choose that checklist before examining search results. You can include
prespecified squares, interactions, and dummy variables there.
{p_end}

{phang}{cmd:gpfeatures(2)} permits up to two learned variables; default 2,
 allowed 1-10. If no expression beats the starting design after the complexity
 penalty, GP can select none. Original matching variables are always retained.
{p_end}

{phang}{cmd:gpdepth(3)} limits tree depth; default 3, allowed 1-6. A variable
 is depth zero, its square is depth one. Smaller limits make formulas easier
 to understand and help control the search cost.
{p_end}

{phang}{cmd:gppenalty(.001)} subtracts .001 per selected expression-tree node
 from every internal balance-fitness component. Larger values favor simpler
 formulas. Default .001; zero disables this penalty. For SMD, this trades off
 imbalance and complexity. For p-scores it trades off higher scores and
 complexity. Custom objectives have their own units, so adjust the penalty
 accordingly. Coverage still comes first with {cmd:noreplacement}.
{p_end}

{phang}{cmd:gpprefix(learn_)} names new variables {cmd:learn_1},
 {cmd:learn_2}, and so on. Default prefix is {cmd:gp_}. They are created in the
 source data, contain the selected feature values, and are missing outside
 the design sample. Existing variables are never overwritten. Choose a new
 prefix on a later GP run, or deliberately remove the old learned variables.
{p_end}

{pstd}
{cmd:popsize()}, {cmd:generations()}, {cmd:wait()}, {cmd:mutation()}, and
{cmd:seed()} also control GP. {cmd:domains()} and {cmd:starting()} refer to
original matching variables only. New feature weights range from zero to
{cmd:maxweight()}. {cmd:integer}, caching, local workers, custom fitness, and
ordered external maps are supported. Exact matching and calipers remain on
the original raw covariates; learned features add distance information but
cannot loosen those eligibility constraints.
{p_end}

{title:Read and reuse the GP results}

{pstd}
Save these results immediately after a GP run, before another command replaces
{cmd:r()}. The tutorial demonstrates this in full:
{p_end}

{cmd}
    matrix GPW = r(weights)
    matrix GPS = r(gp_scaling)
    local matchvars "`r(covariates)'"
    local checkvars "`r(balancevars)'"
    local formulas "`r(gp_expressions)'"
    display "Selected formulas: `formulas'"
    gm_match `matchvars', treatment(training) weights(GPW) ///
        balance(`checkvars') seed(42) pairs(gp_repeat)
{txt}

{pstd}
{cmd:r(covariates)} includes the original variables and selected new variables,
in the order needed for {cmd:r(weights)}. {cmd:r(gp_features)} names the new
variables. {cmd:r(gp_expressions)} gives their formulas.
{cmd:r(gp_scaling)} records original-variable means and sample SDs; in a formula,
{cmd:z_age} means (age - recorded mean)/recorded SD. Observation weights affect
those quantities. These are formulas on standardized inputs, not raw ages or
raw earnings. Save the learned variables with your data if you need the same
distances later; this release does not automatically apply a saved GP model
to new observations.
{p_end}

{pstd}
Operations are {cmd:square(a)}, {cmd:abs(a)}, {cmd:logabs(a)} = log(1+abs(a)),
{cmd:sqrtabs(a)} = sqrt(abs(a)), {cmd:neg(a)}, {cmd:add(a,b)}, {cmd:sub(a,b)},
{cmd:mul(a,b)}, and {cmd:ratio(a,b)} = a/(1+abs(b)). The ratio is protected
against division by zero. Inputs and operation outputs are clipped to plus or
minus one million; constant learned features are rejected. Generated features
are then standardized for matching, just like other matching variables.
{p_end}

{pstd}
{cmd:r(gp_nodes)} counts selected expression nodes. {cmd:r(gp_selection)}
contains the complexity-penalized selection scores. {cmd:r(fitness)} and
{cmd:r(balance)} report unpenalized balance. With GP, the history's
{cmd:worst_fitness} column is penalized. {cmd:projectpath()} includes the
selected trees, formulas, input scaling, penalty, and selection scores in JSON.
Pair metadata also records the selected model.
{p_end}

{pstd}
For exact reuse, keep the same source sample, seed, and matching settings.
If the original GP run used calipers, specify one caliper per variable in the
expanded reuse list: the original values followed by a very large value such
as {cmd:1e100} for each learned feature. A single scalar on the expanded list
would also constrain learned features, which the GP run did not do. Reuse
{cmd:exact()} on the original variables. Do not specify {cmd:optimizer(gp)}
with fixed {cmd:weights()}; use {cmd:gm_match} to reuse an existing design.
{p_end}

{pstd}
GP keeps the initial original-variable design as a candidate, with no learned
features and no complexity penalty. It does not first run a separate full
GenMatch weight search. More flexible searches can overfit the chosen balance
checklist: compare ordinary matching, alternative seeds, retained sample
sizes, and diagnostics that were not used to select the model. There is no
holdout-validation procedure or matching standard-error estimator built into GP.
{p_end}

{marker syntax}{...}
{title:Full syntax (you can skip this on your first read)}

{p 8 12 2}
{cmd:genmatch} {it:varlist} {ifin}, {cmd:treatment(}{it:treatvar}{cmd:)}
[{cmd:balance(}{it:varlist}{cmd:)} {cmd:outcome(}{it:yvar}{cmd:)}
{cmd:estimand(ATT|ATC|ATE)} {cmd:m(}{it:#}{cmd:)}
{cmd:popsize(}{it:#}{cmd:)} {cmd:generations(}{it:#}{cmd:)}
{cmd:wait(}{it:#}{cmd:)} {cmd:seed(}{it:#}{cmd:)}
{cmd:starting(}{it:numlist}{cmd:)} {cmd:minweight(}{it:#}{cmd:)}
{cmd:maxweight(}{it:#}{cmd:)} {cmd:mutation(}{it:#}{cmd:)}
{cmd:exact(}{it:varlist}{cmd:)} {cmd:caliper(}{it:numlist}{cmd:)}
{cmd:noreplacement} {cmd:noties} {cmd:noks} {cmd:unpaired}
{cmd:objective(pvals|smd)} {cmd:loss(lexical|max)}
{cmd:weights(}{it:matrix}{cmd:)} {cmd:pairs(}{it:newframe}{cmd:)}
{cmd:generate(}{it:newvar}{cmd:)} {cmd:dtolerance(}{it:#}{cmd:)} {cmd:nolog}
{cmd:obsweights(}{it:varname}{cmd:)} {cmd:commonsupport}
{cmd:restrict(}{it:matrix}{cmd:)} {cmd:domains(}{it:matrix}{cmd:)}
{cmd:optimizer(genetic|de|random|gp)} {cmd:integer} {cmd:nomemory} {cmd:softlimit}
{cmd:workers(}{it:#}{cmd:)} {cmd:noloadbalance}
{cmd:nboots(}{it:#}{cmd:)} {cmd:ksmethod(auto|exact|asymptotic)}
{cmd:tolerance(}{it:#}{cmd:)} {cmd:descale(}{it:#}{cmd:)} {cmd:decrossover(}{it:#}{cmd:)}
{cmd:fitfunction(}{it:module:function}{cmd:)} {cmd:lossfunction(}{it:module:function}{cmd:)}
{cmd:mapfunction(}{it:module:function}{cmd:)} {cmd:printlevel(}{it:0|1|2|3}{cmd:)}
{cmd:verbose} {cmd:projectpath(}{it:newfile.json}{cmd:)}
{cmd:gpfeatures(}{it:#}{cmd:)} {cmd:gpdepth(}{it:#}{cmd:)}
{cmd:gppenalty(}{it:#}{cmd:)} {cmd:gpprefix(}{it:name}{cmd:)}]
{p_end}

{title:Description}

{pstd}
Standardizes matching covariates using full-sample sample SDs and searches for
nonnegative diagonal distance weights that improve matched covariate balance.
The search retains the starting candidate and keeps good candidates while trying new combinations and random changes
in their weights. It is not rgenoud and
does not reproduce R's search path or same-seed result.
{p_end}

{pstd}
The default search tries to increase the smallest balance p-score first.
If that score ties, it compares the next smallest score, and so on. Scores
come from paired t statistics and Kolmogorov-Smirnov (KS) distribution statistics. These scores are not formal hypothesis tests.
KS p-scores follow R's rule by default: exact with fewer than 100 pairs, asymptotic otherwise.
Binary/constant columns duplicate their t-score in the objective.
{p_end}

{marker options}{...}
{title:Option reference}

{pstd}{cmd:treatment()} is required; 0 denotes control and 1 treated.
At least two complete-case observations per group are required.
{cmd:balance()} defaults to matching covariates. All variables must be numeric.
Generate interactions and dummy variables explicitly.
{p_end}

{pstd}{cmd:outcome()} returns an unadjusted treated-minus-control point estimate.
It is never used for optimization or sample selection. Missing outcomes in
the design sample are an error. No matching standard error is implemented.
{p_end}

{pstd}{cmd:estimand()} defaults to ATT. ATC uses control focal units. ATE uses
every unit as a focal unit and matches in both directions.
{cmd:m()} defaults to 1; a focal unit with fewer than M eligible neighbors is
dropped. M larger than the original comparison pool is an error.
{p_end}

{pstd}Replacement and retaining ties are defaults. Tie pair weights sum to one
for each focal unit. {cmd:noties} uses fixed seeded tie priorities.
{cmd:noreplacement} greedily consumes comparison units in current row order,
uses exactly M neighbors, and breaks ties with fixed priorities. It is only
available for ATT/ATC/ATE. Under no replacement, the search first favors retaining more focal people and then compares
balance among candidates that retain the same number.
{p_end}

{pstd}{cmd:exact()} selects matching variables whose raw differences must be
<= dtolerance. {cmd:caliper()} specifies full-sample population-SD units:
one scalar for all covariates or one value per covariate in varlist order.
Exact constraints override corresponding calipers.
{p_end}

{pstd}{cmd:popsize()} defaults to 100 and must be >=4. {cmd:generations()}
defaults to 100 and is a hard cap unless {cmd:softlimit} is specified; the initial population is generation
0. {cmd:wait()} defaults to 4 consecutive unimproved generations.
{cmd:seed()} defaults to 12345 and does not change Stata's random-number state.
{p_end}

{pstd}{cmd:minweight()} and {cmd:maxweight()} default to 0 and 1000.
{cmd:starting()} defaults to one per matching covariate (or the rounded
midpoint of its bounds if they exclude one) and must be within
bounds, with at least one positive entry. {cmd:mutation()} defaults to .2.
{cmd:dtolerance()} defaults to .00001 and compares squared distances.
{p_end}

{pstd}{cmd:objective(smd)} minimizes the largest absolute standardized mean difference (SMD), then the
next largest, and so on. The standard deviation denominator stays fixed
at its value before matching. {cmd:loss(max)} compares only the single worst balance score, rather
than breaking ties using the remaining scores.
{cmd:noks} omits KS scores; {cmd:unpaired} uses weighted Welch t scores.
{p_end}

{pstd}{cmd:objective()} also accepts {cmd:qqmean.mean}, {cmd:qqmean.max},
{cmd:qqmedian.median}, {cmd:qqmedian.mean} (alias), {cmd:qqmedian.max},
{cmd:qqmax.mean}, and {cmd:qqmax.max}. These minimize standardized eQQ scores,
implemented as empirical CDF gaps in R's GenBalanceQQ source. The .max variants
use lexical ranking across balance columns. {cmd:fitfunction(name)}
minimizes a custom finite scalar/vector; {cmd:lossfunction(name)}
maximizes a custom aggregation of unsorted t-then-KS p-scores. A plain name is a
Mata function; {cmd:module:function} names a Python function. Callbacks receive
a three-column match matrix with 1-based local design-sample row IDs (treated,
control, weight) and a balance matrix (fitness), or the p-score vector (loss).
{p_end}

{pstd}{cmd:obsweights()} gives strictly positive observation weights. M uses
cumulative comparison mass, and pair weights sum to each focal input weight.
This differs from {cmd:weights()}, which specifies covariate distance weights.
{cmd:commonsupport} discards rows outside group-range overlap of the first
matching covariate while retaining original row IDs. {cmd:restrict()} is a
three-column matrix (original row i, row j, distance): negative forbids a pair;
nonnegative overrides its distance; restrictions are symmetric.
{p_end}

{pstd}{cmd:domains()} is a K-by-2 lower/upper bound matrix. Fixed dimensions
are allowed. {cmd:integer} restricts candidates to integer bounds and requires
integer starting values. {cmd:nomemory} disables fitness caching.
{cmd:optimizer(de)} uses DE/rand/1/bin, with {cmd:descale(.8)} and
{cmd:decrossover(.7)}; {cmd:optimizer(random)} supplies a random-search baseline.
All optimizers use the same balance-ranking rule and retain the starting
candidate if no better candidate is found.
{p_end}

{pstd}{cmd:nboots()} greater than 9 uses pooled-null KS resampling, sharing a
fixed bootstrap stream across candidates and columns. Smaller values retain
nonbootstrap scores. {cmd:ksmethod(auto)}, the default, uses R's rule:
exact p-values conditional on ties with fewer than 100 pairs, asymptotic otherwise.
{cmd:exact} or {cmd:asymptotic} forces one method; {cmd:asymptotic} was the
default before version 0.4.0. {cmd:tolerance()} sets
numerical tolerance separately from {cmd:dtolerance()}.
{p_end}

{pstd}{cmd:engine(mata)} is the default. {cmd:engine(python)} runs the same matching
and scoring in Python, and is chosen automatically when an option needs it.
Both give the same result for fixed weights. Searches draw different random
numbers, so one seed can select different weights in each engine. Use
{cmd:engine(python)} to repeat searches made before version 0.5.0.
{p_end}

{pstd}In Python, {cmd:workers()} uses local threads and {cmd:noloadbalance} selects static
chunks; Mata ignores both. {cmd:mapfunction(module:function)} supplies an ordered Python map
backend; R cluster objects and automatic SSH setup are not accepted.
{cmd:printlevel(0)} is quiet; 1 shows generations (default); 2 adds population
information; 3 adds debugging output;
{cmd:verbose} shows each evaluated score. {cmd:projectpath()} writes JSON and
refuses an existing file; level 3 includes population records.
{p_end}

{pstd}{cmd:weights()} bypasses optimization and accepts a nonnegative diagonal
matrix or length-K row/column vector. It cannot be combined with starting().
Use identical sample, variable order and matching options when reusing weights.
{p_end}

{pstd}{cmd:pairs()} creates a new pair frame, default {cmd:gmpairs}. Existing frames
are never overwritten. {cmd:generate()} creates an observation-use weight,
zero for unused units. This is for descriptive summaries, not survey or
matching inference. {cmd:nolog} suppresses generation progress.
{p_end}

{title:Results and pair frames}

{pstd}Returns {cmd:r(weights)}, {cmd:r(balance)}, {cmd:r(fitness)},
{cmd:r(history)}, {cmd:r(ecaliper)}, {cmd:r(N)}, {cmd:r(N_treated)},
{cmd:r(N_control)}, {cmd:r(N_excluded)}, {cmd:r(N_matched)},
{cmd:r(N_dropped)}, {cmd:r(N_pairs)}, {cmd:r(generations)},
{cmd:r(evaluations)}, {cmd:r(converged)}, {cmd:r(pairs)} and optionally
{cmd:r(effect)}. Save these before calling another r-class command.
{p_end}

{pstd}Also returns {cmd:r(par)} (raw weights), {cmd:r(value)} (natural objective
direction), {cmd:r(sum_pair_weight)}, {cmd:r(N_support_dropped)},
{cmd:r(optimizer)}, and {cmd:r(engine)}. Internal {cmd:r(fitness)} is negative for eQQ/custom losses.
{p_end}

{pstd}Pair columns are treated_obs, control_obs, anchor_obs, pair_weight and
distance. Observation numbers are 1-based positions in the original frame;
distance is squared distance. Metadata preserves the design sample and a
fingerprint. Do not edit pair frames or reorder design data before {cmd:gm_balance}.
Save original data with a permanent ID if exporting pairs for later use.
{p_end}

{pstd}SMD denominator is the pre-match pooled within-group sample SD.
Post-match means and variance ratios use pair weights. KS uses expanded rows
without fractional weights. Balance p-scores are not tests of identification.
{p_end}

{title:Setup, compatibility and validation}

{pstd}Ordinary use needs only Stata. For the optional Python features, use
{cmd:python query} and {cmd:python set exec} to configure an interpreter with
NumPy and SciPy. See the included README.md.
Observation weights, bootstrap KS, custom fitness, constraints and parallel
evaluation are implemented. Bias adjustment, matching SEs and general full
distance matrices belong to the broader Matching package and are outside this
GenMatch-only scope. Real Stata/MP 19 integration and selected deterministic R
Matching 4.10-15 fixtures passed. GENMATCH_PARITY.md lists exact feature
boundaries; VALIDATION.md records executed checks. Stochastic search equivalence
to rgenoud is not asserted.
{p_end}

{title:References}

{pstd}Sekhon (2011), Journal of Statistical Software 42(7),
doi:10.18637/jss.v042.i07. Diamond and Sekhon (2013), Review of Economics
and Statistics 95(3), 932-945. Independent GPL-3.0-only implementation.
{p_end}

{title:Also see}
{pstd}{help gm_match}, {help gm_balance}
