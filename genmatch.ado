*! genmatch 0.3.0 04oct2026
program define genmatch, rclass
    version 16.0
    syntax varlist(min=1 numeric) [if] [in], TREATment(varname numeric) ///
        [BALance(varlist numeric) OUTcome(varname numeric) ESTimand(string) ///
        M(integer 1) POPsize(integer 100) GENerations(integer 100) WAIT(integer 4) ///
        SEED(integer 12345) MINWeight(real 0) MAXWeight(real 1000) ///
        MUTation(real .2) EXACT(varlist numeric) CALiper(numlist min=1 >=0) ///
        NOREPlacement NOTies NOKS UNPaired OBJective(string) LOSS(string) ///
        STARTing(numlist min=1 >=0) WEIGHTS(name) PAIRS(name) GENerate(name) ///
        DTOLerance(real .00001) TOLerance(real 1.490116119384766e-8) NOLOG ///
        OBSWeights(varname numeric) COMMONSupport RESTRICT(name) DOMAINS(name) ///
        NBOOTS(integer 0) KSMETHOD(string) OPTIMizer(string) INTEGER NOMEMory ///
        SOFTLimit WORKERS(integer 1) NOLOADBalance DESCALE(real .8) ///
        DECROSSover(real .7) FITFunction(string) LOSSFunction(string) ///
        MAPFunction(string) PRINTLevel(integer 1) VERBOSE PROJECTPath(string) ///
        GPFeatures(integer 2) GPDepth(integer 3) GPPenalty(real .001) GPPrefix(name)]

    if "`estimand'" == "" local estimand ATT
    local estimand = upper("`estimand'")
    if "`objective'" == "" local objective pvals
    if "`loss'" == "" local loss lexical
    if "`fitfunction'" != "" local objective custom
    if "`lossfunction'" != "" local loss custom
    if "`optimizer'" == "" local optimizer genetic
    if "`ksmethod'" == "" local ksmethod asymptotic
    if "`balance'" == "" local balance `varlist'
    if "`pairs'" == "" local pairs gmpairs
    if "`gpprefix'" == "" local gpprefix gp_
    if "`optimizer'" == "gp" {
        if "`weights'" != "" {
            di as err "optimizer(gp) searches features; reuse its saved covariates and weights with gm_match"
            exit 198
        }
        if `gpfeatures' < 1 | `gpfeatures' > 10 {
            di as err "gpfeatures() must be between 1 and 10"
            exit 198
        }
        forvalues j = 1/`gpfeatures' {
            confirm new variable `gpprefix'`j'
        }
    }
    if "`starting'" != "" & "`weights'" != "" {
        di as err "starting() and weights() cannot be combined"
        exit 198
    }
    if "`weights'" != "" confirm matrix `weights'
    if "`restrict'" != "" confirm matrix `restrict'
    if "`domains'" != "" confirm matrix `domains'
    if "`generate'" != "" confirm new variable `generate'
    capture frame `pairs': count
    if !_rc {
        di as err "frame `pairs' already exists; choose pairs(newname) or drop it explicitly"
        exit 110
    }
    marksample touse
    markout `touse' `treatment' `balance' `obsweights'
    quietly count if `touse'
    if r(N) == 0 error 2000
    quietly count if `touse' & !inlist(`treatment',0,1)
    if r(N) {
        di as err "treatment() must contain only 0 and 1 in the analysis sample"
        exit 459
    }
    quietly count if !`touse'
    local excluded = r(N)
    tempname gm_wmat gm_bmat gm_fmat gm_hmat gm_cmat gm_pmat gm_vmat gm_smat gm_gmat
    local gm_action match
    quietly findfile gm_stata.py
    local engine `"`r(fn)'"'
    python script `"`engine'"'

    if "`gm_covariates'" == "" local gm_covariates `varlist'
    matrix rownames `gm_wmat' = `gm_covariates'
    matrix colnames `gm_wmat' = `gm_covariates'
    matrix rownames `gm_bmat' = `balance'
    matrix colnames `gm_bmat' = mean_t_before mean_c_before smd_before ///
        mean_t_after mean_c_after smd_after variance_ratio paired_t_p ks_d ks_p
    matrix colnames `gm_hmat' = generation worst_fitness matched_focal evaluations
    matrix colnames `gm_cmat' = `gm_covariates'
    matrix colnames `gm_pmat' = `gm_covariates'
    if "`optimizer'" == "gp" {
        matrix rownames `gm_smat' = `varlist'
        matrix colnames `gm_smat' = mean sd
        return matrix gp_scaling = `gm_smat'
        return matrix gp_selection = `gm_gmat'
        return scalar gp_nodes = `gm_gp_nodes'
        return local gp_features "`gm_gp_features'"
        return local gp_expressions "`gm_gp_expressions'"
    }

    return scalar N = `gm_n'
    return scalar N_treated = `gm_nt'
    return scalar N_control = `gm_nc'
    return scalar N_excluded = `excluded'
    return scalar N_matched = `gm_matched'
    return scalar N_dropped = `gm_dropped'
    return scalar N_pairs = `gm_pairs'
    return scalar N_support_dropped = `gm_support_dropped'
    return scalar sum_pair_weight = `gm_wn'
    return scalar generations = `gm_gen'
    return scalar evaluations = `gm_eval'
    return scalar converged = `gm_converged'
    if "`outcome'" != "" return scalar effect = `gm_effect'
    return matrix weights = `gm_wmat'
    return matrix balance = `gm_bmat'
    return matrix fitness = `gm_fmat'
    return matrix history = `gm_hmat'
    return matrix ecaliper = `gm_cmat'
    return matrix par = `gm_pmat'
    return matrix value = `gm_vmat'
    return local pairs "`pairs'"
    return local estimand "`estimand'"
    return local covariates "`gm_covariates'"
    return local balancevars "`balance'"
    return local treatment "`treatment'"
    return local cmd genmatch
    return local optimizer "`optimizer'"
    di as txt "Genetic matching: " as res upper("`estimand'") ///
        as txt "; matched focal units = " as res `gm_matched' ///
        as txt "; dropped = " as res `gm_dropped'
    di as txt "Pairs are in frame " as res "`pairs'" ///
        as txt "; weights and diagnostics are in r()."
    if "`outcome'" != "" {
        di as txt "Unadjusted treatment effect = " as res %12.6g `gm_effect'
    }
end
